#!/usr/bin/env python3
"""
newreference.py
===============
Build a gene-specific reference GenBank file (for `augur translate`) from a
reference genome record.

The new record contains ONLY the CDS of the requested gene, with the terminal
stop codon removed so that it matches the pipeline's codon alignment (which
excludes stop codons; see translate_cds.py).

With --codon-fasta, the new reference sequence is checked against the sequence the
pipeline itself extracted for the reference accession, and the script fails if they
differ, so a reference/alignment mismatch is caught here and not inside Augur.

Example
  python newreference.py --reference ref.gb --gene F --new-name HMPV_F \
      --output-genbank HMPV_F_reference.gb \
      --codon-fasta Results/HMPV_F/ORF_sequences/codon.fasta \
      --reference-accession NC_039199
"""

import argparse
import re
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

STOP_CODONS = {"TAA", "TAG", "TGA"}


def norm_label(text):
    """Case-, whitespace-, '_'- and '-'-insensitive label (same rule as fetch_genbank.py)."""
    return re.sub(r"[\s_\-]+", " ", str(text).lower()).strip()


def find_gene_cds(record, label):
    """The single CDS whose /gene (or, failing that, /product) equals `label`."""
    target = norm_label(label)
    for qualifier in ("gene", "product"):
        hits = [f for f in record.features if f.type == "CDS"
                and any(norm_label(v) == target for v in f.qualifiers.get(qualifier, []))]
        if len(hits) == 1:
            return hits[0]
        if len(hits) > 1:
            sys.exit(f"ERROR: {len(hits)} CDS features match /{qualifier}='{label}' "
                     f"in {record.id}; the label must identify exactly one CDS.")
    available = sorted({f"{f.qualifiers.get('gene', ['?'])[0]} / {f.qualifiers.get('product', ['?'])[0]}"
                        for f in record.features if f.type == "CDS"})
    sys.exit(f"ERROR: no CDS with /gene or /product '{label}' in {record.id}.\n"
             "CDS features found (gene / product):\n  " + "\n  ".join(available))


def first_value(feature, key, default=""):
    values = feature.qualifiers.get(key)
    return values[0] if values else default


def find_pipeline_sequence(fasta_path, accession):
    """Sequence of the record for `accession` in the pipeline's codon FASTA."""
    hits = [r for r in SeqIO.parse(fasta_path, "fasta")
            if r.id == accession or r.id.startswith(accession + "_")]
    if len(hits) != 1:
        sys.exit(f"ERROR: expected exactly one '{accession}' record in {fasta_path}, "
                 f"found {len(hits)}. Did the reference fail the translation checks?")
    return hits[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True, help="GenBank file of the reference genome")
    parser.add_argument("--gene", required=True, help="/gene (or /product) label of the CDS")
    parser.add_argument("--new-name", required=True, help="Name for the new record and gene")
    parser.add_argument("--output-genbank", required=True)
    parser.add_argument("--codon-fasta", help="Pipeline codon FASTA to verify the reference against")
    parser.add_argument("--reference-accession",
                        help="Accession of the reference in --codon-fasta (required with it)")
    args = parser.parse_args()
    if bool(args.codon_fasta) != bool(args.reference_accession):
        sys.exit("ERROR: --codon-fasta and --reference-accession must be given together")

    ref = SeqIO.read(args.reference, "genbank")
    cds = find_gene_cds(ref, args.gene)
    nucleotides = str(cds.extract(ref.seq)).upper()

    # The pipeline's codon sequences exclude the terminal stop codon
    if nucleotides[-3:] in STOP_CODONS:
        nucleotides = nucleotides[:-3]
    if len(nucleotides) % 3 != 0:
        sys.exit(f"ERROR: CDS length {len(nucleotides)} (without stop) is not a multiple of 3")
    protein = str(Seq(nucleotides).translate(table=1))
    if "*" in protein:
        sys.exit(f"ERROR: internal stop codon in the reference CDS (aa {protein.index('*') + 1})")

    if args.codon_fasta:
        pipeline = find_pipeline_sequence(args.codon_fasta, args.reference_accession)
        theirs = str(pipeline.seq).upper()
        if theirs != nucleotides:
            first_diff = next((i for i, (a, b) in enumerate(zip(theirs, nucleotides)) if a != b),
                              min(len(theirs), len(nucleotides)))
            sys.exit("ERROR: reference CDS does not match the pipeline sequence for "
                     f"{pipeline.id}: lengths {len(nucleotides)} (GenBank) vs {len(theirs)} "
                     f"(pipeline); first difference at nucleotide {first_diff + 1}. "
                     "Check --gene and the reference accession.")
        print(f"Reference CDS matches pipeline record {pipeline.id} ({len(theirs)} nt)")

    record = SeqRecord(
        Seq(nucleotides), id=args.new_name, name=args.new_name,
        description=f"{args.gene} CDS from {ref.id}",
        annotations={"molecule_type": ref.annotations.get("molecule_type", "RNA"),
                     "organism": ref.annotations.get("organism", "")},
    )
    location = SimpleLocation(0, len(nucleotides), strand=1)
    record.features.append(SeqFeature(location, type="source", qualifiers={
        "organism": [ref.annotations.get("organism", "")], "mol_type": ["genomic RNA"]}))
    record.features.append(SeqFeature(location, type="CDS", qualifiers={
        "gene": [args.new_name], "locus_tag": [args.new_name],
        "product": [first_value(cds, "product", args.gene)],
        "codon_start": ["1"], "transl_table": ["1"], "translation": [protein]}))

    SeqIO.write(record, args.output_genbank, "genbank")
    print(f"Wrote {args.output_genbank}: {len(nucleotides)} nt, {len(protein)} aa")


if __name__ == "__main__":
    main()
