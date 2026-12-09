#!/usr/bin/env python3
"""
subset_lineage.py
=================
Make a lineage-specific dataset (FASTA + metadata) from a gene's extracted sequences.

Keeps
  * every sequence whose accession is assigned to --lineage in the assignments table,
  * the --reference accession (it must belong to that lineage), and
  * the --outgroup accession (taken from another lineage), which is RENAMED to
    <accession>_XXXX-XX-XX in both the FASTA and the metadata. A fixed, date-free name is
    needed because the workflow's configuration must name the outgroup before the
    collection date in its original ID is known.

Sequences named <accession>_<date> are matched to the assignments table by accession.

Example
  python subset_lineage.py --fasta nucleotide.fasta --metadata metadata.tsv \
      --assignments lineage_assignments.tsv --lineage A --reference NC_039199 \
      --outgroup MZ221204 --out-fasta A/nucleotide.fasta --out-metadata A/metadata.tsv \
      --report A/subset_report.txt
"""

import argparse
import re
import sys

import pandas as pd
from Bio import SeqIO

DATE_SUFFIX = re.compile(r"_(?:\d{4}|XXXX)-(?:\d{2}|XX)-(?:\d{2}|XX)$")


def accession_of(strain):
    return DATE_SUFFIX.sub("", strain)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fasta", required=True, help="Extracted CDS sequences of the whole gene")
    parser.add_argument("--metadata", required=True, help="Metadata TSV (first column or 'strain' = sequence ID)")
    parser.add_argument("--assignments", required=True, help="Output of assign_lineages.py")
    parser.add_argument("--lineage", required=True)
    parser.add_argument("--reference", required=True, help="Accession of the lineage's reference sequence")
    parser.add_argument("--outgroup", required=True, help="Accession of the outgroup (another lineage)")
    parser.add_argument("--out-fasta", required=True)
    parser.add_argument("--out-metadata", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    assignments = pd.read_csv(args.assignments, sep="\t", dtype=str).set_index("accession").lineage.to_dict()
    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str, keep_default_na=False)
    records = list(SeqIO.parse(args.fasta, "fasta"))
    by_accession = {accession_of(r.id): r for r in records}

    for label, accession in (("reference", args.reference), ("outgroup", args.outgroup)):
        if accession not in by_accession:
            sys.exit(f"ERROR: {label} accession {accession} is not among the extracted sequences in {args.fasta} "
                     "(it must be in the accession list and pass the extraction filters)")
    if assignments.get(args.reference) != args.lineage:
        sys.exit(f"ERROR: the reference {args.reference} is assigned to lineage "
                 f"'{assignments.get(args.reference, 'none')}', not '{args.lineage}'")
    if args.outgroup == args.reference:
        sys.exit("ERROR: the outgroup and the reference are the same accession")

    outgroup_old = by_accession[args.outgroup].id
    outgroup_new = f"{args.outgroup}_XXXX-XX-XX"
    kept = []
    for record in records:
        accession = accession_of(record.id)
        if accession == args.outgroup:
            record.id = record.name = outgroup_new
            record.description = ""
            kept.append(record)
        elif assignments.get(accession) == args.lineage:
            kept.append(record)
    SeqIO.write(kept, args.out_fasta, "fasta")

    id_column = "strain" if "strain" in metadata.columns else metadata.columns[0]
    rows = metadata[metadata[id_column].isin({r.id for r in kept} | {outgroup_old})].copy()
    rows[id_column] = rows[id_column].replace({outgroup_old: outgroup_new})
    if "date" in rows.columns:
        rows.loc[rows[id_column] == outgroup_new, "date"] = "XXXX-XX-XX"
    rows.to_csv(args.out_metadata, sep="\t", index=False)

    n_lineage = len(kept) - 1
    lines = [f"lineage {args.lineage}: {n_lineage} sequences + outgroup ({outgroup_old} renamed {outgroup_new})",
             f"reference: {args.reference}",
             f"metadata rows written: {len(rows)} (sequences written: {len(kept)})"]
    open(args.report, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    if len(rows) != len(kept):
        sys.exit(f"ERROR: {len(kept)} sequences but {len(rows)} metadata rows; the metadata and FASTA do not match")


if __name__ == "__main__":
    main()
