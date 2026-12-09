#!/usr/bin/env python3
"""
translate_cds.py
================
Translate already-extracted CDS nucleotide sequences and write matching
protein and codon FASTA files. Replaces the getorf / header-editing /
ORF-verification steps: the CDS annotation *is* the ORF, so we validate it
instead of searching for it.

A sequence PASSES when (all checked in this order):
  1. its length is a multiple of 3
  2. it ends with a stop codon (TAA/TAG/TGA)   (skip with --allow-missing-stop)
  3. it has no internal stop codon
  4. its ORF length (excluding the stop codon) is >= --min-orf-size
  5. it starts with ATG                        (only checked with --require-start)

A missing ATG is NOT a failure by default: GenBank partial CDSs often start
mid-protein but their reading frame is known (GenBank /codon_start), so they are
translated in full. The report records `starts_with_atg` for every sequence.
Ambiguous residues (B, Z, J) are written as X.

Outputs
  --out-protein   protein sequences (no '*')
  --out-codon     nucleotide sequences WITHOUT the terminal stop codon, so each is
                  exactly 3 x the protein length (what the codon alignment expects)
  --out-report    TSV with one row per input sequence and the reason for any failure

Sequences keep their original IDs (no suffix is appended).

The script exits non-zero if
  * sequence IDs are not unique,
  * no sequence passes, or
  * a --required accession (e.g. the reference or the outgroup) does not pass.
Any other failing sequence is dropped and listed in the report.

Example
  python translate_cds.py --input nucleotide.fasta --out-protein protein.fasta \
      --out-codon codon.fasta --out-report translation_report.tsv \
      --min-orf-size 1500 --required NC_039199 NC_039231
"""

import argparse
import csv
import sys
from collections import Counter

from Bio import SeqIO
from Bio.Seq import Seq

STOP_CODONS = {"TAA", "TAG", "TGA"}
REPORT_FIELDS = ["strain", "status", "cds_length", "orf_length", "protein_length",
                 "starts_with_atg", "detail"]


def clean_protein(nucleotides):
    """Translate (standard code); IUPAC ambiguity residues B/Z/J become X."""
    protein = str(Seq(nucleotides).translate(table=1))
    return protein.replace("B", "X").replace("Z", "X").replace("J", "X")


def check_cds(seq, min_orf_size, require_start, allow_missing_stop):
    """Return (reason, body, detail). reason is None when the sequence passes.

    `body` is the CDS without its terminal stop codon (when there is one).
    """
    n = len(seq)
    if n == 0:
        return "empty_sequence", "", ""
    if n % 3 != 0:
        return "length_not_multiple_of_3", "", f"length={n}"

    has_stop = seq[-3:] in STOP_CODONS
    if not has_stop and not allow_missing_stop:
        return "no_terminal_stop", "", f"last_codon={seq[-3:]}"

    body = seq[:-3] if has_stop else seq
    protein = clean_protein(body)
    if "*" in protein:
        return "internal_stop", body, f"first_stop_at_aa={protein.index('*') + 1}"
    if len(body) < min_orf_size:
        return "too_short", body, f"orf_length={len(body)}<min={min_orf_size}"
    if require_start and seq[:3] != "ATG":
        return "no_start_codon", body, f"first_codon={seq[:3]}"
    return None, body, ""


def matches_required(strain, accession):
    """Strain names look like <accession>_<date>; accessions may contain '_' (NC_039199)."""
    return strain == accession or strain.startswith(accession + "_")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="Nucleotide FASTA of extracted CDS")
    parser.add_argument("--out-protein", required=True)
    parser.add_argument("--out-codon", required=True)
    parser.add_argument("--out-report", required=True)
    parser.add_argument("--min-orf-size", type=int, default=0,
                        help="Minimum ORF length in nucleotides, excluding the stop codon")
    parser.add_argument("--required", nargs="*", default=[],
                        help="Accessions that must pass (e.g. reference, outgroup)")
    parser.add_argument("--require-start", action="store_true",
                        help="Fail sequences that do not start with ATG (default: allow)")
    parser.add_argument("--allow-missing-stop", action="store_true",
                        help="Accept sequences without a terminal stop codon")
    args = parser.parse_args()

    records = list(SeqIO.parse(args.input, "fasta"))
    ids = Counter(r.id for r in records)
    duplicated = sorted(i for i, c in ids.items() if c > 1)
    if duplicated:
        sys.exit(f"ERROR: duplicate sequence IDs in {args.input}: {duplicated[:10]}")
    if not records:
        sys.exit(f"ERROR: no sequences in {args.input}")

    passed, status_counts = [], Counter()
    with open(args.out_report, "w", newline="") as rep_fh:
        report = csv.DictWriter(rep_fh, fieldnames=REPORT_FIELDS, delimiter="\t")
        report.writeheader()
        for rec in records:
            seq = str(rec.seq).upper().replace("\n", "").strip()
            reason, body, detail = check_cds(seq, args.min_orf_size, args.require_start,
                                             args.allow_missing_stop)
            row = {"strain": rec.id, "cds_length": len(seq), "detail": detail,
                   "starts_with_atg": "yes" if seq[:3] == "ATG" else "no",
                   "orf_length": len(body) if body else "",
                   "protein_length": len(body) // 3 if body else ""}
            if reason is None:
                row["status"] = "pass"
                passed.append((rec.id, body))
            else:
                row["status"] = f"fail:{reason}"
            status_counts[row["status"]] += 1
            report.writerow(row)

    with open(args.out_protein, "w") as prot_fh, open(args.out_codon, "w") as cod_fh:
        for strain, body in passed:
            prot_fh.write(f">{strain}\n{clean_protein(body)}\n")
            cod_fh.write(f">{strain}\n{body}\n")

    print(f"{len(records)} sequences in, {len(passed)} passed")
    for status, n in status_counts.most_common():
        print(f"  {status:35s} {n}")

    passed_ids = [s for s, _ in passed]
    failures = []
    for acc in args.required:
        if not any(matches_required(s, acc) for s in passed_ids):
            seen = [r.id for r in records if matches_required(r.id, acc)]
            failures.append(f"{acc} ({'present but failed translation checks, see report'
                                       if seen else 'not in the input FASTA'})")
    if failures:
        sys.exit("ERROR: required accession(s) did not pass: " + "; ".join(failures))
    if not passed:
        sys.exit("ERROR: no sequence passed the translation checks")


if __name__ == "__main__":
    main()
