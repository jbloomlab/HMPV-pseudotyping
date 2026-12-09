#!/usr/bin/env python3
"""
remove_gaps_from_alignment.py
=============================
Remove every alignment column that is a gap in the reference sequence, so all
sequences are numbered in the reference's coordinates (columns where other
sequences have insertions relative to the reference are dropped).

The reference is identified by accession: the sequence ID must equal the accession
or start with '<accession>_' (IDs look like NC_039199_XXXX-XX-XX). Exactly one
sequence must match.

Example
  python remove_gaps_from_alignment.py --alignment aln.fasta --reference NC_039199 \
      --output aln_ungapped.fasta
"""

import argparse
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--reference", required=True, help="Reference accession, e.g. NC_039199")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    records = list(SeqIO.parse(args.alignment, "fasta"))
    if not records:
        sys.exit(f"ERROR: no sequences in {args.alignment}")
    lengths = {len(r.seq) for r in records}
    if len(lengths) != 1:
        sys.exit(f"ERROR: {args.alignment} is not an alignment (sequence lengths {sorted(lengths)[:5]}...)")

    hits = [r for r in records if r.id == args.reference or r.id.startswith(args.reference + "_")]
    if len(hits) != 1:
        sys.exit(f"ERROR: expected exactly one sequence for reference '{args.reference}' in "
                 f"{args.alignment}, found {len(hits)}: {[r.id for r in hits][:5]}")
    reference = str(hits[0].seq)

    keep = [i for i, character in enumerate(reference) if character != "-"]
    trimmed = []
    for record in records:
        sequence = str(record.seq)
        trimmed.append(SeqRecord(Seq("".join(sequence[i] for i in keep)),
                                 id=record.id, description=record.description))
    SeqIO.write(trimmed, args.output, "fasta")
    print(f"Reference {hits[0].id}: removed {len(reference) - len(keep)} gap column(s); "
          f"{len(records)} sequences, {len(keep)} columns kept")


if __name__ == "__main__":
    main()
