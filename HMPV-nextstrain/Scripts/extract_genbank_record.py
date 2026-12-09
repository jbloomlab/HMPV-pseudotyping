#!/usr/bin/env python3
"""
extract_genbank_record.py
=========================
Copy one record, by accession, out of a (gzipped) multi-record GenBank file, byte for byte.
Used to get a lineage's reference record from the file the workflow already downloaded, so
no reference file has to be prepared by hand.

Example
  python extract_genbank_record.py --genbank genbank_records.gb.gz --accession MZ221204 \
      --output reference_record.gb
"""

import argparse
import gzip
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genbank", required=True)
    parser.add_argument("--accession", required=True, help="Unversioned accession, e.g. MZ221204")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    opener = gzip.open if args.genbank.endswith(".gz") else open
    block, wanted, found = [], False, False
    with opener(args.genbank, "rt", encoding="utf-8") as fh, open(args.output, "w") as out:
        for line in fh:
            if line.startswith("LOCUS"):
                block, wanted = [], line.split()[1] == args.accession
            if wanted:
                block.append(line)
                if line.startswith("//"):
                    out.writelines(block)
                    found = True
                    break
    if not found:
        sys.exit(f"ERROR: accession {args.accession} not found in {args.genbank}")
    print(f"Wrote {args.accession} to {args.output}")


if __name__ == "__main__":
    main()
