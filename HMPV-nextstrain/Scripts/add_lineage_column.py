#!/usr/bin/env python3
"""
add_lineage_column.py
=====================
Write a copy of the metadata with an extra `lineage` column taken from the lineage
assignments table. The original metadata file is not modified, so nothing that reads it
(tree building, dating, traits) is affected; only the Auspice export uses the copy, to
colour the tree by lineage.

Sequences named <accession>_<date> are matched by accession. Sequences with no assignment
(or 'unclassified') get '?'.

Example
  python add_lineage_column.py --metadata metadata.tsv --assignments lineage_assignments.tsv \
      --output metadata_lineage.tsv
"""

import argparse
import re
import sys

import pandas as pd

DATE_SUFFIX = re.compile(r"_(?:\d{4}|XXXX)-(?:\d{2}|XX)-(?:\d{2}|XX)$")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--assignments", required=True)
    parser.add_argument("--column", default="lineage", help="Name of the new column")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str, keep_default_na=False)
    if args.column in metadata.columns:
        sys.exit(f"ERROR: the metadata already has a '{args.column}' column")
    lineage = pd.read_csv(args.assignments, sep="\t", dtype=str).set_index("accession").lineage.to_dict()
    id_column = "strain" if "strain" in metadata.columns else metadata.columns[0]
    accession = metadata[id_column].map(lambda s: DATE_SUFFIX.sub("", s))
    metadata[args.column] = [lineage.get(a, "?") if lineage.get(a, "?") != "unclassified" else "?" for a in accession]
    metadata.to_csv(args.output, sep="\t", index=False)
    print(metadata[args.column].value_counts().to_string())


if __name__ == "__main__":
    main()
