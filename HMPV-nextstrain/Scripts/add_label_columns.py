#!/usr/bin/env python3
"""
add_label_columns.py
====================
Write a copy of the metadata with extra label columns (for example `lineage` and `sub_lineage`)
taken from assignment tables. The original metadata file is not modified, so nothing that reads
it (tree building, dating, traits) is affected; only the Auspice export reads the copy, to colour
the tree by these labels.

Each --add gives the new column, the assignment TSV (it needs an `accession` column) and the
column of that TSV that holds the value. Sequences named <accession>_<date> are matched by
accession. An accession that is missing from the table, or whose value is 'unclassified', gets
the value set with --unclassified-label COLUMN=VALUE, or '?' if none is given.

Example
  python add_label_columns.py --metadata metadata.tsv \
      --add lineage lineage_assignments.tsv lineage \
      --add sub_lineage sublineage_assignments.tsv sub_lineage \
      --unclassified-label sub_lineage=unclassified --output metadata_labels.tsv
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
    parser.add_argument("--add", nargs=3, action="append", required=True, metavar=("COLUMN", "TSV", "VALUE_COLUMN"))
    parser.add_argument("--unclassified-label", nargs="*", default=[], metavar="COLUMN=VALUE")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    metadata = pd.read_csv(args.metadata, sep="\t", dtype=str, keep_default_na=False)
    id_column = "strain" if "strain" in metadata.columns else metadata.columns[0]
    accession = metadata[id_column].map(lambda s: DATE_SUFFIX.sub("", s))
    fallback = dict(entry.split("=", 1) for entry in args.unclassified_label)
    for column, path, value_column in args.add:
        if column in metadata.columns:
            sys.exit(f"ERROR: the metadata already has a '{column}' column")
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if "accession" not in table.columns or value_column not in table.columns:
            sys.exit(f"ERROR: {path} needs the columns 'accession' and '{value_column}'")
        values = table.drop_duplicates("accession").set_index("accession")[value_column].to_dict()
        none = fallback.get(column, "?")
        metadata[column] = [none if values.get(a, "unclassified") in ("unclassified", "") else values[a] for a in accession]
        print(f"{column}: " + ", ".join(f"{k}: {v}" for k, v in metadata[column].value_counts().items()))
    metadata.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
