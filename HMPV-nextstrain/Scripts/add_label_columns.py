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

Each --flag gives a new column and a text file of accessions (one per line, a trailing .version
is ignored). Sequences whose accession is in the file get the first --flag-values value (default
Yes), all others the second (default No). Listed accessions that are not in the metadata are
reported as a warning.

Example
  python add_label_columns.py --metadata metadata.tsv \
      --add lineage lineage_assignments.tsv lineage \
      --add sub_lineage sublineage_assignments.tsv sub_lineage \
      --unclassified-label sub_lineage=unclassified \
      --flag included_in_study included_in_study.txt --output metadata_labels.tsv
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
    parser.add_argument("--add", nargs=3, action="append", default=[], metavar=("COLUMN", "TSV", "VALUE_COLUMN"))
    parser.add_argument("--flag", nargs=2, action="append", default=[], metavar=("COLUMN", "ACCESSIONS_FILE"))
    parser.add_argument("--flag-values", nargs=2, default=["Yes", "No"], metavar=("IN", "NOT_IN"))
    parser.add_argument("--unclassified-label", nargs="*", default=[], metavar="COLUMN=VALUE")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    if not args.add and not args.flag:
        sys.exit("ERROR: give at least one --add or --flag")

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
    in_value, not_in_value = args.flag_values
    for column, path in args.flag:
        if column in metadata.columns:
            sys.exit(f"ERROR: the metadata already has a '{column}' column")
        with open(path, encoding="utf-8") as fh:
            listed = list(dict.fromkeys(re.sub(r"\.\d+$", "", line.strip())
                                        for line in fh if line.strip() and not line.startswith("#")))
        present = set(accession)
        metadata[column] = [in_value if a in set(listed) else not_in_value for a in accession]
        missing = [a for a in listed if a not in present]
        print(f"{column}: {in_value}: {sum(a in set(listed) for a in accession)}, "
              f"{not_in_value}: {sum(a not in set(listed) for a in accession)} "
              f"({len(listed)} accession(s) listed)")
        if missing:
            print(f"WARNING: {len(missing)} accession(s) listed in {column} are not in this dataset "
                  f"(filtered out, excluded, in another lineage, or mistyped): {', '.join(missing)}")
    metadata.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
