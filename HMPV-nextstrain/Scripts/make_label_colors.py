#!/usr/bin/env python3
"""
make_label_colors.py
====================
Append colours for label traits (lineage, sub_lineage) to an Augur colors file, taking the
colours from the same colour schemes file as the other traits (line n of that file holds the
colours to use for a trait with n values).

Colours are assigned from the FULL list of values given with --label, whether or not a tree
contains them, so a label has the same colour in every tree (A2.2.1 is the same colour in the
combined F tree and in the A-lineage tree). --grey adds a neutral colour for a value that has
no place in the list (e.g. 'unclassified').

Example
  python make_label_colors.py --colors colors.tsv --color-schemes color_schemes.tsv \
      --label lineage A B --label sub_lineage A1 A2.1 A2.2.1 A2.2.2 B1 B2 \
      --grey sub_lineage unclassified --output colors_with_labels.tsv
"""

import argparse
import sys

GREY = "#999999"


def read_schemes(path):
    with open(path, encoding="utf-8") as fh:
        return {n: line.strip().split("\t") for n, line in enumerate(fh, start=1) if line.strip()}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--colors", required=True, help="Existing colors TSV (trait, value, colour)")
    parser.add_argument("--color-schemes", required=True)
    parser.add_argument("--label", nargs="+", action="append", default=[], metavar="TRAIT VALUE",
                        help="A trait followed by all its values, in colour order (repeatable)")
    parser.add_argument("--grey", nargs=2, action="append", default=[], metavar=("TRAIT", "VALUE"))
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    schemes = read_schemes(args.color_schemes)
    with open(args.colors, encoding="utf-8") as fh:
        text = fh.read()
    if text and not text.endswith("\n"):
        text += "\n"
    for entry in args.label:
        if len(entry) < 2:
            sys.exit("ERROR: --label needs a trait and at least one value")
        trait, values = entry[0], entry[1:]
        scheme = schemes.get(len(values))
        if scheme is None:                      # fewer scheme lines than values: reuse the longest scheme
            longest = schemes[max(schemes)]
            scheme = (longest * (len(values) // len(longest) + 1))[:len(values)]
            print(f"WARNING: no colour scheme with {len(values)} colours; reusing colours for '{trait}'")
        text += "".join(f"{trait}\t{v}\t{c}\n" for v, c in zip(values, scheme)) + "\n"
    for trait, value in args.grey:
        text += f"{trait}\t{value}\t{GREY}\n"
    with open(args.output, "w", encoding="utf-8") as out:
        out.write(text)


if __name__ == "__main__":
    main()
