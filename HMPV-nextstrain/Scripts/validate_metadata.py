#!/usr/bin/env python3
"""
validate_metadata.py
====================
Check, BEFORE `augur traits`, `assign_colors.py` and `augur export` run, that the
trait columns (e.g. `region`) exist in the metadata and line up with the colour,
lat/long and Auspice configuration files.

Errors (exit 1)
  * a trait column is missing from the metadata
  * fewer than --min-known-frac of the rows have a known value for a trait
    (usually means the country -> region mapping is not matching the data)
Warnings (reported, do not fail)
  * metadata values with no entry in the colour-orderings file
  * metadata values with no coordinates in the lat/long file
  * Auspice `colorings` keys that are neither metadata columns nor columns Augur adds

Example
  python validate_metadata.py --metadata metadata.tsv --traits region \
      --color-orderings color_orderings.tsv --lat-longs lat_longs.tsv \
      --auspice-config auspice_config.json --output validation.txt
"""

import argparse
import json
import sys

import pandas as pd

UNKNOWN = {"", "?", "nan", "none", "unknown", "na"}
# Keys Augur itself adds to the tree, so they are valid colorings without being metadata columns
AUGUR_KEYS = {"num_date", "div", "gt", "clade_membership", "author", "location"}


def known_values(series):
    cleaned = series.dropna().astype(str).str.strip()
    return cleaned[~cleaned.str.lower().isin(UNKNOWN)]


def read_two_column_orderings(path):
    """color_orderings.tsv: <trait>\t<value> per line."""
    order = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 2 and parts[0].strip():
                order.setdefault(parts[0].strip(), set()).add(parts[1].strip())
    return order


def read_lat_longs(path):
    """lat_longs.tsv: <trait>\t<value>\t<lat>\t<long> per line ('#' comments)."""
    coords = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.lstrip().startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 4:
                coords.setdefault(parts[0].strip(), set()).add(parts[1].strip())
    return coords


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--metadata", required=True)
    p.add_argument("--traits", nargs="+", required=True, help="Trait columns used by `augur traits`")
    p.add_argument("--color-orderings")
    p.add_argument("--lat-longs")
    p.add_argument("--auspice-config")
    p.add_argument("--min-known-frac", type=float, default=0.5,
                   help="Minimum fraction of rows with a known value per trait (default 0.5)")
    p.add_argument("--output", required=True)
    args = p.parse_args()

    meta = pd.read_csv(args.metadata, sep="\t", dtype=str)
    errors, warnings, lines = [], [], [f"{len(meta)} metadata rows, {len(meta.columns)} columns"]

    orderings = read_two_column_orderings(args.color_orderings) if args.color_orderings else {}
    coords = read_lat_longs(args.lat_longs) if args.lat_longs else {}

    for trait in args.traits:
        if trait not in meta.columns:
            errors.append(f"trait column '{trait}' is not in the metadata "
                          f"(columns: {', '.join(meta.columns)})")
            continue
        values = known_values(meta[trait])
        frac = len(values) / len(meta) if len(meta) else 0.0
        lines.append(f"{trait}: {len(values)}/{len(meta)} rows known ({frac:.1%}), "
                     f"{values.nunique()} distinct values")
        if frac < args.min_known_frac:
            errors.append(f"only {frac:.1%} of rows have a known '{trait}' "
                          f"(minimum {args.min_known_frac:.0%}); check the mapping that fills it")
        distinct = set(values.unique())
        if args.color_orderings:
            missing = sorted(distinct - orderings.get(trait, set()))
            if missing:
                warnings.append(f"'{trait}' values without a colour ordering: {missing}")
        if args.lat_longs:
            missing = sorted(distinct - coords.get(trait, set()))
            if missing:
                warnings.append(f"'{trait}' values without lat/long: {missing}")

    if args.auspice_config:
        with open(args.auspice_config, encoding="utf-8") as fh:
            config = json.load(fh)
        keys = [c.get("key") for c in config.get("colorings", []) if c.get("key")]
        valid = set(meta.columns) | AUGUR_KEYS | {f"{t}" for t in args.traits}
        unknown = sorted(k for k in keys if k not in valid)
        if unknown:
            warnings.append(f"Auspice colorings with no metadata column: {unknown}")

    with open(args.output, "w") as out:
        out.write("\n".join(lines) + "\n")
        for w in warnings:
            out.write(f"WARNING: {w}\n")
        for e in errors:
            out.write(f"ERROR: {e}\n")
        if not errors:
            out.write("OK\n")
    print(open(args.output).read(), end="")
    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()
