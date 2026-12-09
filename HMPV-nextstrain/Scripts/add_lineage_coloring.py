#!/usr/bin/env python3
"""
add_lineage_coloring.py
=======================
Write a copy of an Auspice configuration JSON with a `lineage` coloring added to its
`colorings` list. Everything else in the file (existing colorings, panels, defaults, ...)
is kept exactly as it is.

Why not `augur export v2 --color-by-metadata lineage`? Giving that option makes Augur ignore
the `colorings` of the Auspice configuration file, so the region/country colorings would
disappear. Adding the entry to a copy of the configuration keeps them.

If the configuration already has a `lineage` coloring, or defines no `colorings` list at all
(Augur then chooses colorings itself), the copy is written unchanged and a warning is printed.

Example
  python add_lineage_coloring.py --config auspice_config.json --output auspice_config_lineage.json
"""

import argparse
import json


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, help="Auspice configuration JSON")
    parser.add_argument("--output", required=True)
    parser.add_argument("--key", default="lineage", help="Metadata column to colour by")
    parser.add_argument("--title", default="Lineage")
    args = parser.parse_args()

    with open(args.config, encoding="utf-8") as fh:
        config = json.load(fh)
    colorings = config.get("colorings")
    if colorings is None:
        print("WARNING: the Auspice configuration defines no 'colorings'; copied unchanged "
              "(adding one would remove Augur's automatic colorings)")
    elif any(c.get("key") == args.key for c in colorings):
        print(f"The configuration already has a '{args.key}' coloring; copied unchanged")
    else:
        colorings.append({"key": args.key, "title": args.title, "type": "categorical"})
        print(f"Added the '{args.key}' coloring after {len(colorings) - 1} existing coloring(s)")
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(config, fh, indent=2)
        fh.write("\n")


if __name__ == "__main__":
    main()
