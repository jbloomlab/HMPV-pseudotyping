#!/usr/bin/env python3
"""
add_colorings.py
================
Write a copy of an Auspice configuration JSON with extra colorings added to its `colorings`
list. Everything else in the file (existing colorings, panels, defaults, ...) is kept exactly.

Why not `augur export v2 --color-by-metadata`? Giving that option makes Augur ignore the
`colorings` of the configuration file, so the region/country colorings would disappear. Adding
the entries to a copy of the configuration keeps them.

A coloring whose key is already present is left alone. If the configuration defines no
`colorings` list at all (Augur then chooses colorings itself), the copy is written unchanged
and a warning is printed.

Example
  python add_colorings.py --config auspice_config.json --coloring lineage Lineage \
      --coloring sub_lineage Sub-lineage --output auspice_config_labels.json
"""

import argparse
import json


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True)
    parser.add_argument("--coloring", nargs=2, action="append", default=[], metavar=("KEY", "TITLE"))
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.config, encoding="utf-8") as fh:
        config = json.load(fh)
    colorings = config.get("colorings")
    if colorings is None:
        print("WARNING: the Auspice configuration defines no 'colorings'; copied unchanged "
              "(adding one would remove Augur's automatic colorings)")
    else:
        existing = {c.get("key") for c in colorings}
        for key, title in args.coloring:
            if key in existing:
                print(f"The configuration already has a '{key}' coloring; left as it is")
            else:
                colorings.append({"key": key, "title": title, "type": "categorical"})
                print(f"Added the '{key}' coloring")
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(config, fh, indent=2)
        fh.write("\n")


if __name__ == "__main__":
    main()
