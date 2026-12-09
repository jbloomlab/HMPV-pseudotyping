#!/usr/bin/env python3
"""
root_and_remove_outgroup.py
===========================
Root a tree on an outgroup tip, then remove the outgroup from the tree and from the
protein and codon alignments. Adapted from Jesse Bloom's root_and_remove_outgroup
notebook.

Example
  python root_and_remove_outgroup.py --tree tree_raw.nwk --outgroup NC_039231_XXXX-XX-XX \
      --protein-alignment protein.fasta --codon-alignment codon.fasta \
      --out-tree tree.nwk --out-protein-alignment protein_no_og.fasta \
      --out-codon-alignment codon_no_og.fasta
"""

import argparse
import sys

from Bio import Phylo, SeqIO


def root_and_remove_outgroup(input_tree, output_tree, outgroup):
    tree = Phylo.read(input_tree, "newick")
    tips_before = len(tree.get_terminals())
    if not any(tip.name == outgroup for tip in tree.get_terminals()):
        sys.exit(f"ERROR: outgroup '{outgroup}' is not a tip of {input_tree}")

    tree.root_with_outgroup(outgroup)
    # The new root has two children: the outgroup tip and everything else. Keep the latter.
    others = [c for c in tree.root.clades if not (c.is_terminal() and c.name == outgroup)]
    if len(others) != 1:
        sys.exit(f"ERROR: expected the new root to have one non-outgroup child, found {len(others)}")
    tree.root = others[0]

    tips_after = len(tree.get_terminals())
    if any(tip.name == outgroup for tip in tree.get_terminals()) or tips_after != tips_before - 1:
        sys.exit("ERROR: outgroup removal did not remove exactly the outgroup tip")
    Phylo.write(tree, output_tree, "newick")


def remove_sequence_from_alignment(input_alignment, output_alignment, outgroup):
    records = list(SeqIO.parse(input_alignment, "fasta"))
    kept = [r for r in records if r.id != outgroup]
    if len(kept) != len(records) - 1:
        sys.exit(f"ERROR: expected exactly one '{outgroup}' sequence in {input_alignment}, "
                 f"found {len(records) - len(kept)}")
    SeqIO.write(kept, output_alignment, "fasta")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tree", required=True)
    parser.add_argument("--outgroup", required=True, help="Outgroup tip name")
    parser.add_argument("--protein-alignment", required=True)
    parser.add_argument("--codon-alignment", required=True)
    parser.add_argument("--out-tree", required=True)
    parser.add_argument("--out-protein-alignment", required=True)
    parser.add_argument("--out-codon-alignment", required=True)
    args = parser.parse_args()

    root_and_remove_outgroup(args.tree, args.out_tree, args.outgroup)
    remove_sequence_from_alignment(args.protein_alignment, args.out_protein_alignment, args.outgroup)
    remove_sequence_from_alignment(args.codon_alignment, args.out_codon_alignment, args.outgroup)
    print(f"Rooted the tree with {args.outgroup} and removed it from the tree and both alignments")


if __name__ == "__main__":
    main()
