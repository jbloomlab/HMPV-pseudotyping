#!/usr/bin/env python3
"""
calculate_variation.py
======================
Per-site amino-acid variability from a protein alignment: Shannon entropy and the
effective number of amino acids.

    entropy_x     = -sum_r p(r,x) * ln p(r,x)      (r over the 20 amino acids and '*')
    n_effective_x = exp(entropy_x)

Gaps ('-') and ambiguous characters (X, B, Z, J, U, O, ...) are excluded from p. The
number of sites is taken from the alignment (it was hard-coded to 525 before).
A site with no unambiguous residue gets NaN entropy and n_effective.

Output columns: site, <count of each residue>, n_valid, entropy, n_effective

Example
  python calculate_variation.py --protein-alignment protein_ungapped.fasta --output variation.csv
"""

import argparse
import sys

import numpy as np
import pandas as pd
from Bio import AlignIO

RESIDUES = list("ARNDCEQGHILKMFPSTWYV") + ["*"]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--protein-alignment", required=True)
    parser.add_argument("--output", required=True, help="Output CSV")
    args = parser.parse_args()

    alignment = AlignIO.read(args.protein_alignment, "fasta")
    n_sites = alignment.get_alignment_length()
    letters = np.array([list(str(record.seq).upper()) for record in alignment])   # seqs x sites

    counts = pd.DataFrame({residue: (letters == residue).sum(axis=0) for residue in RESIDUES})
    n_valid = counts.sum(axis=1).to_numpy()
    ignored = {str(c) for c in np.unique(letters)} - set(RESIDUES) - {"-"}

    with np.errstate(divide="ignore", invalid="ignore"):
        fractions = counts.to_numpy() / n_valid[:, None]
        terms = np.where(fractions > 0, fractions * np.log(fractions), 0.0)
        entropy = -terms.sum(axis=1) + 0.0     # + 0.0 turns -0.0 into 0.0
    entropy[n_valid == 0] = np.nan

    result = counts.copy()
    result.insert(0, "site", np.arange(1, n_sites + 1))
    result["n_valid"] = n_valid
    result["entropy"] = entropy
    result["n_effective"] = np.exp(entropy)
    result.to_csv(args.output, index=False)

    print(f"{len(alignment)} sequences x {n_sites} sites written to {args.output}")
    if ignored:
        print(f"Excluded non-standard characters from the calculation: {sorted(ignored)}")
    if (n_valid == 0).any():
        print(f"Warning: {(n_valid == 0).sum()} site(s) have no unambiguous residue (NaN)", file=sys.stderr)


if __name__ == "__main__":
    main()
