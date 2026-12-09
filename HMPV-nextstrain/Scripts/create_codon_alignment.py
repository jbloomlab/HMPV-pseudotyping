#!/usr/bin/env python3
"""
create_codon_alignment.py
=========================
Build a codon alignment from a protein alignment and the matching unaligned codon
sequences: every amino-acid column becomes the 3 nucleotides of its codon and every
gap column becomes '---'.

Safety checks (the script exits non-zero if any fails):
  * the protein alignment and codon FASTA contain exactly the same sequence IDs
  * each codon sequence is exactly 3 x its number of aligned residues
  * every codon translates to the aligned amino acid (codons with ambiguity codes,
    and residues 'X', are not compared)

Example
  python create_codon_alignment.py --protein-alignment protein.fasta \
      --codon-fasta codon.fasta --output codon_alignment.fasta
"""

import argparse
import sys
from collections import Counter

from Bio import SeqIO
from Bio.Data import CodonTable

TABLE = CodonTable.standard_dna_table.forward_table      # codon -> amino acid (no stops)
UNAMBIGUOUS = set("ACGT")


def read_unique(path):
    records = list(SeqIO.parse(path, "fasta"))
    duplicated = sorted(i for i, c in Counter(r.id for r in records).items() if c > 1)
    if duplicated:
        sys.exit(f"ERROR: duplicate sequence IDs in {path}: {duplicated[:10]}")
    return {r.id: str(r.seq).upper() for r in records}


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--protein-alignment", required=True)
    parser.add_argument("--codon-fasta", required=True, help="Unaligned codon sequences")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    protein = read_unique(args.protein_alignment)
    codon = read_unique(args.codon_fasta)

    only_protein = sorted(set(protein) - set(codon))
    only_codon = sorted(set(codon) - set(protein))
    if only_protein or only_codon:
        sys.exit("ERROR: sequence IDs differ between the protein alignment and codon FASTA. "
                 f"Only in protein alignment: {only_protein[:5]}; only in codon FASTA: {only_codon[:5]}")

    problems = []
    with open(args.output, "w") as out:
        for strain, aligned in protein.items():
            nucleotides = codon[strain]
            n_residues = len(aligned) - aligned.count("-")
            if len(nucleotides) != 3 * n_residues:
                problems.append(f"{strain}: {n_residues} aligned residues need {3 * n_residues} nt "
                                f"but the codon sequence has {len(nucleotides)}")
                continue
            pieces, position = [], 0
            for column, amino_acid in enumerate(aligned, start=1):
                if amino_acid == "-":
                    pieces.append("---")
                    continue
                triplet = nucleotides[position:position + 3]
                position += 3
                if amino_acid != "X" and set(triplet) <= UNAMBIGUOUS and TABLE.get(triplet) != amino_acid:
                    problems.append(f"{strain}: column {column}: codon {triplet} translates to "
                                    f"{TABLE.get(triplet, '*')} but the alignment has {amino_acid}")
                pieces.append(triplet)
            out.write(f">{strain}\n{''.join(pieces)}\n")

    if problems:
        shown = "\n  ".join(problems[:10])
        sys.exit(f"ERROR: {len(problems)} inconsistency(ies) between protein alignment and codon "
                 f"sequences (first {min(10, len(problems))}):\n  {shown}")
    print(f"Wrote codon alignment for {len(protein)} sequences to {args.output}")


if __name__ == "__main__":
    main()
