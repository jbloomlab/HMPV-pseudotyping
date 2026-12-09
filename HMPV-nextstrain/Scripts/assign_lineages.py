#!/usr/bin/env python3
"""
assign_lineages.py
==================
Assign every sequence to a lineage (e.g. HMPV A or B) by its identity to anchor
sequences, using all genes together.

Method
  * For each gene alignment, a sequence's score for a lineage is its highest identity to
    any anchor of that lineage (over alignment columns where both are A/C/G/T).
  * The gene's call is the lineage with the highest score. Its MARGIN is the score
    difference between the best and the second-best lineage.
  * Calls are combined per ACCESSION (sequences are named <accession>_<date>): the call
    with the largest margin across genes wins. This matters because one gene can be
    ambiguous where another is decisive (for HMPV, F is conserved between A and B, but G
    separates them clearly).
  * The winner must have margin >= --min-margin and >= --min-overlap compared nucleotides,
    otherwise the accession is 'unclassified'.
  * Anchors are assigned to their own lineage by definition.

Outputs
  --output  TSV: accession, lineage, margin, decided_by, genes_used, conflict,
            and call_<gene> / margin_<gene> for every gene
  --report  text summary (counts, conflicts, unclassified accessions, warnings)

Exit status is non-zero if no gene alignment contains an anchor for every lineage.

Example
  python assign_lineages.py \
      --alignments HMPV_F=F/codon.fasta HMPV_G=G/codon.fasta \
      --anchor A NC_039199 --anchor B MZ221204 \
      --exclude NC_039231 --output lineage_assignments.tsv --report report.txt
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd
from Bio import SeqIO

DATE_SUFFIX = re.compile(r"_(?:\d{4}|XXXX)-(?:\d{2}|XX)-(?:\d{2}|XX)$")
UNAMBIGUOUS = np.zeros(256, dtype=bool)
UNAMBIGUOUS[[ord(c) for c in "ACGT"]] = True


def accession_of(strain):
    """'PV218051_2024-10-30' -> 'PV218051'; 'NC_039199_XXXX-XX-XX' -> 'NC_039199'."""
    return DATE_SUFFIX.sub("", strain)


def load_alignment(path):
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        sys.exit(f"ERROR: no sequences in {path}")
    lengths = {len(r.seq) for r in records}
    if len(lengths) != 1:
        sys.exit(f"ERROR: {path} is not an alignment (sequence lengths differ)")
    ids = [r.id for r in records]
    matrix = np.vstack([np.frombuffer(str(r.seq).upper().encode(), dtype=np.uint8) for r in records])
    return ids, matrix


def identity_to(anchor, matrix):
    """Identity (and number of compared columns) of every row of `matrix` to `anchor`."""
    valid = UNAMBIGUOUS[matrix] & UNAMBIGUOUS[anchor][None, :]
    compared = valid.sum(axis=1)
    same = ((matrix == anchor[None, :]) & valid).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        identity = np.where(compared > 0, same / compared, np.nan)
    return identity, compared


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--alignments", nargs="+", required=True, metavar="GENE=FILE",
                        help="Codon (nucleotide) alignments, one per gene")
    parser.add_argument("--anchor", nargs="+", action="append", required=True, metavar="LINEAGE ACCESSION",
                        help="Lineage name followed by one or more anchor accessions (repeat per lineage)")
    parser.add_argument("--exclude", nargs="*", default=[], help="Accessions not to classify (e.g. outgroups)")
    parser.add_argument("--min-margin", type=float, default=0.02)
    parser.add_argument("--min-overlap", type=int, default=150)
    parser.add_argument("--output", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    anchors = {}
    for entry in args.anchor:
        if len(entry) < 2:
            sys.exit("ERROR: --anchor needs a lineage name and at least one accession")
        anchors[entry[0]] = entry[1:]
    lineages = list(anchors)
    if len(lineages) < 2:
        sys.exit("ERROR: at least two lineages are needed")
    anchor_owner = {}
    for lineage, accessions in anchors.items():
        for accession in accessions:
            if accession in anchor_owner:
                sys.exit(f"ERROR: anchor {accession} is listed for both {anchor_owner[accession]} and {lineage}")
            anchor_owner[accession] = lineage
    excluded = set(args.exclude)

    warnings, per_gene = [], {}
    for spec in args.alignments:
        gene, _, path = spec.partition("=")
        if not path:
            sys.exit(f"ERROR: --alignments entries must look like GENE=FILE, got '{spec}'")
        ids, matrix = load_alignment(path)
        row_of = {accession_of(i): k for k, i in enumerate(ids)}
        anchor_rows = {L: [row_of[a] for a in accs if a in row_of] for L, accs in anchors.items()}
        for lineage, accs in anchors.items():
            absent = [a for a in accs if a not in row_of]
            if absent:
                warnings.append(f"{gene}: anchor(s) for lineage {lineage} not in the alignment: {absent}")
        if any(not rows for rows in anchor_rows.values()):
            warnings.append(f"{gene}: skipped (no anchor present for every lineage)")
            continue

        score = np.full((len(ids), len(lineages)), np.nan)
        overlap = np.full(len(ids), np.iinfo(np.int64).max)
        for j, lineage in enumerate(lineages):
            per_anchor = []
            for r in anchor_rows[lineage]:
                identity, compared = identity_to(matrix[r], matrix)
                per_anchor.append(identity)
                overlap = np.minimum(overlap, compared)
            score[:, j] = np.nanmax(np.vstack(per_anchor), axis=0)
        order = np.argsort(-np.nan_to_num(score, nan=-1.0), axis=1)
        best = order[:, 0]
        top = score[np.arange(len(ids)), best]
        second = score[np.arange(len(ids)), order[:, 1]]
        per_gene[gene] = {"ids": ids, "call": [lineages[b] for b in best], "margin": top - second,
                          "overlap": overlap, "anchor_rows": {r for rs in anchor_rows.values() for r in rs}}

    if not per_gene:
        sys.exit("ERROR: no gene alignment contains an anchor for every lineage:\n  " + "\n  ".join(warnings))
    for lineage, accs in anchors.items():
        if not any(a in {accession_of(i) for g in per_gene.values() for i in g["ids"]} for a in accs):
            sys.exit(f"ERROR: none of the anchors for lineage {lineage} ({accs}) is in any usable alignment")

    # ── combine genes per accession ──
    evidence = {}
    for gene, g in per_gene.items():
        for k, strain in enumerate(g["ids"]):
            accession = accession_of(strain)
            if accession in excluded:
                continue
            if accession in anchor_owner:
                call, margin, overlap, source = anchor_owner[accession], 1.0, g["overlap"][k], "anchor"
            else:
                call, margin, overlap, source = g["call"][k], g["margin"][k], g["overlap"][k], "identity"
            evidence.setdefault(accession, {})[gene] = (call, margin, overlap, source)

    rows = []
    genes = list(per_gene)
    for accession, by_gene in evidence.items():
        decided_by = max(by_gene, key=lambda gn: -1 if np.isnan(by_gene[gn][1]) else by_gene[gn][1])
        call, margin, overlap, source = by_gene[decided_by]
        confident = source == "anchor" or (not np.isnan(margin) and margin >= args.min_margin
                                           and overlap >= args.min_overlap)
        confident_calls = {c for c, m, o, s in by_gene.values()
                           if s == "anchor" or (not np.isnan(m) and m >= args.min_margin and o >= args.min_overlap)}
        row = {"accession": accession, "lineage": call if confident else "unclassified",
               "margin": round(float(margin), 4) if not np.isnan(margin) else "",
               "decided_by": "anchor" if source == "anchor" else decided_by,
               "genes_used": len(by_gene), "conflict": "yes" if len(confident_calls) > 1 else "no"}
        for gene in genes:
            c, m, _, _ = by_gene.get(gene, ("", np.nan, 0, ""))
            row[f"call_{gene}"] = c
            row[f"margin_{gene}"] = "" if np.isnan(m) else round(float(m), 4)
        rows.append(row)

    table = pd.DataFrame(rows).sort_values("accession")
    table.to_csv(args.output, sep="\t", index=False)

    counts = table.lineage.value_counts()
    lines = [f"accessions classified: {len(table)} (from {len(genes)} gene alignment(s): {', '.join(genes)})"]
    lines += [f"  {lineage}: {int(counts.get(lineage, 0))}" for lineage in lineages]
    lines.append(f"  unclassified: {int(counts.get('unclassified', 0))}")
    lines.append(f"anchors: " + "; ".join(f"{L}: {', '.join(a)}" for L, a in anchors.items()))
    conflicts = table[table.conflict == "yes"]
    lines.append(f"accessions where genes disagreed (resolved by the larger margin): {len(conflicts)}")
    for r in conflicts.itertuples():
        lines.append(f"  {r.accession}: {r.lineage} (decided by {r.decided_by}, margin {r.margin})")
    for r in table[table.lineage == "unclassified"].itertuples():
        lines.append(f"unclassified: {r.accession} (margin {r.margin}, genes used {r.genes_used})")
    numeric = pd.to_numeric(table[table.decided_by != "anchor"].margin, errors="coerce")
    if len(numeric):
        lines.append(f"smallest margin among classified accessions: {numeric[table.loc[numeric.index, 'lineage'] != 'unclassified'].min():.3f}")
    lines += [f"WARNING: {w}" for w in warnings]
    open(args.report, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
