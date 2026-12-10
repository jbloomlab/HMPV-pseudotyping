#!/usr/bin/env python3
"""
assign_sublineages.py
=====================
Give every sequence a sub-lineage label (B1, B2, A1, A2.1, A2.2.1, A2.2.2, ...) from the clade
mutation tables, or 'unclassified' with a reason. See sublineage_lib.py for the table format
and for how a sequence is scored.

Datasets
  Each --dataset gives an alignment (a dataset's ungapped codon alignment, so its columns are
  the CDS positions of the dataset's reference), the mutation table for it, and the accession
  of the reference the table is numbered against. That reference must be in the alignment; the
  script checks that the numbering is not shifted, by comparing the table's 'from' bases with
  the reference sequence at shifts of -3..+3.
  A dataset can be a whole gene (HMPV_F) or a lineage dataset (HMPV_G_A).

Restricting to the right lineage
  With --lineages (the output of assign_lineages.py) a sequence can only receive a label that
  starts with its own lineage ('A' sequences: A1, A2.1, ...; 'B' sequences: B1, B2).

Combining genes
  The label of an accession comes from the first gene in --gene-priority that classifies it.
  If two genes classify it differently it is flagged conflict = yes, and the higher-priority
  gene wins.

Outputs
  --output  TSV: accession, sub_lineage, decided_by, score, margin, coverage, reason, conflict,
            call_<gene> ...
  --report  counts, scores, the numbering check and, with --truth, a table against known labels

Example
  python assign_sublineages.py --dataset HMPV_F Results/HMPV_F/Alignments/codon_ungapped.fasta \
      F_mutations.tsv NC_039199 --labels A1 A2.1 A2.2.1 A2.2.2 B1 B2 \
      --parents A2.2.1=A2.2 A2.2.2=A2.2 --lineages lineage_assignments.tsv --lineage-names A B \
      --gene-priority HMPV_G HMPV_F --output assignments.tsv --report report.txt
"""

import argparse
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

from sublineage_lib import (UNCLASSIFIED, accession_of, build_profiles, call_labels, load_alignment,
                            numbering_check, read_mutation_table, score_profiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", nargs=4, action="append", required=True,
                        metavar=("NAME", "ALIGNMENT", "MUTATIONS", "REFERENCE"))
    parser.add_argument("--labels", nargs="+", required=True, help="Labels to report")
    parser.add_argument("--parents", nargs="*", default=[], metavar="CHILD=PARENT")
    parser.add_argument("--lineages", help="TSV with columns accession, lineage")
    parser.add_argument("--lineage-names", nargs="*", default=[], help="e.g. A B")
    parser.add_argument("--exclude", nargs="*", default=[], metavar="DATASET=ACCESSION",
                        help="Accessions to skip in one dataset (its outgroup)")
    parser.add_argument("--gene-priority", nargs="+", required=True)
    parser.add_argument("--min-score", type=float, default=0.7)
    parser.add_argument("--min-margin", type=float, default=0.1)
    parser.add_argument("--min-coverage", type=float, default=0.5)
    parser.add_argument("--truth", help="TSV (accession, label) of known labels, for the report")
    parser.add_argument("--output", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    parents = dict(p.split("=", 1) for p in args.parents)
    lineage_of = {}
    if args.lineages:
        lineage_of = pd.read_csv(args.lineages, sep="\t", dtype=str).set_index("accession").lineage.to_dict()
    skip = defaultdict(set)
    for entry in args.exclude:
        dataset, _, accession = entry.partition("=")
        skip[dataset].add(accession)

    def gene_of(dataset):
        return dataset if dataset in args.gene_priority else dataset.rsplit("_", 1)[0]

    lines, warnings, per_dataset = [], [], {}
    for name, alignment, mutations, reference in args.dataset:
        gene = gene_of(name)
        try:
            table = read_mutation_table(mutations)
            profiles, problems = build_profiles(table, args.labels, parents)
            ids, matrix = load_alignment(alignment)
        except (ValueError, OSError) as exc:
            sys.exit(f"ERROR: {exc}")
        if name in args.gene_priority:      # a whole-gene dataset must define every label; a lineage dataset need not
            warnings += [f"{name}: {p}" for p in problems]
        accessions = [accession_of(i) for i in ids]
        if reference not in accessions:
            sys.exit(f"ERROR: {name}: the numbering reference {reference} is not in {alignment}")
        ref_row = matrix[accessions.index(reference)]
        reference_bases = "".join("ACGT"[b] if b >= 0 else "N" for b in ref_row)
        check = numbering_check(table, reference_bases)
        unshifted = check[0][0]
        best_shift = max(check, key=lambda o: check[o][0])
        lines.append(f"[{name}] numbering check against {reference}: 'from' bases equal the reference at "
                     f"{unshifted}/{check[0][1]} sites unshifted; best shifted alternative "
                     f"{max(v[0] for o, v in check.items() if o != 0)}")
        if best_shift != 0 and check[0][1] >= 20:     # with only a few sites a shift can win by chance
            sys.exit(f"ERROR: {name}: the mutation numbering looks shifted by {best_shift:+d} relative to "
                     f"{reference} ({check[best_shift][0]} matching 'from' bases vs {unshifted} unshifted)")
        ignored = sum(t["ignored_rows"] for t in table.values())
        lines.append(f"[{name}] profiles: " + "; ".join(f"{l} {len(p)} sites" for l, p in profiles.items())
                     + (f"; {ignored} non-nucleotide row(s) not used" if ignored else ""))
        keep = [k for k, a in enumerate(accessions) if a not in skip[name]]
        labels, score, coverage = score_profiles(matrix[keep], profiles)
        allowed = []
        for k in keep:
            lineage = lineage_of.get(accessions[k]) if args.lineages else None
            if args.lineages:
                allowed.append({l for l in labels if lineage and any(l.startswith(n) and lineage == n for n in args.lineage_names)})
            else:
                allowed.append(set(labels))
        calls, reasons, scores, margins, covs = call_labels(labels, score, coverage, allowed,
                                                            args.min_score, args.min_margin, args.min_coverage)
        per_dataset[name] = {accessions[k]: dict(call=c, reason=r, score=s, margin=m, coverage=cv, dataset=name)
                             for k, c, r, s, m, cv in zip(keep, calls, reasons, scores, margins, covs)}

    by_gene = defaultdict(dict)
    for dataset, result in per_dataset.items():
        gene = gene_of(dataset)
        shared = set(by_gene[gene]) & set(result)
        if shared:
            sys.exit(f"ERROR: two datasets of gene {gene} contain the same accession(s), e.g. {sorted(shared)[:3]}; "
                     "datasets of one gene must not overlap (for example one per lineage)")
        by_gene[gene].update(result)
    genes = [g for g in args.gene_priority if g in by_gene]
    rows = []
    for accession in sorted({a for r in by_gene.values() for a in r}):
        results = {g: by_gene[g][accession] for g in genes if accession in by_gene[g]}
        decided = next((g for g in genes if g in results and results[g]["call"] != UNCLASSIFIED), None)
        chosen_gene = decided or next(g for g in genes if g in results)
        chosen = results[chosen_gene]
        classified = {r["call"] for r in results.values() if r["call"] != UNCLASSIFIED}
        row = {"accession": accession, "sub_lineage": chosen["call"], "decided_by": chosen["dataset"],
               "score": "" if pd.isna(chosen["score"]) else round(chosen["score"], 3),
               "margin": "" if pd.isna(chosen["margin"]) else round(chosen["margin"], 3),
               "coverage": "" if pd.isna(chosen["coverage"]) else round(chosen["coverage"], 3),
               "reason": chosen["reason"], "conflict": "yes" if len(classified) > 1 else "no"}
        for g in genes:
            row[f"call_{g}"] = results[g]["call"] if g in results else ""
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv(args.output, sep="\t", index=False)

    lines.append(f"datasets: {', '.join(per_dataset)}; gene priority: {', '.join(genes)}; "
                 f"thresholds: score >= {args.min_score}, margin >= {args.min_margin}, coverage >= {args.min_coverage}")
    lines.append(f"accessions: {len(table)}; assigned labels:")
    lines += [f"  {label}: {n}" for label, n in table.sub_lineage.value_counts().items()]
    for dataset, result in per_dataset.items():
        c = Counter(v["call"] for v in result.values())
        lines.append(f"  [{dataset}] " + ", ".join(f"{k}: {v}" for k, v in sorted(c.items())))
    un = table[table.sub_lineage == UNCLASSIFIED]
    lines.append("unclassified by reason: " + (", ".join(f"{k}: {v}" for k, v in un.reason.value_counts().items()) or "none"))
    cls = table[table.sub_lineage != UNCLASSIFIED].copy()
    if len(cls):
        for col in ("score", "margin"):
            cls[col] = pd.to_numeric(cls[col])
        summary = cls.groupby("sub_lineage").agg(n=("accession", "size"), score_median=("score", "median"),
                                                 margin_median=("margin", "median"), margin_min=("margin", "min"))
        lines.append("per label (classified sequences):")
        lines += ["  " + l for l in summary.round(2).to_string().split("\n")]
    conflicts = table[table.conflict == "yes"]
    lines.append(f"accessions classified differently by two genes: {len(conflicts)}")
    if args.truth:
        truth = pd.read_csv(args.truth, sep="\t", dtype=str).drop_duplicates("accession").set_index("accession").label
        joined = table.set_index("accession").join(truth.rename("truth"), how="inner")
        lines.append(f"comparison with {len(joined)} known labels (rows = known label):")
        lines += ["  " + l for l in pd.crosstab(joined.truth, joined.sub_lineage).to_string().split("\n")]
        lines.append(f"  agreement: {(joined.truth == joined.sub_lineage).mean():.1%}")
    lines += [f"WARNING: {w}" for w in warnings]
    open(args.report, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
