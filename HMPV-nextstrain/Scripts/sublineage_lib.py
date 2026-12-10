"""
sublineage_lib.py
=================
Shared code for assign_sublineages.py.

MUTATION TABLE (the input format)
  A tab-separated file with a header row and four columns:

      clade   kind   type   mutations

  clade      name of a clade, e.g. A1 or B2. A clade that is only the parent of reported clades
             (A2.2, parent of A2.2.1 and A2.2.2) is listed the same way.
  kind       'nuc' for nucleotide mutations. Rows of any other kind (amino-acid mutations,
             named after the protein) are read but not used to classify.
  type       'unique', 'homoplasies' or 'reversionsToRoot'
  mutations  comma-separated, written <from><position><to>, e.g. C831G, numbered against the
             reference sequence of the dataset (1 = the first base of the CDS)

  unique            the mutation occurs on this clade's defining branch and nowhere else
  homoplasies       it occurs on the defining branch and also elsewhere in the tree
  reversionsToRoot  the mutation restores the root state, so the allele is shared with every
                    clade that never left it. These sites are NOT used to classify. They
                    normally also appear in a 'homoplasies' row; that row is ignored too.

HOW A SEQUENCE IS CLASSIFIED
  Each reported clade has a PROFILE: the alleles (the 'to' bases) at the sites of its own
  mutations and of its ancestors' (a clade's parents are listed in the configuration; where a
  child and its parent disagree at a site, the child's allele is used).
  For each profile:  matches    = sites where the sequence carries the profile's allele
                     mismatches = sites with a different, unambiguous base
                     missing    = gaps, N and other ambiguity codes
      score    = matches / (matches + mismatches)
      coverage = (matches + mismatches) / number of sites in the profile
  The call is the clade with the best score among those with coverage >= min_coverage, if
  score >= min_score and it beats the runner-up by at least min_margin. Otherwise the sequence
  is 'unclassified', with a reason (low_coverage, low_score, low_margin, no_lineage).
"""

import re

import numpy as np
from Bio import SeqIO

DATE_SUFFIX = re.compile(r"_(?:\d{4}|XXXX)-(?:\d{2}|XX)-(?:\d{2}|XX)$")
CODES = {c: i for i, c in enumerate("ACGT")}
MUTATION = re.compile(r"^([ACGT])(\d+)([ACGT])$")
UNCLASSIFIED = "unclassified"


def accession_of(strain):
    """'PV218051_2024-10-30' -> 'PV218051'."""
    return DATE_SUFFIX.sub("", strain)


def load_alignment(path):
    """Return (ids, matrix): matrix[i, j] is 0-3 for A/C/G/T and -1 for anything else."""
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise ValueError(f"no sequences in {path}")
    if len({len(r.seq) for r in records}) != 1:
        raise ValueError(f"{path} is not an alignment (sequence lengths differ)")
    lookup = np.full(256, -1, dtype=np.int8)
    for base, code in CODES.items():
        lookup[ord(base)] = code
    matrix = np.vstack([lookup[np.frombuffer(str(r.seq).upper().encode(), dtype=np.uint8)] for r in records])
    return [r.id for r in records], matrix


def read_mutation_table(path):
    """Parse a mutation table.

    Returns {clade: {"sites": {site: (from_base, to_base, type)}, "reversions": set(site),
                     "ignored_rows": int}} for the nucleotide rows. Raises ValueError with the
    line number on a malformed mutation.
    """
    clades = {}
    header_seen = False
    with open(path, encoding="utf-8") as fh:
        for number, line in enumerate(fh, start=1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if not header_seen:
                header_seen = True              # the first non-comment line is the header
                continue
            parts = [p.strip() for p in line.rstrip("\n").split("\t")]
            if len(parts) < 4:
                raise ValueError(f"{path}, line {number}: expected 4 tab-separated columns, found {len(parts)}")
            clade, kind, mtype, mutations = parts[:4]
            entry = clades.setdefault(clade, {"sites": {}, "reversions": set(), "ignored_rows": 0})
            if kind.lower() != "nuc":
                entry["ignored_rows"] += 1
                continue
            if mtype not in ("unique", "homoplasies", "reversionsToRoot"):
                raise ValueError(f"{path}, line {number}: unknown mutation type '{mtype}' "
                                 "(use unique, homoplasies or reversionsToRoot)")
            for token in filter(None, (t.strip() for t in mutations.split(","))):
                match = MUTATION.match(token)
                if not match:
                    raise ValueError(f"{path}, line {number}: cannot read mutation '{token}' "
                                     "(expected e.g. C831G)")
                site = int(match.group(2))
                if mtype == "reversionsToRoot":
                    entry["reversions"].add(site)
                else:
                    previous = entry["sites"].get(site)
                    if previous and previous[1] != match.group(3):
                        raise ValueError(f"{path}, line {number}: clade {clade} has two different alleles at site {site}")
                    entry["sites"][site] = (match.group(1), match.group(3), mtype)
    return clades


def build_profiles(table, labels, parents):
    """Cumulative profile {label: {site: allele}} for every reported label.

    Sites flagged reversionsToRoot are dropped from the clade that flags them.
    Returns (profiles, problems).
    """
    def own(clade):
        entry = table.get(clade)
        if entry is None:
            return {}
        return {s: v[1] for s, v in entry["sites"].items() if s not in entry["reversions"]}

    profiles, problems = {}, []
    for label in labels:
        if label not in table:
            problems.append(f"{label}: no rows in the mutation table")
            continue
        chain, node = [], label
        while node is not None:
            if node in chain:
                raise ValueError(f"the parents of {label} form a cycle")
            chain.append(node)
            node = parents.get(node)
        profile = {}
        for clade in reversed(chain):            # parent first, so a child's allele overrides
            profile.update(own(clade))
        if not profile:
            problems.append(f"{label}: no usable (non-reversion) nucleotide mutations")
            continue
        profiles[label] = profile
    return profiles, problems


def numbering_check(table, reference_bases, offsets=range(-3, 4)):
    """How many 'from' bases equal the reference base at each shift of the numbering.

    The 'from' base is the root's, so it need not equal the reference everywhere, but an
    unshifted numbering should match clearly more often than any shifted one.
    """
    entries = [(s, v[0]) for t in table.values() for s, v in t["sites"].items()]
    result = {}
    for offset in offsets:
        hits = sum(1 for s, b in entries
                   if 1 <= s + offset <= len(reference_bases) and reference_bases[s + offset - 1] == b)
        result[offset] = (hits, len(entries))
    return result


def score_profiles(matrix, profiles):
    """Return (labels, score, coverage); the last two are arrays of shape (rows, labels)."""
    labels = list(profiles)
    score = np.full((matrix.shape[0], len(labels)), np.nan)
    coverage = np.zeros_like(score)
    for k, label in enumerate(labels):
        sites = sorted(profiles[label])
        observed = matrix[:, [s - 1 for s in sites]]
        alleles = np.array([CODES[profiles[label][s]] for s in sites])
        matches = (observed == alleles[None, :]).sum(axis=1)
        mismatches = ((observed >= 0) & (observed != alleles[None, :])).sum(axis=1)
        covered = matches + mismatches
        coverage[:, k] = covered / len(sites)
        with np.errstate(divide="ignore", invalid="ignore"):
            score[:, k] = np.where(covered > 0, matches / covered, np.nan)
    return labels, score, coverage


def call_labels(labels, score, coverage, allowed, min_score, min_margin, min_coverage):
    """Pick a label for every row. `allowed[i]` is the set of labels row i may take.

    Returns lists: calls, reasons, best_score, margin, best_coverage.
    """
    calls, reasons, scores, margins, covs = [], [], [], [], []
    for i in range(score.shape[0]):
        candidates = [k for k, l in enumerate(labels) if l in allowed[i]]
        if not candidates:
            calls.append(UNCLASSIFIED); reasons.append("no_lineage")
            scores.append(np.nan); margins.append(np.nan); covs.append(np.nan)
            continue
        covered = [k for k in candidates if coverage[i, k] >= min_coverage and not np.isnan(score[i, k])]
        if not covered:
            best = max(candidates, key=lambda k: coverage[i, k])
            calls.append(UNCLASSIFIED); reasons.append("low_coverage")
            scores.append(np.nan); margins.append(np.nan); covs.append(coverage[i, best])
            continue
        order = sorted(covered, key=lambda k: -score[i, k])
        best = order[0]
        second = score[i, order[1]] if len(order) > 1 else 0.0
        margin = score[i, best] - second
        scores.append(score[i, best]); margins.append(margin); covs.append(coverage[i, best])
        if score[i, best] < min_score:
            calls.append(UNCLASSIFIED); reasons.append("low_score")
        elif margin < min_margin:
            calls.append(UNCLASSIFIED); reasons.append("low_margin")
        else:
            calls.append(labels[best]); reasons.append("")
    return calls, reasons, scores, margins, covs
