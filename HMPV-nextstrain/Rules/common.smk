# Description:
# Helpers shared by all rule files.

import copy
import os
import re
import shlex

from snakemake.exceptions import WorkflowError
from snakemake.utils import validate

def _check_config(cfg):
    """Cross-field checks that a JSON schema cannot express, plus input-file existence."""
    problems = []
    for gene, g in cfg["genes"].items():
        if g["min_seq_length"] > g["max_seq_length"]:
            problems.append(f"{gene}: min_seq_length ({g['min_seq_length']}) > max_seq_length ({g['max_seq_length']})")
        if g["orf_min_size"] % 3:
            problems.append(f"{gene}: orf_min_size ({g['orf_min_size']}) is not a multiple of 3")
        for key in ("reference_genbank", "keep_ids", "auspice_description"):
            if not os.path.exists(g[key]):
                problems.append(f"{gene}: {key} file not found: {g[key]}")
        for lineage in g.get("lineage_overrides", {}):
            if lineage not in cfg["lineages"]["definitions"]:
                problems.append(f"{gene}: lineage_overrides names unknown lineage '{lineage}' "
                                f"(defined: {', '.join(cfg['lineages']['definitions'])})")
    for key in ("accession_list", "country_regions"):
        if not os.path.exists(cfg[key]):
            problems.append(f"{key} file not found: {cfg[key]}")
    for key, path in cfg["auspice"].items():
        if not os.path.exists(path):
            problems.append(f"auspice.{key} file not found: {path}")
    sub = cfg.get("sublineages", {})
    if sub.get("enabled"):
        if not cfg["lineages"]["enabled"]:
            problems.append("sublineages.enabled needs lineages.enabled (labels are restricted to the sequence's lineage)")
        unknown = [g for g in sub["gene_priority"] if g not in cfg["genes"]]
        if unknown:
            problems.append(f"sublineages.gene_priority names unknown gene(s): {unknown}")
    if cfg["lineages"]["enabled"] and len(cfg["lineages"]["definitions"]) < 2:
        problems.append("lineages.definitions needs at least two lineages when lineages.enabled is true")
    if problems:
        raise WorkflowError("Invalid configuration:\n  " + "\n  ".join(problems))


def _add_lineage_datasets(cfg):
    """Add one dataset per (gene, lineage), e.g. HMPV_G_A, to cfg["genes"].

    A lineage dataset inherits every setting of its gene and differs only in:
      * reference_accession: the lineage's reference (lineages.definitions.<L>.anchors[0], or
        genes.<gene>.lineage_overrides.<L>.reference_accession);
      * reference_genbank: a record taken from the downloaded GenBank file (a generated file);
      * outgroup: the NEXT lineage's reference for this gene, named <accession>_XXXX-XX-XX
        (subset_lineage.py gives it that date-free name);
      * auspice_title, and any other keys set in lineage_overrides.<L> (e.g. clock_rate).
    """
    lineages = list(cfg["lineages"]["definitions"])
    created = {}
    for gene, base in cfg["genes"].items():
        overrides = base.get("lineage_overrides", {})
        reference = {L: overrides.get(L, {}).get("reference_accession",
                                                 cfg["lineages"]["definitions"][L]["anchors"][0])
                     for L in lineages}
        for i, lineage in enumerate(lineages):
            name = f"{gene}_{lineage}"
            if name in cfg["genes"]:
                raise WorkflowError(f"The lineage dataset name {name} collides with a gene in config.yml")
            dataset = copy.deepcopy(base)
            dataset.pop("lineage_overrides", None)
            outgroup_lineage = lineages[(i + 1) % len(lineages)]
            dataset.update(
                parent=gene,
                lineage=lineage,
                reference_accession=reference[lineage],
                reference_genbank=f"Results/{name}/reference_record.gb",
                outgroup=f"{reference[outgroup_lineage]}_XXXX-XX-XX",
                auspice_title=f"{base['auspice_title']} (lineage {lineage})",
            )
            dataset.update({k: v for k, v in overrides.get(lineage, {}).items() if k != "reference_accession"})
            created[name] = dataset
    cfg["genes"].update(created)
    return list(created)


def _check_sublineages(cfg):
    """Checks that need the lineage datasets (HMPV_G_A, ...) to exist, so they run after expansion."""
    sub = cfg.get("sublineages", {})
    if not sub.get("enabled"):
        return
    problems = []
    for dataset, entry in sub["datasets"].items():
        if dataset not in cfg["genes"]:
            problems.append(f"sublineages.datasets: '{dataset}' is not a gene or lineage dataset "
                            f"(known: {', '.join(cfg['genes'])})")
            continue
        if entry["reference_accession"] != cfg["genes"][dataset]["reference_accession"]:
            problems.append(f"sublineages.datasets.{dataset}: the table is numbered against "
                            f"{entry['reference_accession']} but the dataset's reference is "
                            f"{cfg['genes'][dataset]['reference_accession']}; the positions would be shifted")
        if not os.path.exists(entry["mutations"]):
            problems.append(f"sublineages.datasets.{dataset}: mutation table not found: {entry['mutations']}")
    lineages = list(cfg["lineages"]["definitions"])
    stray = [l for l in sub["labels"] if not any(l.startswith(n) for n in lineages)]
    if stray:
        problems.append(f"sublineages.labels {stray} do not start with a lineage name ({', '.join(lineages)})")
    if problems:
        raise WorkflowError("Invalid configuration:\n  " + "\n  ".join(problems))


# Runs once, on the first include. Later includes of this file reuse the expanded config.
if not config.get("_expanded"):
    # Fail at start-up, with a clear message, on a mistyped or missing config key
    validate(config, os.path.join(workflow.basedir, "Configure/Input_Data", "config.schema.yaml"))
    _check_config(config)
    config["_base_genes"] = list(config["genes"])
    config["_lineage_datasets"] = _add_lineage_datasets(config) if config["lineages"]["enabled"] else []
    _check_sublineages(config)
    config["_expanded"] = True

# Single source of truth for the dataset list. GENES holds the genes of config.yml AND, when
# lineages.enabled, one dataset per gene and lineage (e.g. HMPV_G_A). Every rule is keyed by
# {gene}, so lineage datasets run through exactly the same rules as the genes.
GENES = list(config["genes"])
BASE_GENES = config["_base_genes"]
LINEAGE_DATASETS = config["_lineage_datasets"]
LINEAGES_ENABLED = config["lineages"]["enabled"]
LINEAGES = list(config["lineages"]["definitions"])


def _alternatives(names):
    """Regex matching exactly these names; '(?!)' (never matches) for an empty list."""
    return "|".join(names) if names else "(?!)"


BASE_GENE_REGEX = _alternatives(BASE_GENES)
LINEAGE_DATASET_REGEX = _alternatives(LINEAGE_DATASETS)

wildcard_constraints:
    gene = "|".join(GENES),


def gene_cfg(key):
    """Input-function factory: gene_cfg("orf_min_size") reads
    config["genes"][wildcards.gene]["orf_min_size"]."""
    return lambda wildcards: config["genes"][wildcards.gene][key]


def accession_of(strain_name):
    """'MZ221204_XXXX-XX-XX' -> 'MZ221204' (outgroups are configured as <accession>_<date>)."""
    return re.sub(r"_(\d{4}|XXXX)-.*$", "", strain_name)


def required_accessions(wildcards):
    """Reference + outgroup accessions that must survive extraction and translation."""
    gene = config["genes"][wildcards.gene]
    return " ".join(dict.fromkeys([gene["reference_accession"], accession_of(gene["outgroup"])]))


# Scripts live in <project>/Scripts. Passing a script as an `input:` makes Snakemake
# re-run a rule when its script changes.
SCRIPTS_DIR = os.path.join(workflow.basedir, "Scripts")


def script_path(name):
    return os.path.join(SCRIPTS_DIR, name)


def clock_rate_arg(wildcards):
    """`--clock-rate X` for augur refine when the gene's config sets a clock_rate, else nothing."""
    rate = config["genes"][wildcards.gene].get("clock_rate")
    return "" if rate is None else f"--clock-rate {rate}"


# ---- Label columns (lineage, sub_lineage) shown as Auspice colorings -------------------------------
# A dataset gets a copy of its metadata, a colors file and an Auspice config with the label columns that
# apply to it: the combined (base-gene) trees get `lineage` (when lineages.enabled) and `sub_lineage`
# (when sublineages.enabled); lineage datasets, which hold one lineage only, get `sub_lineage`.
# Datasets with no label columns keep using the plain files.
SUBLINEAGES_ENABLED = bool(config.get("sublineages", {}).get("enabled"))
SUBLINEAGE_LABELS = list(config.get("sublineages", {}).get("labels", []))
LABEL_TITLES = {"lineage": "Lineage", "sub_lineage": "Sub-lineage", "included_in_study": "Included in study"}
# Label columns that come from an assignment table (included_in_study comes from a list in config.yml)
LABEL_SOURCES = {"lineage": "Results/lineage_assignments.tsv", "sub_lineage": "Results/sublineage_assignments.tsv"}


def study_accessions(gene):
    """The dataset's included_in_study accessions, unversioned and without duplicates."""
    listed = config["genes"][gene].get("included_in_study") or []
    return list(dict.fromkeys(re.sub(r"\.\d+$", "", a.strip()) for a in listed))


STUDY_DATASETS = [g for g in GENES if study_accessions(g)]
STUDY_REGEX = _alternatives(STUDY_DATASETS)


def study_list_file(wildcards):
    return [f"Results/{wildcards.gene}/included_in_study.txt"] if study_accessions(wildcards.gene) else []


def label_columns(gene):
    columns = []
    if LINEAGES_ENABLED and gene in BASE_GENES:
        columns.append("lineage")
    if SUBLINEAGES_ENABLED:
        columns.append("sub_lineage")
    if study_accessions(gene):
        columns.append("included_in_study")
    return columns


LABELED_DATASETS = [g for g in GENES if label_columns(g)]
LABELED_REGEX = _alternatives(LABELED_DATASETS)


def label_assignment_files(wildcards):
    return [LABEL_SOURCES[c] for c in label_columns(wildcards.gene) if c in LABEL_SOURCES]


def label_add_args(wildcards):
    columns = label_columns(wildcards.gene)
    parts = [f"--add {c} {LABEL_SOURCES[c]} {c}" for c in columns if c in LABEL_SOURCES]
    if "sub_lineage" in columns:        # an accession no table classifies is reported as 'unclassified'
        parts.append("--unclassified-label sub_lineage=unclassified")
    if "included_in_study" in columns:
        parts.append(f"--flag included_in_study Results/{wildcards.gene}/included_in_study.txt")
    return " ".join(parts)


def label_color_args(wildcards):
    values = {"lineage": LINEAGES, "sub_lineage": SUBLINEAGE_LABELS, "included_in_study": ["Yes"]}
    columns = label_columns(wildcards.gene)
    parts = [f"--label {c} {' '.join(values[c])}" for c in columns]
    if "sub_lineage" in columns:
        parts.append("--grey sub_lineage unclassified")
    if "included_in_study" in columns:
        parts.append("--grey included_in_study No")
    return " ".join(parts)


def label_coloring_args(wildcards):
    return " ".join(f"--coloring {c} {shlex.quote(LABEL_TITLES[c])}" for c in label_columns(wildcards.gene))


def export_metadata(wildcards):
    """Metadata given to `augur export`: the copy with the label columns where there are any."""
    return (f"Results/{wildcards.gene}/metadata_labels.tsv" if label_columns(wildcards.gene)
            else f"Results/{wildcards.gene}/metadata.tsv")


def export_colors(wildcards):
    return (f"Results/{wildcards.gene}/Trees/colors_with_labels.tsv" if label_columns(wildcards.gene)
            else f"Results/{wildcards.gene}/Trees/colors.tsv")


def export_auspice_config(wildcards):
    return (f"Results/{wildcards.gene}/auspice_config_labels.json" if label_columns(wildcards.gene)
            else config["auspice"]["config"])
