# Description:
# Helpers shared by all rule files. Every rule file starts with
#     include: "common.smk"
# so nothing depends on the order of the include: lines in the Snakefile.
# Including this file more than once is harmless.

import copy
import os
import re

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


# Runs once, on the first include. Later includes of this file reuse the expanded config.
if not config.get("_expanded"):
    # Fail at start-up, with a clear message, on a mistyped or missing config key
    validate(config, os.path.join(workflow.basedir, "Configure/Input_Data", "config.schema.yaml"))
    _check_config(config)
    config["_base_genes"] = list(config["genes"])
    config["_lineage_datasets"] = _add_lineage_datasets(config) if config["lineages"]["enabled"] else []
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


def ungapped_alignment(kind):
    """Path of the ungapped codon/protein alignment the tree is built from: the cd-hit
    reduced one when reduce_alignment.enabled is true, otherwise the full alignment."""
    suffix = "_reduced" if config["reduce_alignment"]["enabled"] else ""
    return f"Results/{{gene}}/Alignments/{kind}_ungapped{suffix}.fasta"      # {{gene}} stays a wildcard


def clock_rate_arg(wildcards):
    """`--clock-rate X` for augur refine when the gene's config sets a clock_rate, else nothing."""
    rate = config["genes"][wildcards.gene].get("clock_rate")
    return "" if rate is None else f"--clock-rate {rate}"


def _lineage_colored(wildcards):
    """The combined (base-gene) trees are coloured by lineage; lineage datasets are single-lineage."""
    return LINEAGES_ENABLED and wildcards.gene in BASE_GENES


def export_metadata(wildcards):
    """Metadata given to `augur export`: the copy with a lineage column for the combined trees."""
    return (f"Results/{wildcards.gene}/metadata_lineage.tsv" if _lineage_colored(wildcards)
            else f"Results/{wildcards.gene}/metadata.tsv")


def export_colors(wildcards):
    return (f"Results/{wildcards.gene}/Trees/colors_with_lineage.tsv" if _lineage_colored(wildcards)
            else f"Results/{wildcards.gene}/Trees/colors.tsv")


def export_auspice_config(wildcards):
    """Auspice config for `augur export`: for the combined trees, a copy with a lineage coloring added."""
    return ("Results/auspice_config_lineage.json" if _lineage_colored(wildcards)
            else config["auspice"]["config"])