# Description:
# Assigns every sequence to a sub-lineage (A1, A2.1, A2.2.1, A2.2.2, B1, B2) from the clade
# mutations in the tables listed under sublineages.datasets in config.yml.

SUBLINEAGE_CFG = config.get("sublineages", {})
SUBLINEAGE_DATASETS = list(SUBLINEAGE_CFG.get("datasets", {}))


rule assign_sublineages:
    """
    This rule labels every sequence with the clade whose mutations it carries best, and
    'unclassified' when none fits well enough. Each dataset's ungapped codon alignment is numbered
    against its reference, which is the numbering of its mutation table. A sequence can only get
    labels of its own lineage. Genes are combined per accession in the order of
    sublineages.gene_priority, so G can label the F sequence of the same genome, while sequences
    that exist only as F use F's table.
    """
    input:
        alignments = expand("Results/{gene}/Alignments/codon_ungapped.fasta", gene=SUBLINEAGE_DATASETS),
        tables = [d["mutations"] for d in SUBLINEAGE_CFG.get("datasets", {}).values()],
        lineages = "Results/lineage_assignments.tsv",
        script = script_path("assign_sublineages.py"),
        library = script_path("sublineage_lib.py"),
    output:
        assignments = "Results/sublineage_assignments.tsv",
        report = "Results/sublineage_report.txt",
    params:
        datasets = " ".join(
            f"--dataset {name} Results/{name}/Alignments/codon_ungapped.fasta {entry['mutations']} {entry['reference_accession']}"
            for name, entry in SUBLINEAGE_CFG.get("datasets", {}).items()),
        labels = " ".join(SUBLINEAGE_CFG.get("labels", [])),
        parents = " ".join(f"{child}={parent}" for child, parent in SUBLINEAGE_CFG.get("parents", {}).items()),
        lineage_names = " ".join(LINEAGES),
        exclude = " ".join(f"{d}={accession_of(config['genes'][d]['outgroup'])}" for d in SUBLINEAGE_DATASETS),
        gene_priority = " ".join(SUBLINEAGE_CFG.get("gene_priority", [])),
        min_score = SUBLINEAGE_CFG.get("min_score", 0.6),
        min_margin = SUBLINEAGE_CFG.get("min_margin", 0.1),
        min_coverage = SUBLINEAGE_CFG.get("min_coverage", 0.5),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/assign_sublineages.txt",
    shell:
        "python {input.script} "
        "{params.datasets} "
        "--labels {params.labels} "
        "--parents {params.parents} "
        "--lineages {input.lineages} "
        "--lineage-names {params.lineage_names} "
        "--exclude {params.exclude} "
        "--gene-priority {params.gene_priority} "
        "--min-score {params.min_score} "
        "--min-margin {params.min_margin} "
        "--min-coverage {params.min_coverage} "
        "--output {output.assignments} "
        "--report {output.report} &> {log}"
