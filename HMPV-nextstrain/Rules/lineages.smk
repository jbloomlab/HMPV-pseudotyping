# Description:
# Assigns every sequence to a lineage (HMPV A or B) and builds the lineage-specific datasets.
# Lineage datasets (HMPV_F_A, HMPV_G_B, ...) are generated in common.smk and run through the
# SAME rules as the genes. The only new rules are the ones below, which produce their inputs.

# Author:
# Caleb Carr

include: "common.smk"

GENBANK_RECORDS_FILE = "Results/Downloads/genbank_records.gb.gz"


rule assign_lineages:
    """
    This rule assigns every accession to a lineage by its identity to the anchor sequences
    (lineages.definitions in config.yml), using all genes together: the gene whose call has
    the largest margin decides. The outgroups are not classified.
    """
    input:
        alignments = expand("Results/{gene}/Alignments/codon.fasta", gene=BASE_GENES),
        script = script_path("assign_lineages.py"),
    output:
        assignments = "Results/lineage_assignments.tsv",
        report = "Results/lineage_assignments_report.txt",
    params:
        alignments = " ".join(f"{g}=Results/{g}/Alignments/codon.fasta" for g in BASE_GENES),
        anchors = " ".join(f"--anchor {name} {' '.join(d['anchors'])}"
                           for name, d in config["lineages"]["definitions"].items()),
        exclude = " ".join(dict.fromkeys(accession_of(config["genes"][g]["outgroup"]) for g in BASE_GENES)),
        min_margin = config["lineages"]["min_margin"],
        min_overlap = config["lineages"]["min_overlap"],
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/assign_lineages.txt",
    shell:
        "python {input.script} "
        "--alignments {params.alignments} "
        "{params.anchors} "
        "--exclude {params.exclude} "
        "--min-margin {params.min_margin} "
        "--min-overlap {params.min_overlap} "
        "--output {output.assignments} "
        "--report {output.report} &> {log}"


rule subset_lineage:
    """
    This rule makes the sequences and metadata of a lineage dataset (e.g. HMPV_G_A) from its
    gene's extracted sequences: the sequences assigned to the lineage, its reference, and the
    outgroup (another lineage's reference, renamed <accession>_XXXX-XX-XX).
    """
    input:
        fasta = lambda wildcards: f"Results/{config['genes'][wildcards.gene]['parent']}/nucleotide.fasta",
        metadata = lambda wildcards: f"Results/{config['genes'][wildcards.gene]['parent']}/metadata.tsv",
        assignments = "Results/lineage_assignments.tsv",
        script = script_path("subset_lineage.py"),
    output:
        fasta = "Results/{gene}/nucleotide.fasta",
        metadata = "Results/{gene}/metadata.tsv",
        report = "Results/{gene}/lineage_subset_report.txt",
    wildcard_constraints:
        gene = LINEAGE_DATASET_REGEX,
    params:
        lineage = gene_cfg("lineage"),
        reference = gene_cfg("reference_accession"),
        outgroup = lambda wildcards: accession_of(config["genes"][wildcards.gene]["outgroup"]),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/subset_lineage.txt",
    shell:
        "python {input.script} "
        "--fasta {input.fasta} "
        "--metadata {input.metadata} "
        "--assignments {input.assignments} "
        "--lineage {params.lineage} "
        "--reference {params.reference} "
        "--outgroup {params.outgroup} "
        "--out-fasta {output.fasta} "
        "--out-metadata {output.metadata} "
        "--report {output.report} &> {log}"


rule extract_reference_record:
    """
    This rule copies a lineage dataset's reference record out of the GenBank file that was
    already downloaded, so no reference file has to be prepared by hand.
    """
    input:
        genbank = GENBANK_RECORDS_FILE,
        script = script_path("extract_genbank_record.py"),
    output:
        record = "Results/{gene}/reference_record.gb",
    wildcard_constraints:
        gene = LINEAGE_DATASET_REGEX,
    params:
        accession = gene_cfg("reference_accession"),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/extract_reference_record.txt",
    shell:
        "python {input.script} "
        "--genbank {input.genbank} "
        "--accession {params.accession} "
        "--output {output.record} &> {log}"


rule add_lineage_column:
    """
    This rule writes a copy of a gene's metadata with a `lineage` column. The original
    metadata file is left untouched, so tree building and dating are unaffected; only the
    Auspice export reads the copy, to colour the combined tree by lineage.
    """
    input:
        metadata = "Results/{gene}/metadata.tsv",
        assignments = "Results/lineage_assignments.tsv",
        script = script_path("add_lineage_column.py"),
    output:
        metadata = "Results/{gene}/metadata_lineage.tsv",
    wildcard_constraints:
        gene = BASE_GENE_REGEX,
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/add_lineage_column.txt",
    shell:
        "python {input.script} "
        "--metadata {input.metadata} "
        "--assignments {input.assignments} "
        "--output {output.metadata} &> {log}"


rule lineage_colors:
    """
    This rule appends colours for the lineage trait to the gene's colors file, taking the
    colours from the same colour schemes file used for the other traits.
    """
    input:
        colors = "Results/{gene}/Trees/colors.tsv",
        color_schemes = config["auspice"]["color_schemes"],
        metadata = "Results/{gene}/metadata_lineage.tsv",
        script = script_path("assign_colors.py"),
    output:
        ordering = "Results/{gene}/Trees/lineage_color_ordering.tsv",
        lineage_colors = "Results/{gene}/Trees/colors_lineage_only.tsv",
        colors = "Results/{gene}/Trees/colors_with_lineage.tsv",
    wildcard_constraints:
        gene = BASE_GENE_REGEX,
    params:
        lineages = " ".join(LINEAGES),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/lineage_colors.txt",
    shell:
        "printf 'lineage\\t%s\\n' {params.lineages} > {output.ordering} && "
        "python {input.script} "
        "--ordering {output.ordering} "
        "--color-schemes {input.color_schemes} "
        "--metadata {input.metadata} "
        "--output {output.lineage_colors} &> {log} && "
        "cat {input.colors} {output.lineage_colors} > {output.colors}"


rule auspice_config_lineage:
    """
    This rule adds a `lineage` coloring to a copy of the Auspice configuration, for the combined
    trees. A copy is used because `augur export --color-by-metadata` would make Augur ignore the
    colorings of the original configuration.
    """
    input:
        auspice_config = config["auspice"]["config"],
        script = script_path("add_lineage_coloring.py"),
    output:
        auspice_config = "Results/auspice_config_lineage.json",
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/auspice_config_lineage.txt",
    shell:
        "python {input.script} "
        "--config {input.auspice_config} "
        "--output {output.auspice_config} &> {log}"
