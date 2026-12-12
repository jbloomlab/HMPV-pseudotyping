# Description:
# Processes sequences using Augur


rule validate_metadata:
    """
    This rule checks the trait columns (e.g. region) exist in the metadata and
    line up with the colour, lat/long and Auspice configuration BEFORE the tree
    is built. It fails on a missing or mostly-unknown trait column and only
    warns about values that lack a colour or coordinates.
    """
    input:
        metadata = "Results/{gene}/metadata.tsv",
        color_orderings = config["auspice"]["color_orderings"],
        lat_longs = config["auspice"]["lat_longs"],
        auspice_config = config["auspice"]["config"],
        script = script_path("validate_metadata.py"),
    output:
        report = "Results/{gene}/metadata_validation.txt",
    params:
        traits = " ".join(config["trait_columns"]),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/validate_metadata.txt",
    shell:
        "python {input.script} "
        "--metadata {input.metadata} "
        "--traits {params.traits} "
        "--color-orderings {input.color_orderings} "
        "--lat-longs {input.lat_longs} "
        "--auspice-config {input.auspice_config} "
        "--output {output.report} &> {log}"


rule tree_sequences:
    """
    This rule creates a tree from sequences
    """
    input:
        alignment = "Results/{gene}/Alignments/codon_ungapped.fasta",
        # Not used in the command; makes the tree wait for metadata validation
        validation = "Results/{gene}/metadata_validation.txt",
    output:
        tree = "Results/{gene}/Trees/tree_raw.nwk",
    params:
        outgroup = gene_cfg("outgroup"),
        seed = config["seed"],
    threads: 4
    resources:
        mem_mb = 4000,
        runtime = 240,
    benchmark:
        "Results/Benchmarks/{gene}/tree_sequences.tsv"
    conda:
        "../Conda_Envs/nextstrain.yml",
    log:
        "Results/Logs/{gene}/tree_sequences.txt",
    shell:
        # IQ-TREE: -o roots the output tree on the outgroup, -seed makes runs reproducible
        # (two unseeded runs on the same alignment give different trees).
        "augur tree "
        "--alignment {input.alignment} "
        "--nthreads {threads} "
        "--tree-builder-args=\"-o {params.outgroup} -seed {params.seed}\" "
        "--output {output.tree} &> {log}"


rule root_and_remove_outgroup:
    """
    This rule roots the tree and remove the outgroup
    """
    input:
        tree = "Results/{gene}/Trees/tree_raw.nwk",
        protein_alignment = "Results/{gene}/Alignments/protein_ungapped.fasta",
        codon_alignment = "Results/{gene}/Alignments/codon_ungapped.fasta",
        script = script_path("root_and_remove_outgroup.py"),
    output:
        tree = "Results/{gene}/Trees/tree_no_outgroup.nwk",
        protein_alignment = "Results/{gene}/Alignments/protein_ungapped_no_outgroup.fasta",
        codon_alignment = "Results/{gene}/Alignments/codon_ungapped_no_outgroup.fasta",
    params:
        outgroup = gene_cfg("outgroup"),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/root_and_remove_outgroup.txt",
    shell:
        "python {input.script} "
        "--tree {input.tree} "
        "--outgroup {params.outgroup} "
        "--protein-alignment {input.protein_alignment} "
        "--codon-alignment {input.codon_alignment} "
        "--out-tree {output.tree} "
        "--out-protein-alignment {output.protein_alignment} "
        "--out-codon-alignment {output.codon_alignment} &> {log}"


rule refine_tree_sequences:
    """
    This rule refines the tree. TreeTime occasionally fails with a numerical error
    on some inputs, so the job is retried; the seed is the configured seed on the
    first attempt (reproducible) and increases by one on each retry.
    """
    input:
        alignment = "Results/{gene}/Alignments/codon_ungapped_no_outgroup.fasta",
        tree = "Results/{gene}/Trees/tree_no_outgroup.nwk",
        metadata = "Results/{gene}/metadata.tsv",
    params:
        keep_ids = gene_cfg("keep_ids"),
        seed = config["seed"],
        clock_rate = clock_rate_arg,
    output:
        tree = "Results/{gene}/Trees/tree.nwk",
        tree_nodes = "Results/{gene}/Trees/tree_branch_lengths.json",
    retries: 2
    resources:
        # 0 on the first attempt, 1 on the second, ... (re-evaluated on every attempt)
        seed_offset = lambda wildcards, attempt: attempt - 1,
        mem_mb = 8000,
        runtime = 480,
    benchmark:
        "Results/Benchmarks/{gene}/refine_tree_sequences.tsv"
    conda:
        "../Conda_Envs/nextstrain.yml",
    log:
        "Results/Logs/{gene}/refine_tree_sequences.txt",
    shell:
        "augur refine "
        "--tree {input.tree} "
        "--alignment {input.alignment} "
        "--metadata {input.metadata} "
        "--output-tree {output.tree} "
        "--output-node-data {output.tree_nodes} "
        "--timetree "
        "--coalescent opt "
        "--date-confidence "
        "--use-fft "
        "--clock-filter-iqd 4 "
        "--keep-root "
        "--date-inference marginal "
        "--keep-ids {params.keep_ids} "
        "{params.clock_rate} "
        "--seed $(( {params.seed} + {resources.seed_offset} )) "
        "--verbosity 2 &> {log}"


rule traits_tree_sequences:
    """
    This rule gets traits from the tree
    """
    input:
        tree = "Results/{gene}/Trees/tree.nwk",
        metadata = "Results/{gene}/metadata.tsv",
        validation = "Results/{gene}/metadata_validation.txt",
    params:
        traits = " ".join(config["trait_columns"]),
    output:
        tree_traits = "Results/{gene}/Trees/tree_traits.json",
    resources:
        mem_mb = 2000,
        runtime = 30,
    benchmark:
        "Results/Benchmarks/{gene}/traits_tree_sequences.tsv"
    conda:
        "../Conda_Envs/nextstrain.yml",
    log:
        "Results/Logs/{gene}/traits_tree_sequences.txt",
    shell:
        "augur traits "
        "--tree {input.tree} "
        "--metadata {input.metadata} "
        "--output-node-data {output.tree_traits} "
        "--columns {params.traits} "
        "--confidence &> {log}"


rule ancestral_tree_sequences:
    """
    This rule gets ancestral sequences from the tree
    """
    input:
        tree = "Results/{gene}/Trees/tree.nwk",
        alignment = "Results/{gene}/Alignments/codon_ungapped_no_outgroup.fasta",
    output:
        tree_muts = "Results/{gene}/Trees/tree_muts.json",
    params:
        seed = config["seed"],
    resources:
        mem_mb = 4000,
        runtime = 60,
    benchmark:
        "Results/Benchmarks/{gene}/ancestral_tree_sequences.tsv"
    conda:
        "../Conda_Envs/nextstrain.yml",
    log:
        "Results/Logs/{gene}/ancestral_tree_sequences.txt",
    shell:
        "augur ancestral "
        "--tree {input.tree} "
        "--alignment {input.alignment} "
        "--output-node-data {output.tree_muts} "
        "--inference joint "
        "--seed {params.seed} &> {log}"


rule translate_tree_sequences:
    """
    This rule identifies amino-acid mutations from tree
    """
    input:
        tree = "Results/{gene}/Trees/tree.nwk",
        tree_muts = "Results/{gene}/Trees/tree_muts.json",
        reference = "Results/{gene}/{gene}_reference.gb",
    output:
        aa_muts = "Results/{gene}/Trees/tree_aa_muts.json",
        gene_alignments = "Results/{gene}/Augur_AA_Alignments/{gene}.fasta",
    resources:
        mem_mb = 2000,
        runtime = 30,
    benchmark:
        "Results/Benchmarks/{gene}/translate_tree_sequences.tsv"
    conda:
        "../Conda_Envs/nextstrain.yml",
    log:
        "Results/Logs/{gene}/translate_tree_sequences.txt",
    shell:
        # %GENE is replaced by augur with the gene name; the directory comes from the output
        "augur translate "
        "--tree {input.tree} "
        "--ancestral-sequences {input.tree_muts} "
        "--reference-sequence {input.reference} "
        "--output-node-data {output.aa_muts} "
        "--genes {wildcards.gene} "
        "--alignment-output \"$(dirname {output.gene_alignments})/%GENE.fasta\" &> {log}"


rule colors:
    """This rule assigns colors to traits"""
    input:
        color_schemes = config["auspice"]["color_schemes"],
        color_orderings = config["auspice"]["color_orderings"],
        metadata = "Results/{gene}/metadata.tsv",
        validation = "Results/{gene}/metadata_validation.txt",
        script = script_path("assign_colors.py"),
    output:
        colors = "Results/{gene}/Trees/colors.tsv",
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/colors.txt",
    shell:
        "python {input.script} "
        "--color-schemes {input.color_schemes} "
        "--ordering {input.color_orderings} "
        "--metadata {input.metadata} "
        "--output {output.colors} &> {log}"


rule export_tree:
    """
    This rule exports the tree
    """
    input:
        tree = "Results/{gene}/Trees/tree.nwk",
        metadata = export_metadata,
        tree_nodes = "Results/{gene}/Trees/tree_branch_lengths.json",
        tree_traits = "Results/{gene}/Trees/tree_traits.json",
        tree_muts = "Results/{gene}/Trees/tree_muts.json",
        aa_muts = "Results/{gene}/Trees/tree_aa_muts.json",
        auspice_config = export_auspice_config,
        colors = export_colors,
        lat_longs = config["auspice"]["lat_longs"],
        description = gene_cfg("auspice_description"),
    params:
        title = gene_cfg("auspice_title"),
    output:
        auspice_tree = "auspice/{gene}.json",
    resources:
        mem_mb = 2000,
        runtime = 15,
    conda:
        "../Conda_Envs/nextstrain.yml",
    log:
        "Results/Logs/{gene}/export_tree.txt",
    shell:
        "augur export v2 "
        "--tree {input.tree} "
        "--title {params.title:q} "
        "--description {input.description} "
        "--metadata {input.metadata} "
        "--node-data {input.tree_nodes} {input.tree_traits} {input.tree_muts} {input.aa_muts} "
        "--include-root-sequence-inline "
        "--colors {input.colors} "
        "--lat-longs {input.lat_longs} "
        "--auspice-config {input.auspice_config} "
        "--output {output.auspice_tree} &> {log}"
