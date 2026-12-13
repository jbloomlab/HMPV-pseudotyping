# Description:
# Adds label columns (lineage, sub_lineage, included_in_study) to the Auspice export, so trees can be coloured by them.
# Which columns a dataset gets is decided in common.smk (label_columns). The metadata, colors and
# Auspice config used for the tree itself are not touched, so trees and dating are not affected.


rule write_included_in_study:
    """
    This rule writes the dataset's included_in_study accessions from config.yml (unversioned, one
    per line), so that editing the list re-runs the label columns and the Auspice export.
    """
    output:
        accessions = "Results/{gene}/included_in_study.txt",
    wildcard_constraints:
        gene = STUDY_REGEX,
    params:
        accessions = lambda wildcards: study_accessions(wildcards.gene),
    run:
        with open(output.accessions, "w") as fh:
            fh.write("\n".join(params.accessions) + "\n")


rule add_label_columns:
    """
    This rule writes a copy of a dataset's metadata with its label columns (lineage, sub_lineage
    and/or included_in_study). The original metadata file is left untouched, so tree building and dating are
    unaffected; only the Auspice export reads the copy.
    """
    input:
        metadata = "Results/{gene}/metadata.tsv",
        assignments = label_assignment_files,
        study_list = study_list_file,
        script = script_path("add_label_columns.py"),
    output:
        metadata = "Results/{gene}/metadata_labels.tsv",
    wildcard_constraints:
        gene = LABELED_REGEX,
    params:
        add = label_add_args,
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/add_label_columns.txt",
    shell:
        "python {input.script} "
        "--metadata {input.metadata} "
        "{params.add} "
        "--output {output.metadata} &> {log}"


rule label_colors:
    """
    This rule appends colours for the label traits to the dataset's colors file, from the same
    colour schemes file as the other traits. Colours are assigned from the full list of labels, so a
    label has the same colour in every tree.
    """
    input:
        colors = "Results/{gene}/Trees/colors.tsv",
        color_schemes = config["auspice"]["color_schemes"],
        script = script_path("make_label_colors.py"),
    output:
        colors = "Results/{gene}/Trees/colors_with_labels.tsv",
    wildcard_constraints:
        gene = LABELED_REGEX,
    params:
        labels = label_color_args,
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/label_colors.txt",
    shell:
        "python {input.script} "
        "--colors {input.colors} "
        "--color-schemes {input.color_schemes} "
        "{params.labels} "
        "--output {output.colors} &> {log}"


rule auspice_config_labels:
    """
    This rule adds the label colorings to a copy of the Auspice configuration. A copy is used because
    `augur export --color-by-metadata` would make Augur ignore the colorings of the original.
    """
    input:
        auspice_config = config["auspice"]["config"],
        script = script_path("add_colorings.py"),
    output:
        auspice_config = "Results/{gene}/auspice_config_labels.json",
    wildcard_constraints:
        gene = LABELED_REGEX,
    params:
        colorings = label_coloring_args,
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/auspice_config_labels.txt",
    shell:
        "python {input.script} "
        "--config {input.auspice_config} "
        "{params.colorings} "
        "--output {output.auspice_config} &> {log}"
