# Description:
# Translates the extracted CDS sequences and validates them (replaces the
# getorf / header-editing / ORF-verification rules).

# Author:
# Caleb Carr

import os

TRANSLATE_CDS = os.path.join(workflow.basedir, "Scripts", "translate_cds.py")


rule translate_cds:
    """
    Translates each extracted CDS and checks it is a clean ORF: length divisible
    by 3, ATG start, terminal stop codon, no internal stops and at least
    orf_min_size nucleotides. Writes the protein sequences and the codon
    sequences (without the stop codon) plus a per-sequence report. Sequences
    that fail are dropped and listed in the report; the rule fails if the
    reference or outgroup is dropped.
    """
    input:
        sequences = "Results/{gene}/nucleotide.fasta",
        script = TRANSLATE_CDS,
    output:
        protein = "Results/{gene}/ORF_sequences/protein.fasta",
        codon = "Results/{gene}/ORF_sequences/codon.fasta",
        report = "Results/{gene}/ORF_sequences/translation_report.tsv",
    params:
        min_orf_size = gene_cfg("orf_min_size"),
        required = required_accessions,
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/translate_cds.txt",
    shell:
        "python {input.script} "
        "--input {input.sequences} "
        "--out-protein {output.protein} "
        "--out-codon {output.codon} "
        "--out-report {output.report} "
        "--min-orf-size {params.min_orf_size} "
        "--require-start "
        "--allow-missing-stop "
        "--required {params.required} &> {log}"
