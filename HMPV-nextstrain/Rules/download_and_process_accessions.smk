# Description:
# Downloads every accession ONCE into a single GenBank file, then extracts the
# CDS and metadata for each gene from that file.

# Author:
# Caleb Carr

import os
import re
import shlex

FETCH_GENBANK = os.path.join(workflow.basedir, "Scripts", "fetch_genbank.py")
GENBANK_RECORDS = "Results/Downloads/genbank_records.gb.gz"


def required_accessions(wildcards):
    """Reference + outgroup accessions that must be extracted for this gene."""
    gene = config["genes"][wildcards.gene]
    outgroup_accession = re.sub(r"_(\d{4}|XXXX)-.*$", "", gene["outgroup"])
    return " ".join(dict.fromkeys([gene["reference_accession"], outgroup_accession]))


rule download_genbank:
    """
    Downloads all accessions once into one gzipped multi-record GenBank file.
    Retries failed requests, resumes after interruption, and fails if any
    accession cannot be downloaded. Set NCBI_API_KEY (and NCBI_EMAIL) in the
    environment before running.
    """
    input:
        accession_list = config["accession_list"],
        script = FETCH_GENBANK,
    output:
        genbank = GENBANK_RECORDS,
    params:
        email = f"--email {shlex.quote(config['ncbi']['email'])}" if config["ncbi"].get("email") else "",
    resources:
        ncbi_api = 1,
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/download_genbank.txt",
    shell:
        "python {input.script} download "
        "--input {input.accession_list} "
        "--out-genbank {output.genbank} "
        "{params.email} &> {log}"


rule extract_gene:
    """
    Extracts the CDS of one gene from the downloaded GenBank records, applies
    the filters, and writes the FASTA, the metadata of passing records, and a
    table of rejected records with reasons.
    """
    input:
        genbank = GENBANK_RECORDS,
        country_regions = config["country_regions"],
        script = FETCH_GENBANK,
    output:
        fasta_sequences = "Results/{gene}/nucleotide.fasta",
        metadata = "Results/{gene}/metadata.tsv",
        rejected = "Results/{gene}/rejected_records.tsv",
    wildcard_constraints:
        gene = BASE_GENE_REGEX,
    params:
        keywords = lambda wc: " ".join(shlex.quote(k) for k in config["genes"][wc.gene]["gene_names"]),
        include = required_accessions,
        exclude = lambda wc: " ".join(shlex.quote(a) for a in config["genes"][wc.gene]["exclude_accessions"]),
        max_frac_N = gene_cfg("max_frac_N"),
        min_len = gene_cfg("min_seq_length"),
        max_len = gene_cfg("max_seq_length"),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/extract_gene.txt",
    shell:
        "python {input.script} extract "
        "--genbank {input.genbank} "
        "--out-fasta {output.fasta_sequences} "
        "--out-tsv {output.metadata} "
        "--out-rejected {output.rejected} "
        "--keywords {params.keywords} "
        "--country-regions {input.country_regions} "
        "--include-accessions {params.include} "
        "--exclude-accessions {params.exclude} "
        "--max-ambig {params.max_frac_N} "
        "--min-len {params.min_len} "
        "--max-len {params.max_len} &> {log}"


rule create_new_references:
    """
    Creates a gene-specific reference GenBank file from the reference genome.
    """
    input:
        reference = gene_cfg("reference_genbank"),
        script = os.path.join(workflow.basedir, "Scripts", "newreference.py"),
    params:
        gene_label = gene_cfg("reference_gene_label"),
    output:
        new_reference = "Results/{gene}/{gene}_reference.gb",
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/create_new_references.txt",
    shell:
        "python {input.script} "
        "--reference {input.reference} "
        "--output-genbank {output.new_reference} "
        "--new-name {wildcards.gene} "
        "--gene {params.gene_label} &> {log}"
