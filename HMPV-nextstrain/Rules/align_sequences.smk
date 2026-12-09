# Description:
# Aligns fasta sequences

# Author:
# Caleb Carr

rule align_protein_sequences:
    """
    This rule aligns all protein sequences using MAFFT
    """
    input:
        fasta_sequences = "Results/{gene}/ORF_sequences/protein.fasta",
    output:
        alignment = "Results/{gene}/Alignments/protein.fasta",
    # Default 1 thread: multi-threaded MAFFT is not reproducible (see mafft_threads in config.yml)
    threads: config["mafft_threads"]
    resources:
        mem_mb = 4000,
        runtime = 240,
    benchmark:
        "Results/Benchmarks/{gene}/align_protein_sequences.tsv"
    conda:
        "../Conda_Envs/seqtools.yml",
    log:
        "Results/Logs/{gene}/align_protein_sequences.txt",
    shell:
        # --auto        Automatically selects an appropriate strategy from L-INS-i,
        #               FFT-NS-i and FFT-NS-2, according to data size. Default: off (always FFT-NS-2)
        # --thread      Number of threads (Snakemake's {threads})
        "mafft --auto --thread {threads} {input.fasta_sequences} > {output.alignment} 2> {log}"


rule create_codon_alignment:
    """
    This rule creates a codon alignment from the codon sequences and protein
    alignment, and checks every codon translates to its aligned amino acid.
    """
    input:
        protein_alignment = "Results/{gene}/Alignments/protein.fasta",
        codon_sequences = "Results/{gene}/ORF_sequences/codon.fasta",
        script = script_path("create_codon_alignment.py"),
    output:
        alignment = "Results/{gene}/Alignments/codon.fasta",
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/create_codon_alignment.txt",
    shell:
        "python {input.script} "
        "--protein-alignment {input.protein_alignment} "
        "--codon-fasta {input.codon_sequences} "
        "--output {output.alignment} &> {log}"


rule strip_protein_alignment_gaps:
    """
    This rule removes all gaps relative
    to the reference sequence.
    """
    input:
        alignment = "Results/{gene}/Alignments/protein.fasta",
        script = script_path("remove_gaps_from_alignment.py"),
    output:
        alignment = "Results/{gene}/Alignments/protein_ungapped.fasta",
    params:
        reference = gene_cfg("reference_accession"),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/strip_protein_alignment_gaps.txt",
    shell:
        "python {input.script} "
        "--alignment {input.alignment} "
        "--reference {params.reference} "
        "--output {output.alignment} &> {log}"


rule strip_codon_alignment_gaps:
    """
    This rule removes all gaps relative
    to the reference sequence.
    """
    input:
        alignment = "Results/{gene}/Alignments/codon.fasta",
        script = script_path("remove_gaps_from_alignment.py"),
    output:
        alignment = "Results/{gene}/Alignments/codon_ungapped.fasta",
    params:
        reference = gene_cfg("reference_accession"),
    conda:
        "../Conda_Envs/python_scripts.yml",
    log:
        "Results/Logs/{gene}/strip_codon_alignment_gaps.txt",
    shell:
        "python {input.script} "
        "--alignment {input.alignment} "
        "--reference {params.reference} "
        "--output {output.alignment} &> {log}"
