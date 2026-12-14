rule unzip_rna_new:
    input:
        "resources/rna_seq_new/KOLF_Trilineage_RNAseq.zip",
    output:
        expand(
            "resources/rna_seq_new/bams/{barcode}.bam",
            barcode=config["rna_accessions_new"],
        ),
    log:
        "logs/unzip_rna_new.log",
    threads: 4
    params:
        outdir=lambda wildcards, output: os.path.dirname(output[0]),
    shell:
        """
        mkdir -p {params.outdir}
        UNZIP_DISABLE_ZIPBOMB_DETECTION=TRUE unzip -o {input} -d {params.outdir} > {log} 2>&1
        """


rule rna_bam_to_fastq_rna_new:
    input:
        bam="resources/rna_seq_new/bams/{barcode}.bam",
    output:
        fq="resources/rna_seq_new/fastqs/{barcode}.fastq.gz",
    log:
        "logs/bam_to_fastq/{barcode}.log",
    conda:
        "../envs/samtools.yaml"
    shell:
        "samtools fastq {input.bam} 2> {log} | gzip > {output.fq}"


rule prepare_kallisto_sleuth:
    input:
        new_fastqs=expand(
            "resources/rna_seq_new/fastqs/{accession}.fastq.gz",
            accession=config["rna_accessions_new"],
        ),
    output:
        # Local, because the kallisto-sleuth module reads them at parse time
        samples=local("config/samples.tsv"),
        units=local("config/units.tsv"),
    log:
        "logs/prepare_kallisto_sleuth.log",
    conda:
        "../envs/python.yaml"
    params:
        labels_new=config["rna_accessions_new"],
    script:
        "../scripts/prepare_kallisto_sleuth.py"


# ---------------------------------------------------------------------------
# Compare differential methylation (DMRs) to differential expression
# ---------------------------------------------------------------------------


rule compare_dmr_to_diffexp_no_tfs:
    input:
        # Both lists are ordered like get_non_base_layers(base)
        diffexp=diffexp_tables,
        dmrs=chipseeker_tables,
        val_genes="resources/rna_seq/val_genes.tsv",
    output:
        tsv="results/{platform}/{caller}/base_{base}/{rna_data}/diffexp_vs_dmrs_{annotation_type}.tsv",
        dmr_diffexp=report(
            "results/{platform}/{caller}/base_{base}/{rna_data}/diffexp_vs_dmrs_{annotation_type}.pdf",
            caption="../report/diffexp_vs_dmrs.rst",
            htmlindex="index.html",
            category=lambda wildcards: f"DiffExp vs. DMRs",
            subcategory=lambda wildcards: f"{wildcards.platform}",
            labels=lambda wildcards: {
                "base": wildcards.base,
                "region": wildcards.annotation_type,
            },
        ),
        val_genes="results/{platform}/{caller}/base_{base}/{rna_data}/val_genes_{annotation_type}.tsv",
    log:
        "logs/compare_dmr_to_diffexp_no_tfs/{platform}_{caller}_{base}_{rna_data}_{annotation_type}.log",
    conda:
        "../envs/python.yaml"
    params:
        diffexp_signs=diffexp_signs,
        non_base_layers=lambda wildcards: get_non_base_layers(wildcards.base),
    script:
        "../scripts/compare_dmr_to_diffexp_no_tfs.py"


rule datavzrd_dmr_vs_diffexp_no_tfs:
    input:
        config=workflow.source_path("../resources/dmr_vs_diffexp_no_tfs.yaml"),
        table="results/{platform}/{caller}/base_{base}/{rna_data}/diffexp_vs_dmrs_{annotation_type}.tsv",
        val_genes="results/{platform}/{caller}/base_{base}/{rna_data}/val_genes_{annotation_type}.tsv",
    output:
        directory(
            "results/{platform}/{caller}/base_{base}/{rna_data}/diffexp_vs_dmrs_no_tfs_{annotation_type}"
        ),
    log:
        "logs/diffexp_dmvzrd/diffexp_dmr_datavzrd/{platform}_{caller}_{base}_{rna_data}_{annotation_type}.log",
    wrapper:
        "v9.2.0/utils/datavzrd"


rule view_val_genes:
    input:
        config=workflow.source_path("../resources/val_genes.rds"),
    output:
        tsv="resources/rna_seq/val_genes.tsv",
    log:
        "logs/val_genes/val_genes.log",
    conda:
        "../envs/human_annotation.yaml"
    script:
        "../scripts/view_val_genes.R"
