rule filter_rna_seq:
    input:
        rna_seq="resources/rna_seq/rna_seq.xlsx",
    output:
        rna_seq_filtered="resources/rna_seq/rna_seq_filtered_computed.xlsx",
    log:
        "logs/filter_rna_seq.log",
    conda:
        "../envs/filter_rna.yaml"
    script:
        "../scripts/filter_rna_seq.py"


rule rna_seq:
    input:
        genes_transcripts="results/{platform}/{caller}/dmr_calls/{group2}/genes_transcripts/chipseeker_postprocessed.tsv",
        # rna_seq="resources/rna_seq/rna_seq_filtered.xlsx",
        rna_seq="resources/rna_seq/rna_seq_filtered_computed.xlsx",
    output:
        table="results/{platform}/{caller}/rna_seq/{group2}.tsv",
        scatter=report(
            "results/{platform}/{caller}/rna_seq/{group2}_scatter.html",
            caption="../report/annotations.rst",
            htmlindex="index.html",
            category="RNA Seq Comparison",
            subcategory=lambda wildcards: f"Scatter: {wildcards.platform} - {wildcards.caller}",
            labels=lambda wildcards: {
                "experiment 1": config["ref_sample"],
                "experiment 2": wildcards.group2,
            },
        ),
        barplot=report(
            "results/{platform}/{caller}/rna_seq/{group2}_barplot.html",
            caption="../report/annotations.rst",
            htmlindex="index.html",
            category="RNA Seq Comparison",
            subcategory=lambda wildcards: f"Barplot: {wildcards.platform} - {wildcards.caller}",
            labels=lambda wildcards: {
                "experiment 1": config["ref_sample"],
                "experiment 2": wildcards.group2,
            },
        ),
    log:
        "logs/rna_seq/{platform}_{caller}_{group2}.log",
    conda:
        "../envs/plot_rna.yaml"
    params:
        germ_layer=lambda wildcards: wildcards.group2,
    script:
        "../scripts/compare_rna_seq.py"


rule rna_seq_annotations:
    input:
        config=workflow.source_path("../resources/rna_annotated.yaml"),
        rna_annotations="results/{platform}/{caller}/rna_seq/{group2}.tsv",
    output:
        report(
            directory("results/{platform}/{caller}/rna_seq/datavzrd/{group2}"),
            caption="../report/annotations.rst",
            htmlindex="index.html",
            category="RNA Seq Comparison",
            subcategory=lambda wildcards: f"Tables: {wildcards.platform} - {wildcards.caller}",
            labels=lambda wildcards: {
                "experiment 1": config["ref_sample"],
                "experiment 2": wildcards.group2,
                "type": "table",
            },
        ),
    log:
        "logs/rna_seq_annotations/{platform}_{caller}_{group2}.log",
    params:
        base_experiment=lambda wildcards: config["ref_sample"],
    wrapper:
        "641c90c4da86d4acf2022f347f3c8017334c0f44/utils/datavzrd"


rule compare_diffexp_jochen_dmrs:
    input:
        rna_seq="resources/rna_seq/rna_seq_filtered.xlsx",
        genes_transcripts="results/{platform}/{caller}/dmr_calls/{group2}/genes_transcripts/chipseeker_postprocessed.tsv",
        diffexp="results/tables/diffexp/condition.genes-representative.diffexp_postprocessed.tsv",
    output:
        # report(
        comparison="results/{platform}/{caller}/rna_seq_comp/{group2}/jochen_diffexp_vs_dmrs.xlsx",
        top_genes="results/{platform}/{caller}/rna_seq_comp/{group2}/top_genes.csv",
        #     caption="../report/rna_seq.rst",
        #     category="DiffExp-Methylation Comparison",
        #     subcategory=lambda wildcards: f"{wildcards.platform} - {wildcards.caller} - {wildcards.group2}",
        # ),
    log:
        "logs/compare_diffexp_jochen_dmrs/{platform}_{caller}_{group2}.log",
    conda:
        "../envs/plot_rna.yaml"
    params:
        germ_layer=lambda wildcards: wildcards.group2,
        top_n_genes=10,
    script:
        "../scripts/compare_diffexp_jochen_dmrs.py"


rule top_genes:
    input:
        expand(
            "results/{{platform}}/{{caller}}/rna_seq_comp/{group2}/top_genes.csv",
            group2=["ectoderm", "mesoderm", "endoderm"],
        ),
    output:
        "results/{platform}/{caller}/rna_seq_comp/top_genes.tsv",
    shell:
        r"""
        # Alle CSVs zeilenweise zusammenführen, Header jeder Datei entfernen
        tail -n +2 {input} \
            | paste -sd "\t" \
                >{output}
        """
