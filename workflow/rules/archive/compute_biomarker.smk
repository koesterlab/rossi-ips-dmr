rule compute_own_biomarker:
    input:
        nanopore="results/nanopore/{caller}/meth_calling/calls_0.01.parquet",
        pacbio="results/pacbio/{caller}/meth_calling/calls_0.01.parquet",
    output:
        "results/platforms_combined/{caller}/plots_paper/own_biomarker.csv",
    log:
        "logs/compute_own_biomarker/{caller}.log",
    conda:
        "../envs/python.yaml"
    resources:
        mem_mb=16000,
    script:
        "../scripts/compute_own_biomarker.py"
