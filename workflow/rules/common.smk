chromosome_conf = config["resources"]["ref"]

ALL_GERM_LAYERS = ["psc", "endoderm", "mesoderm", "ectoderm"]
ACTIVE_BASE_COMP = ["psc"]
ANNOTATION_TYPES = [
    "distal_intergenic",
    "promoter",
    "intron",
    "exon",
    "3_utr",
    "5_utr",
    "unfiltered",
]

# Constraining wildcards keeps the DAG construction fast: without them, generic
# patterns (e.g. "{bcf}.bcf.csi") match nearly every path and Snakemake has to
# try many candidate rules per file. Only names that are not used by the
# kallisto-sleuth module are constrained globally.
# wildcard_constraints:
#     platform="pacbio|nanopore|platforms_combined",
#     caller="|".join({c for callers in config["meth_caller"].values() for c in callers}),
#     base="|".join(ALL_GERM_LAYERS),
#     group2="|".join(ALL_GERM_LAYERS),
#     germ_layer="|".join(ALL_GERM_LAYERS),
#     fdr=r"\d+(?:\.\d+)?",
#     scatteritem=r"\d+-of-\d+",
#     rna_data="rna_old|rna_new",
#     annotation_type="|".join(ANNOTATION_TYPES),
#     plot_type="pdf|png|svg|html",


def get_non_base_layers(base):
    """Return the 3 germ layers that are NOT the base experiment."""
    return [layer for layer in ALL_GERM_LAYERS if layer != base]


def platform_callers():
    """Yield all configured (platform, methylation caller) combinations."""
    for platform, callers in config["meth_caller"].items():
        for caller in callers:
            yield platform, caller


def chipseeker_tables(wildcards, fdr="0.05"):
    """Postprocessed ChIPseeker DMR annotations of all non-base layers."""
    return expand(
        "results/{platform}/{caller}/base_{base}/dmr_calls/{group2}/genes_transcripts/{fdr}/chipseeker_postprocessed.tsv",
        platform=wildcards.platform,
        caller=wildcards.caller,
        base=wildcards.base,
        group2=get_non_base_layers(wildcards.base),
        fdr=fdr,
    )


def all_input(wildcards):
    wanted_input = []

    for platform, caller in platform_callers():
        prefix = f"results/{platform}/{caller}"

        for base in ACTIVE_BASE_COMP:
            wanted_input += [
                f"{prefix}/base_{base}/rna_new/diffexp_vs_dmrs_{annotation_type}.pdf"
                for annotation_type in ANNOTATION_TYPES
            ]
            for group2 in get_non_base_layers(base):
                wanted_input += [
                    f"{prefix}/base_{base}/dmr_calls/datavzrd-report/{group2}",
                ]

        wanted_input += [
            f"{prefix}/plots_paper/pluripotency_score_all.pdf",
        ]

    wanted_input += [
        f"results/wsabi/{platform}_{layer}.tsv.gz"
        for platform in config["meth_caller"]
        for layer in ALL_GERM_LAYERS
    ]

    wanted_input += [
        "results/platforms_combined/varlo/plots_paper/scatter_comparison.pdf"
    ]

    for annotation_type in ANNOTATION_TYPES:
        wanted_input += [
            f"{prefix}/plots_paper/expression_to_meth_{annotation_type}_0.05.pdf"
        ]

    # Remove duplicate targets, they only slow down the DAG construction
    return list(dict.fromkeys(wanted_input))


def short_layer(layer):
    """Germ layer name as used in the diffexp model names, e.g. "ectoderm" -> "ecto"."""
    return layer.removesuffix("derm")


def diffexp_models(wildcards):
    """
    For each non-base layer, return the configured sleuth model comparing it to
    the base, together with the sign needed to orient its effect sizes as
    "layer vs. base". Only one direction of each contrast is defined in the
    config; if it is "base vs. layer", the effect sizes have to be flipped.
    """
    models = config["kallisto_sleuth"]["diffexp"]["models"]
    dataset = wildcards.rna_data.removeprefix("rna_")
    base = short_layer(wildcards.base)
    result = []
    for layer in map(short_layer, get_non_base_layers(wildcards.base)):
        model = f"{layer}_vs_{base}_{dataset}"
        if model in models:
            result.append((model, 1))
        else:
            result.append((f"{base}_vs_{layer}_{dataset}", -1))
    return result


def diffexp_tables(wildcards):
    return [
        f"results/tables/diffexp/{model}.genes-representative.diffexp_postprocessed.tsv"
        for model, _ in diffexp_models(wildcards)
    ]


def diffexp_signs(wildcards):
    return [sign for _, sign in diffexp_models(wildcards)]
