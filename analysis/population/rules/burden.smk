# Burden track (Part A): per-genome CxSV burden, technical-confounder models,
# background rate of rare gene-disrupting CxSVs. Included from the module
# Snakefile, which defines OUT (config['paths']['out_dir']) and CONFIG.
# Run from analysis/population/. Methods and results: docs/population/BURDEN.md.

BURDEN_CONFIG = "config/burden.yaml"
BURDEN = f"{OUT}/burden"


rule burden_all:
    input:
        f"{BURDEN}/model_deviance.tsv",
        f"{BURDEN}/background_carrier_fraction.tsv",
        f"{BURDEN}/figures/burden_irr_forest.png",


rule burden_read_stats:
    """Regional read N50 per selected library (primary reads starting in 8 Mb of unique sequence)."""
    input:
        libraries=f"{OUT}/inventory/libraries.tsv",
    output:
        stats=f"{BURDEN}/read_stats/read_stats.tsv",
        check=f"{BURDEN}/read_stats/read_stats_check.tsv",
    threads: 16
    log:
        f"{OUT}/logs/burden_read_stats.log",
    shell:
        "python scripts/burden_read_stats.py --config {CONFIG} --burden-config {BURDEN_CONFIG} "
        "--libraries {input.libraries} --out {BURDEN}/read_stats --workers {threads} > {log} 2>&1"


rule burden_counts:
    """Per-genome HC counts, rarity proxy (panel junction carriers) and exonic / ClinGen gene hits."""
    input:
        hc=f"{OUT}/hc/hc_calls.parquet",
        hcj=f"{OUT}/hc/hc_core_junctions.parquet",
        libraries=f"{OUT}/inventory/libraries.tsv",
        individuals=f"{OUT}/inventory/individuals.tsv",
    output:
        counts=f"{BURDEN}/per_genome_counts.tsv",
        calls=f"{BURDEN}/calls_annotated.parquet",
        match=f"{BURDEN}/rarity_match_summary.tsv",
    log:
        f"{OUT}/logs/burden_counts.log",
    shell:
        "python scripts/burden_counts.py --config {CONFIG} --burden-config {BURDEN_CONFIG} --out {BURDEN} > {log} 2>&1"


rule burden_model:
    """Negative-binomial confounder models, coverage response, adjusted burden."""
    input:
        counts=f"{BURDEN}/per_genome_counts.tsv",
        stats=f"{BURDEN}/read_stats/read_stats.tsv",
    output:
        deviance=f"{BURDEN}/model_deviance.tsv",
        irr=f"{BURDEN}/model_irr.tsv",
        adjusted=f"{BURDEN}/adjusted_burden.tsv",
        curves=f"{BURDEN}/coverage_response.tsv",
    log:
        f"{OUT}/logs/burden_model.log",
    shell:
        "python scripts/burden_model.py --config {CONFIG} --burden-config {BURDEN_CONFIG} --in {BURDEN} > {log} 2>&1"


rule burden_background:
    """Fraction of genomes carrying >= 1 rare gene-disrupting headline CxSV (per platform, Wilson CIs)."""
    input:
        counts=f"{BURDEN}/per_genome_counts.tsv",
        calls=f"{BURDEN}/calls_annotated.parquet",
    output:
        frac=f"{BURDEN}/background_carrier_fraction.tsv",
        dist=f"{BURDEN}/background_count_distribution.tsv",
        genes=f"{BURDEN}/dosage_gene_hits.tsv",
    log:
        f"{OUT}/logs/burden_background.log",
    shell:
        "python scripts/burden_background.py --config {CONFIG} --burden-config {BURDEN_CONFIG} --in {BURDEN} > {log} 2>&1"


rule burden_figures:
    input:
        rules.burden_model.output,
        rules.burden_background.output,
    output:
        f"{BURDEN}/figures/burden_raw_vs_adjusted.png",
        f"{BURDEN}/figures/burden_coverage_response.png",
        f"{BURDEN}/figures/burden_irr_forest.png",
        f"{BURDEN}/figures/burden_rare_gene.png",
    log:
        f"{OUT}/logs/burden_figures.log",
    shell:
        "python figures/burden_figures.py --in {BURDEN} --out {BURDEN}/figures > {log} 2>&1"
