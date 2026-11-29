# analysis/population/rules/spectrum.smk — spectrum track (Part A).
# Included from analysis/population/Snakefile; uses OUT and CONFIG from there.
# Class/size/structure spectrum, genomic distribution + hotspots, assembly
# adjudication of headline classes, junction signatures, figures.
# Env: cxsv-population (pandas/pysam) for all rules except adjudication,
# which needs mappy: ~/miniforge3/envs/cxsv-pop-spectrum (lock:
# analysis/population/envs/cxsv-pop-spectrum.explicit.txt).

SPEC = f"{OUT}/spectrum"
SPEC_CONFIG = "config/spectrum.yaml"
SPEC_PY = config.get("spectrum_python", "~/miniforge3/envs/cxsv-pop-spectrum/bin/python")


rule spectrum_all:
    input:
        f"{SPEC}/structure/class_summary.tsv",
        f"{SPEC}/distribution/enrichment.tsv",
        f"{SPEC}/adjudication/class_precision.tsv",
        f"{SPEC}/mechanism/mechanism_by_frequency.tsv",
        f"{SPEC}/figures/figure_checks.tsv",
        f"{SPEC}/key_numbers.tsv",


rule spectrum_structure:
    """Step 1: class rates per platform, size, junction count, composition, flank patterns."""
    input:
        hc=f"{OUT}/hc/hc_calls.parquet",
        libraries=f"{OUT}/inventory/libraries.tsv",
    output:
        summary=f"{SPEC}/structure/class_summary.tsv",
        rates=f"{SPEC}/structure/class_rates.tsv",
        per_genome=f"{SPEC}/structure/per_genome_counts.tsv",
    log:
        f"{OUT}/logs/spectrum_structure.log",
    shell:
        "python scripts/spectrum_structure.py --config {CONFIG} --spectrum-config {SPEC_CONFIG} "
        "--out {SPEC}/structure > {log} 2>&1"


rule spectrum_distribution:
    """Step 2: callable mask, population sites, 1 Mb density, permutation enrichment, hotspots."""
    input:
        hc=f"{OUT}/hc/hc_calls.parquet",
        libraries=f"{OUT}/inventory/libraries.tsv",
    output:
        enrichment=f"{SPEC}/distribution/enrichment.tsv",
        bins=f"{SPEC}/distribution/bins.tsv",
        hotspots=f"{SPEC}/distribution/hotspots.tsv",
        sites=f"{SPEC}/distribution/sites.parquet",
        call_sites=f"{SPEC}/distribution/call_sites.parquet",
    threads: 16
    resources:
        mem_mb=48000,
    log:
        f"{OUT}/logs/spectrum_distribution.log",
    shell:
        "python scripts/spectrum_distribution.py --config {CONFIG} --spectrum-config {SPEC_CONFIG} "
        "--out {SPEC}/distribution --workers {threads} > {log} 2>&1"


rule spectrum_adjudication_sample:
    """Step 3a: seeded sample of headline calls from individuals with assemblies."""
    input:
        hc=f"{OUT}/hc/hc_calls.parquet",
        individuals=f"{OUT}/inventory/individuals.tsv",
    output:
        calls=f"{SPEC}/adjudication/sample_calls.tsv",
        junctions=f"{SPEC}/adjudication/sample_junctions.tsv",
    log:
        f"{OUT}/logs/spectrum_adjudication_sample.log",
    shell:
        "python scripts/spectrum_adjudication_sample.py --config {CONFIG} --spectrum-config {SPEC_CONFIG} "
        "--out {SPEC}/adjudication > {log} 2>&1"


rule spectrum_fetch_assemblies:
    """Step 3b: consortium contig->CHM13v2 BAMs + haplotype FASTAs (network; md5-checked)."""
    input:
        calls=f"{SPEC}/adjudication/sample_calls.tsv",
    output:
        files=f"{SPEC}/adjudication/alignment_files.tsv",
    log:
        f"{OUT}/logs/spectrum_fetch_assemblies.log",
    shell:
        "python scripts/spectrum_fetch_assemblies.py --config {CONFIG} --spectrum-config {SPEC_CONFIG} "
        "--sample-dir {SPEC}/adjudication --workers 8 > {log} 2>&1"


rule spectrum_adjudicate:
    """Step 3c: SUPPORTED / CONTRADICTED / UNRESOLVED per call; per-class precision."""
    input:
        calls=f"{SPEC}/adjudication/sample_calls.tsv",
        files=f"{SPEC}/adjudication/alignment_files.tsv",
    output:
        precision=f"{SPEC}/adjudication/class_precision.tsv",
        calls=f"{SPEC}/adjudication/call_adjudication.tsv",
        matches=f"{SPEC}/adjudication/junction_matches.tsv",
        blocks=f"{SPEC}/adjudication/contig_blocks.tsv",
    threads: 12
    log:
        f"{OUT}/logs/spectrum_adjudicate.log",
    shell:
        "{SPEC_PY} scripts/spectrum_adjudicate.py --config {CONFIG} --spectrum-config {SPEC_CONFIG} "
        "--sample-dir {SPEC}/adjudication --workers {threads} > {log} 2>&1"


rule spectrum_mechanism:
    """Step 4 (optional): junction signatures of supported calls, rare vs common."""
    input:
        matches=f"{SPEC}/adjudication/junction_matches.tsv",
        sites=f"{SPEC}/distribution/sites.parquet",
    output:
        table=f"{SPEC}/mechanism/mechanism_by_frequency.tsv",
    log:
        f"{OUT}/logs/spectrum_mechanism.log",
    shell:
        "python scripts/spectrum_mechanism.py --config {CONFIG} --spectrum-config {SPEC_CONFIG} "
        "--adjudication {SPEC}/adjudication --distribution {SPEC}/distribution --out {SPEC}/mechanism > {log} 2>&1"


rule spectrum_figures:
    """Figures (PNG + PDF) from the summary tables; figure_checks.tsv = overlap report."""
    input:
        f"{SPEC}/structure/class_summary.tsv",
        f"{SPEC}/distribution/enrichment.tsv",
        f"{SPEC}/adjudication/class_precision.tsv",
        f"{SPEC}/mechanism/mechanism_by_frequency.tsv",
    output:
        checks=f"{SPEC}/figures/figure_checks.tsv",
    log:
        f"{OUT}/logs/spectrum_figures.log",
    shell:
        "python figures/spectrum_figures.py --spectrum-dir {SPEC} --out {SPEC}/figures > {log} 2>&1"


rule spectrum_summary:
    """Every reported spectrum number in one table (key_numbers.tsv)."""
    input:
        f"{SPEC}/structure/class_summary.tsv",
        f"{SPEC}/distribution/enrichment.tsv",
        f"{SPEC}/adjudication/class_precision.tsv",
        f"{SPEC}/mechanism/mechanism_by_frequency.tsv",
    output:
        f"{SPEC}/key_numbers.tsv",
    shell:
        "python scripts/spectrum_summary.py --spectrum-dir {SPEC} > {OUT}/logs/spectrum_summary.log 2>&1"
