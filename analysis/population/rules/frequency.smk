# analysis/population frequency track: CxSV sites, frequency spectrum,
# superpopulation differentiation, catalogue novelty, constraint by frequency.
# Included by analysis/population/Snakefile (uses OUT and CONFIG from there).
# Methods and results: docs/population/FREQUENCY.md.

FREQ = f"{OUT}/frequency"
FREQ_CONFIG = "config/frequency.yaml"
FREQ_ARGS = f"--config {CONFIG} --track-config {FREQ_CONFIG}"


rule frequency_all:
    input:
        f"{FREQ}/figures/frequency_sfs.png",
        f"{FREQ}/figures/frequency_superpop.png",
        f"{FREQ}/figures/frequency_novelty.png",
        f"{FREQ}/figures/frequency_constraint.png",
        f"{FREQ}/figures/frequency_site_sensitivity.png",


rule frequency_sites:
    """CxSV population sites from the frozen HC catalog (+ tolerance x fraction grid)."""
    input:
        hc=f"{OUT}/hc/hc_calls.parquet",
        junctions=f"{OUT}/hc/hc_core_junctions.parquet",
        individuals=f"{OUT}/inventory/individuals.tsv",
    output:
        sites=f"{FREQ}/sites.parquet",
        members=f"{FREQ}/site_members.parquet",
        site_junctions=f"{FREQ}/site_junctions.parquet",
        carriers=f"{FREQ}/site_carriers.tsv",
        denominators=f"{FREQ}/frequency_denominators.tsv",
        sensitivity=f"{FREQ}/site_sensitivity.tsv",
    threads: 6
    log:
        f"{OUT}/logs/frequency_sites.log",
    shell:
        "python scripts/frequency_sites.py {FREQ_ARGS} --sensitivity --workers {threads} > {log} 2>&1"


rule frequency_spectrum:
    """SFS by class, projected per-platform spectra, single-platform excess, per-individual bins."""
    input:
        rules.frequency_sites.output,
    output:
        f"{FREQ}/spectrum/sfs_by_class.tsv",
        f"{FREQ}/spectrum/sfs_counts.tsv",
        f"{FREQ}/spectrum/platform_projected_sfs.tsv",
        f"{FREQ}/spectrum/platform_bin_summary.tsv",
        f"{FREQ}/spectrum/single_platform.tsv",
        f"{FREQ}/spectrum/site_platform_flags.tsv",
        f"{FREQ}/spectrum/singleton_fragments.tsv",
        f"{FREQ}/spectrum/per_individual_bins.tsv",
    log:
        f"{OUT}/logs/frequency_spectrum.log",
    shell:
        "python scripts/frequency_spectrum.py {FREQ_ARGS} > {log} 2>&1"


rule frequency_differentiation:
    """Superpopulation frequencies, equal-n sharing, platform-adjusted tests, PCA."""
    input:
        rules.frequency_sites.output,
    output:
        f"{FREQ}/differentiation/superpop_freq.tsv",
        f"{FREQ}/differentiation/sharing_downsampled.tsv",
        f"{FREQ}/differentiation/site_tests.tsv",
        f"{FREQ}/differentiation/test_summary.tsv",
        f"{FREQ}/differentiation/top_differentiated.tsv",
        f"{FREQ}/differentiation/pca_individuals.tsv",
        f"{FREQ}/differentiation/pca_variance.tsv",
        f"{FREQ}/differentiation/pca_eta2.tsv",
    log:
        f"{OUT}/logs/frequency_differentiation.log",
    shell:
        "python scripts/frequency_differentiation.py {FREQ_ARGS} > {log} 2>&1"


rule frequency_novelty:
    """Site-level representation in HGSVC3, HPRC r2, CoLoRSdb and gnomAD-SV v4.1."""
    input:
        rules.frequency_sites.output,
    output:
        f"{FREQ}/novelty/site_novelty.tsv",
        f"{FREQ}/novelty/novelty_summary.tsv",
    log:
        f"{OUT}/logs/frequency_novelty.log",
    shell:
        "python scripts/frequency_novelty.py {FREQ_ARGS} > {log} 2>&1"


rule frequency_callable_mask:
    """Bases callable in >= 50 % of selected QC-pass libraries (permutation space)."""
    input:
        libraries=f"{OUT}/inventory/libraries.tsv",
    output:
        mask=f"{FREQ}/constraint/callable_mask.bed",
        summary=f"{FREQ}/constraint/callable_mask_summary.tsv",
    resources:
        mem_mb=16000,
    log:
        f"{OUT}/logs/frequency_callable_mask.log",
    shell:
        "python scripts/frequency_callable_mask.py {FREQ_ARGS} > {log} 2>&1"


rule frequency_constraint:
    """Exon / gene / LOEUF / ClinGen / OMIM overlap by frequency vs callability-matched permutations."""
    input:
        rules.frequency_sites.output,
        mask=rules.frequency_callable_mask.output.mask,
        support=f"{OUT}/validation/call_support.parquet",
    output:
        f"{FREQ}/constraint/constraint_obs_exp.tsv",
        f"{FREQ}/constraint/constraint_trend.tsv",
        f"{FREQ}/constraint/constraint_trend_glm.tsv",
        f"{FREQ}/constraint/assembly_support_by_bin.tsv",
        f"{FREQ}/constraint/permutation_log.tsv",
    log:
        f"{OUT}/logs/frequency_constraint.log",
    shell:
        "python scripts/frequency_constraint.py {FREQ_ARGS} > {log} 2>&1"


rule frequency_figures:
    """Frequency-track figures (PNG + PDF) from the summary tables."""
    input:
        rules.frequency_spectrum.output,
        rules.frequency_differentiation.output,
        rules.frequency_novelty.output,
        rules.frequency_constraint.output,
    output:
        f"{FREQ}/figures/frequency_sfs.png",
        f"{FREQ}/figures/frequency_superpop.png",
        f"{FREQ}/figures/frequency_novelty.png",
        f"{FREQ}/figures/frequency_constraint.png",
        f"{FREQ}/figures/frequency_site_sensitivity.png",
    log:
        f"{OUT}/logs/frequency_figures.log",
    shell:
        "python figures/frequency_figures.py --config {CONFIG} > {log} 2>&1"
