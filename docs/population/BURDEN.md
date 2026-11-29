# Burden track — per-genome CxSV burden and its technical confounders

Part A of `analysis/population` (long-read CxSV landscape, panel-v1.3,
HC catalog hc-v1.1). Branch `population-burden`. Outputs:
`/mnt/sargasso1/CxSV/population/part_a/burden/`.

Questions: how many high-confidence (HC) CxSVs does a genome carry; how much
of the variation is technical (platform, coverage, read length, library
noise); what is left by superpopulation and sex once technical terms are
removed; and how often does a genome from a person with no known disease
carry a rare CxSV that overlaps an exon — the background a clinician should
expect.

## Code

| file | role |
|---|---|
| `analysis/population/lib/burden.py` | call categories, zero-filled per-genome counts, rarity proxy (`CarrierSites`, `call_rarity`), covariates (`model_frame`, `excess_noise`, `CoverageBasis`), NB GLMs (`estimate_alpha`, `fit_glm`, `irr_table`), Wilson CIs |
| `scripts/burden_read_stats.py` | regional read N50 per selected library |
| `scripts/burden_counts.py` | per-genome counts, rarity, exonic / ClinGen gene hits |
| `scripts/burden_model.py` | confounder models, coverage response, adjusted burden, superpopulation and sex summaries |
| `scripts/burden_background.py` | background carrier fractions, dosage-gene hits |
| `figures/burden_figures.py` | four figures from the summary tables |
| `rules/burden.smk`, `config/burden.yaml` | Snakemake stage and parameters |
| `tests/test_burden_lib.py` | synthetic-data unit tests |

Reproduce (from `analysis/population/`, env `cxsv-population` on freya):
`snakemake -s Snakefile --cores 16 burden_all` once the lead includes
`rules/burden.smk`; or run the five scripts in the order above with
`--config config/population.yaml --burden-config config/burden.yaml`.

## Methods

**Analysis set.** One selected library per individual (inventory rule) that
also passes library QC: **1,560 genomes** (`analysis_set.tsv`). The 22
selected libraries carrying `library_qc_flag` (20 ONT LRSC, 2 ONT 1kGP-1019)
have no HC calls by construction (HC requires QC pass) and are excluded
rather than counted as zero. Strata: ONT 1kGP-1019 987, ONT LRSC R10 229,
ONT LRSC R9 211, PacBio HiFi 133. Unrelated subset (for the background
fractions): 1,498.

**Counts.** Per genome: all HC calls, headline classes, supplement classes,
gene-disrupting (`core_exonic`: the linked-core span overlaps ≥ 1 exon of
`exons.filtered.bed`), autosomal and chrX calls. Genomes with no call in a
category are 0. Exon overlap recomputed from the core span agrees with the
catalog flag for 256,070 of 256,082 calls (12 catalog-exonic calls have no
recomputed exon; `exonic_check.tsv`).

**Rarity proxy.** Each core junction is matched to the release
`panel_junction_carriers.tsv` sites with the panel_match rule (svtype and
both contigs agree, both ends within 500 bp, INS length ratio ≥ 0.5). Its
carrier count is that of the matched site listing the individual as a
carrier (99.1% of 921,002 junctions), else the maximum over matched sites
(0.7%), else 1 (0.2%; `rarity_match_summary.tsv`). A call is *rare* when the
median carrier fraction (carriers / 1,582 individuals) of its core junctions
is < 1%. 216 CN-supported calls have no core junctions; their rarity is
undetermined and they are never called rare (`rarity_no_core_junctions.tsv`).
This is a proxy built for this track; **the Frequency track's CxSV-site
frequencies are canonical**, and Phase 3 reconciles the two. Thresholds
0.1%, 0.5% and 5% are in `rarity_sensitivity.tsv`.

**Read N50.** The registry has read N50 only for LRSC (cramino). To measure
all libraries the same way, `burden_read_stats.py` reads primary alignments
(flag & 0x904 = 0) that start inside four 2 Mb windows of unique CHM13
sequence (8 Mb). The regional N50 agrees with cramino N50 on LRSC
libraries: Spearman ρ 0.984 (R10, n = 241) and 0.987 (R9, n = 219)
(`read_stats/read_stats_check.tsv`). Median regional N50: ONT 1kGP-1019
20.9 kb, LRSC R10 35.2 kb, LRSC R9 48.2 kb, PacBio HiFi 19.6 kb.

**Covariates.** `lcov` = log2(coverage_x / 30); `ln50` = log2(read N50 /
20 kb); `sigma` = *excess depth noise*. Raw `cn_sigma` is almost a function
of coverage: within each platform log(cn_sigma) falls 0.34–0.47 per doubling
of coverage (the Poisson expectation is 0.35) with Spearman ρ −0.86 to −0.95.
Putting it beside coverage split one effect between two collinear terms (in
a first fit the coverage IRR came out < 1). `sigma` is therefore the
within-platform residual of log(cn_sigma) on `lcov`, per +10% (library noise
beyond what depth predicts). Library QC cannot be a term: every analysis
genome passes it. Sex = `sex_call` (776 female, 766 male, 18 ambiguous; no
called-vs-reported contradictions). Superpopulation reference EUR; 13 ONT
1kGP-1019 genomes have no superpopulation (`unknown`, kept as a level, not
plotted).

**Models.** Negative-binomial (NB2) GLMs (statsmodels). The dispersion α is
fitted by profile maximum likelihood on the fullest model of each outcome and
held fixed for every nested model of that outcome so deviances compare
(the discrete-NB joint MLE did not converge reliably; headline and exonic
counts are Poisson-like, α ≈ 0). Nested pooled models: platform only;
*technical* (stratum + lcov + ln50 + sigma); + sex; + superpopulation. Each
also in a *flexible* form with per-platform cubic B-splines in `lcov`
(`CoverageBasis`; knots at each platform's own quantiles), because the
coverage response saturates differently per platform. IRRs (forest plot)
come from the log-linear models (one interpretable slope); deviance
accounting, drop-one and the adjusted burden use the flexible models.
Within-platform models (no stratum term) give the superpopulation contrasts
used for any biological statement. Sensitivities: coverage ≥ 10x refit;
genome median depth instead of coverage_x; raw cn_sigma.

**Adjusted burden.** O/E = observed / expected under the flexible
technical + sex model; adjusted count = O/E × the model's prediction for a
reference profile (ONT 1kGP-1019 at its median coverage, N50 and noise,
female). `adjusted_burden.tsv`.

**Coverage response.** Per platform: NB GLM with a cubic B-spline in `lcov`
plus N50, noise, sex and superpopulation; the curve is the mean prediction
over that platform's genomes with every genome's coverage set to x
(standardised), 95% CI from 500 parametric-bootstrap coefficient draws
(seed 20261129), plotted between the platform's 5th and 95th coverage
percentiles. Local IRR per doubling at the 10th and 90th percentile is in
`coverage_saturation.tsv`.

**Background.** Fraction of genomes carrying ≥ 1 rare exonic headline-class
CxSV, and ≥ 1 such call overlapping an exon of a ClinGen gene with
haploinsufficiency score 3 (HI3, 421 genes) or triplosensitivity score 3
(TS3, 3 genes in the gene-level file). Stricter *dosage-concordant* version:
an HI3 gene counts only if a core breakend lies inside the gene body or the
call is a loss-type class (DEL+INV, DEL+DUP+INV, CN_linked_loss,
CN_linked_gain_loss, Chromothripsis_like); a TS3 gene only for gain-type
classes. Wilson 95% CIs, per platform, all genomes and unrelated only.

## Results

### Per-genome burden (`per_genome_summary.tsv`, n = 1,560 genomes)

| count per genome | mean | median (IQR) | range |
|---|---|---|---|
| all HC | 164.2 | 166 (147–187) | 2–252 |
| headline classes | 13.2 | 12 (10–16) | 0–36 |
| supplement classes | 151.0 | 152 (135–172) | 1–239 |
| gene-disrupting (exonic), any class | 11.7 | 12 (9–14) | 0–25 |
| exonic headline | 3.9 | 4 (2–5) | 0–11 |
| rare (< 1% carriers), any class | 10.7 | 10 (7–14) | 0–30 |
| rare exonic, any class | 0.81 | 1 (0–1) | 0–4 |
| rare exonic headline | 0.18 | 0 (0–0) | 0–3 |

Median all-HC by platform: ONT 1kGP-1019 154, LRSC R9 175, PacBio HiFi 173,
LRSC R10 195; headline 11, 14, 20, 18. Raw counts are not comparable across
platforms. The two lowest-count genomes (2 HC calls each) are ONT 1kGP-1019
libraries at 1.4x and 2.3x coverage.

### Technical confounders (`model_deviance.tsv`, `model_drop1.tsv`, `model_irr.tsv`)

Deviance explained, all HC / headline:

| model | all HC | headline |
|---|---|---|
| platform only | 17.3% | 41.0% |
| technical, one log-linear coverage slope | 51.7% | 51.4% |
| technical, per-platform coverage curves | 70.9% | 54.7% |
| … + sex | 71.0% | 54.8% |
| … + sex + superpopulation | 86.2% | 58.9% |

Drop-one from the full flexible model (share of null deviance): coverage
51.6% (all HC) / 13.1% (headline); superpopulation 15.3% / 4.1%; platform
5.4% / 1.4%; read N50 0.4% / 0.3%; excess depth noise 0.1% / < 0.1%; sex
< 0.1% / 0.2%. Coverage is the dominant technical term; library noise beyond
depth contributes almost nothing.

Pooled log-linear IRRs (full model; all HC / headline): coverage per
doubling 1.31 (1.30–1.33) / 1.30 (1.26–1.34); read N50 per doubling 1.10
(1.09–1.12) / 0.95 (0.91–0.99); excess noise per +10% 0.99 (0.98–1.00) /
1.00 (0.97–1.04); male vs female 1.00 (0.99–1.01) / 0.96 (0.94–0.99). The
platform IRRs (e.g. PacBio HiFi vs ONT 1kGP-1019: 0.88 all HC, 1.47
headline) are contrasts at 30x and depend on extrapolating the ONT
1kGP-1019 coverage slope (its median is 16.5x); they are not platform
sensitivities.

Coverage response (`coverage_saturation.tsv`): on ONT 1kGP-1019 the local
all-HC IRR per doubling falls from 1.85 at its 10th coverage percentile
(10.4x) to 1.08 at its 90th (26.9x); on LRSC R10 and R9 it is 0.92–1.03
across 29–53x (saturated); PacBio HiFi 1.13 (1.07–1.20). Headline counts do
not saturate as clearly: LRSC R10 1.40 (1.25–1.58) and PacBio HiFi 1.37
(1.15–1.63) per doubling at 30–50x; LRSC R9 1.10 (0.97–1.25).

Sensitivity: dropping the 84 genomes < 10x (all ONT 1kGP-1019) leaves full
log-linear deviance explained at 67.3% (all HC) and AFR IRR 1.25 (1.23–1.27); using
genome median depth instead of coverage_x changes technical deviance by
< 1 point; raw cn_sigma instead of excess noise raises the log-linear
technical model to 58.4% because cov^−0.5 partly captures saturation (the
flexible model captures it directly).

### Adjusted burden by superpopulation (`superpop_burden.tsv`, `model_irr_by_stratum.tsv`)

After adjustment the platform medians align (all HC 155.5–157.2; headline
11.1–11.3; `adjusted_burden.tsv`). AFR genomes carry the most CxSVs on every
platform, raw and adjusted. Within-platform AFR vs EUR IRRs, all HC: ONT
1kGP-1019 1.30 (1.26–1.34), LRSC R10 1.18 (1.15–1.22), LRSC R9 1.24
(1.19–1.29), PacBio HiFi 1.21 (1.17–1.26); headline: 1.18 (1.12–1.26), 1.11
(1.01–1.23), 1.21 (1.06–1.38), 1.19 (1.07–1.32). AMR, EAS and SAS are
within 10% of EUR (IRRs 0.90–1.07). This matches the higher genetic diversity of African
genomes; reference bias against non-European haplotypes on CHM13 could
contribute and is not separated here.

### Sex, autosomes vs chrX (`sex_chrom_burden.tsv`; 776 female, 766 male)

Autosomal HC counts do not differ by sex (male vs female IRR 0.996,
0.983–1.009). chrX HC counts are lower in males (IRR 0.69, 0.66–0.72; median
4 vs 6), consistent with one X copy (fewer chances to carry a variant), and
replicate in all four platforms (0.66–0.79). Headline autosomal counts show
a small male deficit (0.96, 0.94–0.99), driven by ONT 1kGP-1019 (0.95) and
not seen in the other platforms (CIs include 1).

### Background rate of rare gene-disrupting CxSVs (`background_carrier_fraction.tsv`)

| platform | genomes | ≥ 1 rare exonic headline | ≥ 1 in an HI3/TS3 gene | dosage-concordant |
|---|---|---|---|---|
| ONT 1kGP-1019 | 987 | 12.4% (10.4–14.6) | 0.81% (0.41–1.59) | 0.61% (0.28–1.32) |
| ONT LRSC R10 | 229 | 17.5% (13.1–22.9) | 0.44% (0.08–2.43) | 0.44% (0.08–2.43) |
| ONT LRSC R9 | 211 | 26.5% (21.0–32.9) | 0.47% (0.08–2.64) | 0.47% (0.08–2.64) |
| PacBio HiFi | 133 | 21.1% (15.0–28.7) | 0% (0–2.81) | 0% (0–2.81) |
| all | 1,560 | 15.8% (14.1–17.7) | 0.64% (0.35–1.18) | 0.51% (0.26–1.01) |

Unrelated individuals only (n = 1,498): 15.6%, 0.67%, 0.53%. Any HC class
(not only headline): 51–66% of genomes carry ≥ 1 rare exonic call, 0.96%
one in an HI3/TS3 gene. No rare exonic headline call hit a TS3 gene.

How to read this: with this pipeline, roughly **one in six to one in four
long-read genomes** from 1kGP participants (not clinically phenotyped,
presumed without severe early-onset disease) shows at least one rare,
exon-overlapping, headline-class CxSV call, and **about 1 in 200 shows one
over a ClinGen haploinsufficient gene**. These are *call-level* rates: they
include true variants, calling artefacts (headline-class assembly support is
~46%, so many of these calls may be false), and possible
lymphoblastoid-cell-line culture artefacts. The platform with the lowest
coverage reports the lowest rate (ONT 1kGP-1019, 16.5x), so the rate a
clinical-depth genome would show is closer to the 30–50x platforms (17–27%).
Rarity is the junction-level proxy above, not the Frequency track's site
frequency.

The 10 HI3-hit genomes (`dosage_call_details.tsv`, `dosage_gene_hits.tsv`)
are all singletons or near-singletons (median carrier fraction ≤ 0.76%).
Two are gains over an HI3 gene with no breakend inside it (GLI2, PDHA1) and
drop out of the dosage-concordant count. One needs individual review: a
3.5 Mb CN_linked_loss on chrX (27.6–31.1 Mb; DMD, GK, IL1RAPL1, NR0B1) in
NA12892, a female in a deeply characterised CEPH pedigree; a germline
deletion of this size there is implausible, so this is a candidate CN or
cell-line artefact.

## Caveats

* Per-class precision is provisional until the Spectrum track's
  contig-level adjudication; headline background rates inherit it.
* Platform and coverage are confounded (ONT 1kGP-1019 median 16.5x, others
  36–38x). Biological contrasts are read within platform.
* LCL-derived DNA: some rare calls may be culture-acquired.
* ClinGen gene-level TS3 has only 3 genes; region-level dosage
  (`clingen_region_dosage.tsv`) is not used here.

## Figures (`burden/figures/`)

* `burden_raw_vs_adjusted` — raw and adjusted counts by platform and
  superpopulation (all HC, headline).
* `burden_coverage_response` — standardised coverage-response curves per
  platform with per-genome points.
* `burden_irr_forest` — pooled IRRs, within-platform superpopulation IRRs,
  deviance explained.
* `burden_rare_gene` — rare exonic headline calls per genome; fraction of
  genomes with ≥ 1, overall and in ClinGen HI genes.
