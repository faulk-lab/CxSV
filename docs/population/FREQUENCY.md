# Part A — CxSV frequency spectrum, differentiation, novelty and constraint

Track: `frequency` (branch `population-frequency`). Code: `analysis/population/lib/frequency.py`,
`scripts/frequency_*.py`, `figures/frequency_figures.py`, `rules/frequency.smk`,
`config/frequency.yaml`, tests `tests/test_frequency_*.py`. Outputs (NAS):
`/mnt/sargasso1/CxSV/population/part_a/frequency/`.

Inputs are the frozen HC catalog **hc-v1.1** (sha256 checked against `hc/hc_freeze.json` on every
run) and release **panel-v1.3** (`popcfg.check_release_pin`). Every number below is copied from
a table named in brackets, under `part_a/frequency/`.

## 1. Population sites

**Rule (PI-approved).** HC calls of the selected library of each individual (256,082 calls) are
clustered across individuals with a leader-based scheme. A call joins an existing site when
at least 75 % of the leader's linked-core junctions match one of its junctions **and** at least
75 % of its junctions match one of the leader's. Matching uses the panel_match junction rule:
svtype and both contigs agree, both ends within 500 bp, and INS length ratio ≥ 0.5. Calls are
visited in genome order and join the best leader, ranked by highest symmetric fraction, then
smallest breakend distance, then earliest site; otherwise they found a new site. Because
membership is tested against the leader only, sites cannot chain. CN-supported classes whose
linked core has no junctions match on ≥ 50 % reciprocal span overlap and the same class
(191 sites). Representative coordinates are the lower medians of the members' core start/end.
The class is the members' modal class, with ties going to the leader's class.
`class_consistency` records agreement.

**Frequency population.** Carrier frequency = carriers / 1,498. The denominator is the 1,518
unrelated individuals minus 20 whose selected library is library-QC-flagged and therefore has
no HC calls [frequency_denominators.tsv]. CxSV calls carry no dosage, so these are **carrier**
frequencies, not allele frequencies. Bins: singleton (1 carrier), rare (2 carriers to < 1 %),
low (1–5 %), common (≥ 5 %).

**Deliverable for other tracks.** `sites.parquet` holds one row per site: coordinates, class,
carrier counts overall/per stratum/per superpopulation, `carrier_freq`, `freq_bin`, a members
list and leader call. `site_members.parquet` holds one row per member call. `site_junctions.parquet`
holds the representative (leader) core junctions. `site_carriers.tsv` lists carrier
individuals. Platform red flags are in `spectrum/site_platform_flags.tsv`.

| result | value | table |
|---|---|---|
| sites | 60,347; 58,407 with ≥ 1 unrelated carrier | sites.log / sfs_by_class.tsv |
| singleton / rare / low / common | 63.7 % / 31.4 % / 4.2 % / 0.58 % (338 sites) | spectrum/sfs_by_class.tsv |
| headline-class sites | 5,615; singleton 74.3 %, common 21 sites | spectrum/sfs_by_class.tsv |

**Sensitivity of the site rule** [site_sensitivity.tsv]. The site count depends strongly on
the rule. At ≥ 75 % matched, 250 / 500 / 1,000 bp tolerance gives 85,123 / 58,407 / 40,691
sites with unrelated carriers, with singleton fractions of 69.1 / 63.7 / 60.5 %. At ≥ 50 %
matched, the same tolerances give 38,147 / 29,887 / 24,397 sites (singletons 55.3 / 53.1 /
51.2 %). The spectrum is always singleton-dominated, but absolute site counts are rule-dependent
by about 2-fold.

**Fragmentation.** 58.9 % of singleton sites share at least one core junction with a recurrent
site's representative junctions, and 51.7 % share at least half [spectrum/singleton_fragments.tsv].
A large part of the singleton tail is therefore partial, private versions of recurrent
rearrangements: caller-level differences in the linked core, or real allelic variation at a
shared hotspot. These are not wholly independent private events. Treat singleton counts as an
upper bound on private rearrangement sites.

## 2. Frequency spectrum and platform

* **Per-platform shape.** Each stratum's carrier counts were projected (hypergeometrically) to
  80 individuals. The projected singleton share is 74.9 % (ONT 1kGP-1019), 74.5 % (LRSC R10),
  74.2 % (LRSC R9) and 70.4 % (PacBio HiFi) [spectrum/platform_bin_summary.tsv]. The shape of the
  SFS is therefore not platform-driven.
* **Per-individual burden is coverage-driven.** Median singleton sites per individual are 20
  (ONT 1kGP-1019, median 16.5×), 36 (LRSC R10, 37.9×), 28 (LRSC R9, 36.2×) and 32 (HiFi, 36.5×)
  [spectrum/per_individual_by_stratum.tsv].
* **Red flag: one-platform recurrent sites.** These are sites whose carriers all come from one
  platform, compared with the hypergeometric expectation under random platform labels
  [spectrum/single_platform.tsv]. The excess grows with carrier count:

  | carriers | observed | expected |
  |---|---|---|
  | 3–4 | 2,226 | 1,342 |
  | 5–9 | 1,011 | 302 |
  | 10–14 | 216 | 11.7 |
  | 15–74 | 113 | 0.7 |
  | ≥ 75 | 0 | — |

  Most of the excess is ONT 1kGP-1019-only: 202 of 216 sites at 10–14 carriers and 96 of 113 at
  15–74. With a per-site flag of P(all carriers on that platform) < 0.001, 385 sites are flagged
  (PacBio 182, LRSC R10 105, ONT 1kGP-1019 69, LRSC R9 29). Flagged sites are 2.7 % of rare
  sites with ≥ 3 carriers (299 of 11,103) and 3.5 % of low-frequency sites (86 of 2,475); no
  common site is flagged
  [spectrum/platform_flag_summary.tsv, spectrum.log]. These sites are candidate platform
  artefacts or platform-specific representations. Exclude them where a single-platform
  artefact would matter.

## 3. Superpopulation differentiation

The 1,485 frequency-population individuals with a superpopulation label are used (13 'unknown'
dropped). Platform composition differs modestly across superpopulations: 62.9–69.7 % of each are ONT
1kGP-1019, and the PacBio HiFi share ranges from 3.9 % (AFR, AMR) to 10.3 % (EUR)
[differentiation/composition.tsv]. Platform therefore still has to be adjusted for.

* **Equal n (228 per superpopulation, 50 seeded downsamples)** [differentiation/sharing_downsampled.tsv].
  Among sites with ≥ 2 carriers in the downsample, 22.6 % are private to one superpopulation,
  65.0 % are shared and 12.4 % are cosmopolitan. 0 % of common sites are private (94.4 %
  cosmopolitan), against 26.6 % of rare sites. Private sites per superpopulation: AFR 1,825,
  EAS 672, SAS 520, AMR 429, EUR 420 [differentiation/private_by_superpop.tsv]. The AFR excess
  is the expected pattern for greater African diversity.
* **Per-site tests (sites ≥ 1 %, n = 2,813)** [differentiation/test_summary.tsv]. The model is a
  binomial GLM, carrier ~ superpopulation + platform + log coverage, with LRTs and BH FDR 5 %.
  1,473 sites differ by superpopulation after platform adjustment (1,357 unadjusted). **1,106
  (39 %) show a platform effect given ancestry and coverage**, so carrier status at many
  low/common sites depends on the platform: treat panel frequencies as platform-mixture
  estimates. The median G_ST is 0.015 for common sites.
* **Top differentiated sites** [differentiation/top_differentiated.tsv] (G_ST-ranked, adjusted
  q < 0.05, frequency ≥ 5 %) include sites at *BBS9* (EAS 35 % vs ≤ 6 % elsewhere), chr14:28.9 Mb
  (AFR 25 %) and *NPIPA2* (16p13.11 SD region). 17 of the top 25 also carry a significant
  platform effect: interpret them as ancestry-associated, not ancestry-specific.
* **PCA of carrier profiles** (sites ≥ 1 %) [differentiation/pca_eta2.tsv]. With all platforms,
  PC1 separates ancestry (η² superpopulation 0.78) and PC2/PC3 separate platform (η² platform
  0.80 / 0.85). Within ONT 1kGP-1019 only (n = 964), PC1 and PC2 are ancestry (η² 0.85, 0.72).

## 4. Novelty against public catalogues (site level)

The representative junctions of each of 58,216 junction-mode sites are matched to the
HGSVC3, HPRC r2, CoLoRSdb and gnomAD-SV v4.1 (lifted to hs1) junction-site tables. The
panel_match rule is used (type-aware, 500 bp, `workflow/lib/cxsv_matching.SiteIndex`). A site is
*known* when ≥ 75 % of its junctions match, *partial* when some match, and *novel* when none do.
A type-agnostic breakend match is reported alongside [novelty/novelty_summary.tsv,
novelty/site_novelty.tsv].

* Any catalogue: known 38.3 %, partial 50.5 %, novel 11.2 %. Headline classes: known 23.8 %,
  partial 64.3 %, novel 11.9 %.
* Representation rises with frequency (any catalogue, known): singleton 32.3 %, rare 47.7 %,
  low 55.9 %, common 57.7 %.
* Per catalogue (all sites, known): CoLoRSdb 22.6 %, HPRC r2 24.8 %, HGSVC3 18.8 %, gnomAD-SV
  6.6 %. The short-read gnomAD-SV catalogue rarely holds the full junction set (63.1 % novel).
* Copy-number-defined classes (CN-linked gain/loss, DUP-TRP/INV-DUP) are mostly novel (57–75 %).
  Their junctions are duplication-type records that catalogues usually write as insertions.

**Caveats.** This is **site-level novelty, not a detection-efficiency comparison**; Part B is
held. The catalogues are not independent of the panel: HGSVC3 (19) and HPRC r2 (50) individuals
are panel members, and CoLoRSdb includes HPRC samples. The summary therefore also reports
novelty separately for sites with and without a catalogue-individual carrier
(`carried_by_catalogue_individual`). Catalogues write complex alleles as simpler or different
record types (e.g. HPRC MC under-represents inversions), so "partial" mostly means "some
junctions represented differently". It is not evidence of a new rearrangement.

## 5. Functional constraint by frequency

**Features.** Overlap of the representative core span with an exon (`exons.filtered.bed`), a gene
body (`genes.final.bed`), the extent of a LOEUF first-decile gene (1,794 genes), a ClinGen HI or
TS score-3 gene (423), or an OMIM-disease gene (4,983; HPO rows with an OMIM disease id)
[constraint/feature_sets.tsv].

**Null.** Each site's span is placed at random on its own chromosome, preserving length, with
both ends inside the callable mask. The mask is bases callable in ≥ 50 % of the 1,560 selected
QC-pass libraries (2.86 Gb), minus RepeatMasker satellites (final 2.84 Gb). There are 1,000
permutations, seeded. Of 58,407 sites, 44,831 have both ends in the mask and enter the test;
13,565 have an end that is not callable in ≥ 50 % of libraries [constraint/permutation_log.tsv].
Placement fell back to start-only for 8,602 of 44.8 M placements. A second null places
SD-anchored sites (≥ 50 % of members SD-anchored) in SD sequence and the rest outside SDs
(`callable_sd`).

**Results** [constraint/constraint_obs_exp.tsv, constraint_trend_glm.tsv, constraint_trend.tsv]:

* Exon overlap is 2–4-fold below the null in every bin. O/E is 0.44 for singletons, 0.34 rare,
  0.29 low and 0.38 common (95 % permutation intervals within 0.27–0.49). Gene-body O/E is
  0.67–0.78. LOEUF first-decile, ClinGen and OMIM genes are also depleted, but the ClinGen
  intervals cross 1 for low and common sites.
* **Frequency trend.** This is a per-site logistic model on log10(carriers) with the site's
  permutation probability as offset, so span and callability are controlled. For exons:
  - all classes: β = −0.25 per 10× more carriers (95 % CI −0.33 to −0.16, p = 3.4e-8);
  - supplement classes: β = −0.45;
  - **assembly-supported sites: β = −0.41 (−0.66 to −0.17, p = 9.5e-4, n = 4,372).**

  Rarer sites hit exons more than common sites relative to their null, which is the direction
  purifying selection predicts.
* **This is not a clean purifying-selection result.**
  1. Headline classes show the opposite exon trend (β = +0.84, n = 4,511), driven by depletion
     weakening at higher frequency.
  2. The gene-body-level sets (gene, LOEUF, ClinGen, OMIM) show positive β across all sites.
     For gene, LOEUF and ClinGen this disappears in the assembly-supported subset (gene 0.07,
     LOEUF −0.08, ClinGen 0.08; all CIs include 0). OMIM stays positive (0.19, p = 0.019).
  3. The two-bin contrast (singleton + rare vs common, site bootstrap) is not significant for
     any feature, because only 327 common sites are in the mask. For exons the ratio of O/E is
     1.06 (0.78–1.63).
  4. Precision varies with frequency. Assembly support is 64 % for singleton member calls vs
     75 / 76 / 68 % for rare / low / common, and 37 % for headline singletons
     [constraint/assembly_support_by_bin.tsv]. Random false positives push singleton O/E toward
     1 and would mimic the exon trend; the assembly-supported subset is the guard against this,
     and it retains the exon trend.
  5. LCL culture-acquired events also contribute to singletons.
  6. The SD-matched null gives the same signs [constraint_trend_glm.tsv, scheme callable_sd].

**Conclusion for the manuscript.** Long-read CxSVs are strongly depleted from exons and
dosage-sensitive genes at every frequency. Within assembly-supported sites, exon-disrupting
CxSVs are skewed toward lower frequency, consistent with purifying selection on coding
disruption. Gene-body (intronic) overlap shows no frequency gradient once precision is
controlled.

## 6. Figures

`figures/frequency_sfs`, `frequency_superpop`, `frequency_novelty`, `frequency_constraint` and
`frequency_site_sensitivity` (supplementary) are rendered as PNG + PDF from the tables above.
The figstyle overlap report is empty for all five.

## Deviations and limitations

* Frequencies use 1,498 individuals, not 1,518: 20 unrelated individuals have a
  library-QC-flagged selected library and no HC calls.
* Novelty excludes the 191 span-mode sites, which have no junctions.
* The constraint tests use 44,831 of 58,407 sites (both ends in the callable mask).
* Two-bin contrasts are underpowered (327 common sites).
* Per-class precision stays provisional until the Spectrum track's contig-level adjudication.

## Reproduce

```
cd analysis/population
snakemake -s Snakefile --cores 12 frequency_all   # after the lead includes rules/frequency.smk
```
or run `scripts/frequency_{sites,spectrum,differentiation,novelty,callable_mask,constraint}.py`
then `figures/frequency_figures.py`. Each takes `--config config/population.yaml
--track-config config/frequency.yaml`. Seeds are in `config/frequency.yaml`.
