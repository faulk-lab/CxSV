# Population landscape of long-read CxSVs (analysis/population, Part A)

Status: **Part A complete** (2026-11-29), branch `population-landscape`. Manuscript section: draft 0.5,
"Complex SVs in 1,560 presumed-healthy long-read genomes" (Figure 7, Supplementary Figures S1-S17,
Supplementary Tables S8-S17). Part B, the short- vs long-read detection comparison, is **held**
(PI, 2026-11-28); its tables can attach to the shared junction-site schema used here.

## Purpose

A descriptive, population-scale characterisation of complex structural variants in the Skein background
panel: 1,619 long-read libraries from 1,582 1kGP individuals (ONT 1kGP-1019, LRSC ONT R9/R10, PacBio
HiFi), aligned to T2T-CHM13v2 (hs1). The module is analysis-only and is not part of the calling
fingerprint; it never changes a panel release or a patient bundle.

## Inputs (pinned)

| input | value |
|---|---|
| panel release | `cxsv-panel-20261111-aa64baf08272` (tag `panel-v1.3`), manifest sha256 `6ae39d76...` (checked by `lib/popcfg.check_release_pin`) |
| per-sample outputs | `/mnt/sargasso1/CxSV/build/panel-v1.3/results/panel/samples/<cohort>/<sample>/` |
| registry / pedigree | `/mnt/sargasso1/CxSV/datasets/registry` (sample sheets; 1kGP 3,202 pedigree) |
| library QC | `calibration/library_qc/flagged_v1.1.tsv` |
| assembly truth | HGSVC3 (HGSVC2024v1.0 SV/INV VCFs, 1,909 PAV complex SVs), HPRC release 2 MC-CHM13 VCF |
| adjudication assemblies | HGSVC3 / HPRC r2 haplotype FASTAs and consortium contig-to-CHM13 BAMs, `/mnt/sargasso1/CxSV/datasets/assemblies/` (48 individuals, 223 GB, manifest) |
| population catalogues | CoLoRSdb v1.2.0, gnomAD-SV v4.1 (item-4 junction-site tables) |

## Workflow

`analysis/population/Snakefile` (run from `analysis/population`, env `cxsv-population`; the adjudication
step uses `cxsv-pop-spectrum`, `analysis/population/envs/`):

| phase | rules | outputs (`/mnt/sargasso1/CxSV/population/part_a/`) |
|---|---|---|
| 0 | `inventory`, `profile_structure` | `inventory/`, `profile/` |
| 1 | `build_catalog`, `assembly_truth`, `validate_tiers`, `diagnose_hc`, `compare_hc_rules`, `freeze_hc` | `catalog/`, `truth/`, `validation/`, `diag/`, `hc/` (frozen HC v1.1 + `hc_freeze.json`) |
| 2 | `rules/burden.smk`, `rules/spectrum.smk`, `rules/frequency.smk` | `burden/`, `spectrum/`, `frequency/` |
| 3 | `reconcile_sites`, `landscape_figures` | `reconcile/`, `figures/` |

Track methods and results: [docs/population/BURDEN.md](population/BURDEN.md),
[docs/population/SPECTRUM.md](population/SPECTRUM.md), [docs/population/FREQUENCY.md](population/FREQUENCY.md).

## Decisions (PI)

1. 2026-11-28 - Part A only; Part B held.
2. 2026-11-28 - one library per individual: highest `coverage_x` (ties PacBio HiFi > LRSC R10 > LRSC R9 > ONT-1019); all libraries are used as replicates.
3. 2026-11-28 - population sites by junction matching with panel_match rules (>= 75% of linked-core junctions within 500 bp, type-aware).
4. 2026-11-28 - headline (main-text) classes are the canonical rearrangement classes; Nested_SV, Multi_breakpoint_cluster, Complex_other, Overlapping_types and INS+DEL go to the supplement.
5. 2026-11-28 - HC v1 = library-QC pass + linked core >= 2 junctions (1 kb) + >= 1 core junction >= 1 kb or INV/BND + >= 50% multi-caller core junctions; SD is a stratum, never an exclusion.
6. 2026-11-29 - HC frozen as **hc-v1.1** = HC v1 minus satellite-anchored calls (tier `hc_satellite_lowconf`, supplement only): satellite calls fail both truths (assembly 24% vs 83%; replicate junctions 60% vs 89%).
7. 2026-11-29 - headline-class precision settled by contig-level adjudication (Spectrum track), not by VCF support.
8. 2026-11-29 - manuscript reports 60,347 sites / 63.7% singletons at the PI rule with the sensitivity range; exon depletion is a finding, the rare-vs-common selection trend is suggestive only.

Denominators: per-genome n = 1,560 library-QC-pass selected genomes (22 selected libraries are QC-flagged);
frequency n = 1,498 unrelated individuals with a QC-pass selected library.

## Key results (sources in the track docs)

| quantity | value |
|---|---|
| HC calls per genome | median 166 (IQR 147-187); headline classes median 12, mean 13.2 |
| HC v1.1 validation | assembly support 72% at 1 kb (null 1.5%); replicate junctions 86%; replicate CxSV call 59% |
| headline adjudication (contigs) | 133 supported / 3 contradicted / 57 unresolved of 193; precision 0.978 (0.937-0.992); lower bound 0.689; VCF support 0.497 |
| technical confounding | technical terms 70.9% of deviance (coverage 51.6%); AFR vs EUR 1.18-1.30 within platform |
| sites | 60,347 (58,407 with an unrelated carrier); 63.7% singleton, 0.58% common; 24,397-85,123 across the rule grid |
| enrichment (callability-matched) | SD 6.0x, subtelomere 6.4x, TR 1.7x; gene 0.79x, exon 0.57x |
| novelty vs 4 catalogues | known 38.3%, partial 50.5%, novel 11.2% (site level) |
| constraint | exon O/E 0.29-0.44 in every frequency bin; frequency trend suggestive |
| clinical background | 15.8% of genomes carry >= 1 rare exonic headline call; 0.64% over a ClinGen HI3 gene; 0 TS3 |

## Known limitations

See manuscript draft 0.5 Limitations 13-16: satellite-anchored CxSVs not described; precision sampled
(193 calls, 57 unresolved; CN-linked classes not adjudicated); lymphoblastoid-cell-line DNA; platform
heterogeneity (39% of sites >= 1% show a platform effect). Site tables: the Frequency track's
`frequency/sites.parquet` is canonical; the Spectrum track's independently clustered sites (same rule,
used for its permutation null) are compared in `reconcile/site_reconciliation.tsv`.

## Environment

`envs/cxsv-population.yaml` + `envs/cxsv-population.explicit.txt` (freya `~/miniforge3/envs/cxsv-population`);
`analysis/population/envs/cxsv-pop-spectrum.explicit.txt` (mappy, adjudication). The pipeline env
`cxsv-pipeline` is frozen and unchanged.
