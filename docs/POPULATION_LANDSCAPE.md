# Population landscape of long-read CxSVs (analysis/population, Part A)

Status: **Phase 0 (scoping)**, branch `population-landscape`.

## Purpose

A descriptive, population-scale characterisation of complex structural
variants in the CxSV background panel: 1,619 long-read libraries from 1,582
1kGP individuals (ONT 1kGP-1019, 1kGP-LRSC ONT R9/R10, PacBio HiFi), all
aligned to T2T-CHM13v2 (hs1). As far as we know, no population-scale
long-read survey of CxSVs has been reported.

**Part B** compares short- and long-read detection: 1kGP 30x Illumina for
the same individuals, a state-of-the-art short-read CxSV pipeline and
recovery against this catalog. It is **held** (PI, 2026-11-28). Part A
tables use the shared junction-site schema so Part B can attach later.

## Inputs (pinned)

| input | value |
|---|---|
| panel release | `cxsv-panel-20261111-aa64baf08272` (tag `panel-v1.3`) |
| calling fingerprint | `aa64baf08272...` |
| release dir | `/mnt/sargasso1/CxSV/build/panel-v1.3/results/panel/release` |
| per-sample outputs | `/mnt/sargasso1/CxSV/build/panel-v1.3/results/panel/samples/<cohort>/<sample>/` (`cxsv/cxsv_master_table.tsv`, `junctions/junctions.tsv`, `cn/stats.json`) |
| registry | `/mnt/sargasso1/CxSV/datasets/registry` (sample sheets, 1kGP 3,202 pedigree) |
| library QC | `calibration/library_qc/flagged_v1.1.tsv` (24 libraries) |
| assembly comparators | HGSVC3 (HGSVC2024v1.0: SV VCF + 1,909 PAV complex SVs on CHM13), HPRC release 2 MC-CHM13 VCF |
| population catalogues | CoLoRSdb v1.2.0, gnomAD-SV v4.1 (item-4 junction-site tables) |

`lib/popcfg.check_release_pin()` refuses to run against any other release.

## Plan

1. Phase 0: scaffold, input inventory, PI decisions (library rule, HC definition, headline classes).
2. Phase 1: analysis-ready tables, confidence tiers, assembly/replicate validation, frozen HC catalog (PI checkpoint).
3. Phase 2 (parallel): burden and technical confounders; class/size/structure spectrum and hotspots; frequency spectrum, novelty and functional constraint.
4. Phase 3: figures, manuscript section, docs, PR.

## Environment

`envs/cxsv-population.yaml`; exact build `envs/cxsv-population.explicit.txt`
(freya: `~/miniforge3/envs/cxsv-population`). The pipeline env
`cxsv-pipeline` is frozen and is not modified.

## Outputs

NAS `/mnt/sargasso1/CxSV/population/part_a/`, Drive mirror
`CxSV-v2/population/part_a/` (with MD5SUMS).

## Decisions

(recorded as they are made)
