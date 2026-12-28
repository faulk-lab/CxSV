# panel-v1.4: one genome per individual, library-QC-flagged genomes removed

> **Update 2026-12-27:** the current patient bundle is **`cxsv-bundle-20261227-2377ab6be9d3`** (section 12): the same
> release and scores, with two text corrections in the clinician report (sections 11 and 12).

Status (2026-12-15): **tagged `panel-v1.4`, release finalized, patients switched** (section 9).
Release `cxsv-panel-20261213-aa64baf08272` built and VERIFIED (section 5), compared with
panel-v1.3 (section 6), healthy calibration 0.1705 Tier 1 per genome (section 7), first bundle
`cxsv-bundle-20261214-39988f364cd3` (section 8; superseded by `cxsv-bundle-20261214-1d7222b69ccd`
and deleted 2026-12-15; 1d7222b69ccd was deleted the same day after the switch). With PI approval (2026-12-15) the annotated tag `panel-v1.4` was put on
main cbe4ac1, the release was finalized, and the patient bundle
**`cxsv-bundle-20261215-cbe4ac1ec748`** was built from the tag, validated and deployed. Rollback:
`cxsv-bundle-20261113-718df799a826` (panel-v1.3).

PI decision 2026-12-13 (comments on manuscript draft 0.5): rebuild the background panel
first, with one genome per individual (the highest-depth run) and library-QC-flagged
genomes removed entirely; state the flag criteria in Methods.

## 1. Membership rule

Applied to the 1,619 verified libraries of panel-v1.3 (1,582 individuals; 35 individuals
with more than one library, 37 extra libraries), in this order:

1. **Select one library per individual**: the highest registry `coverage_x`; ties go to
   the platform priority PacBio HiFi > ONT LRSC R10 > ONT LRSC R9 > ONT 1kGP-1019, then
   to the library id. Individual ids are normalized (`GM#####` = `NA#####`). This is the
   population module's rule (config/population.yaml `individuals`), run through the
   same function (`analysis/population/lib/ids.select_libraries`).
2. **Drop every selected library that is library-QC flagged**
   (`calibration/library_qc/flagged_v1.1.tsv`, 24 libraries, matched on cohort +
   sample-sheet `sample_id`; all 24 match). The individual leaves the panel; another
   library of the same individual is **not** promoted.

Selecting first and then filtering drops NA20847 entirely: its selected LRSC R10 library
(38.07x) is flagged, and its unflagged ONT 1kGP-1019 library (18.45x) is not used.
Filtering first would give 1,561 genomes and keep NA20847.

| | libraries |
|---|---:|
| panel-v1.3 libraries | 1,619 |
| not selected (another library of the individual has higher coverage) | 37 |
| selected but library-QC flagged (individual removed) | 22 |
| **panel-v1.4 members** | **1,560** (1,560 individuals) |

The two flagged libraries that are not selected are duplicates whose individual stays in
the panel through its other, unflagged library (HG01879 and NA19238, both ONT 1kGP-1019
libraries). Members by copy-number / library-QC stratum: ONT 1kGP-1019 987, ONT LRSC R10
229, ONT LRSC R9 211, PacBio HiFi 133.

**Set equality with the population module.** The member set is identical to the
population module's analysis set (`/mnt/sargasso1/CxSV/population/part_a/inventory/
libraries.tsv`, `selected` and not `library_qc_flag`: 1,560 genomes; 0 only-in-members,
0 only-in-population). The strata and the `selected` column agree for all 1,619
libraries.

Files:

- [`config/panel_v1.4_members.tsv`](../../config/panel_v1.4_members.tsv): the 1,560
  members (cohort, sample_id, individual_id, platform, stratum, coverage_x,
  n_libraries_of_individual).
- [`library_status.tsv`](library_status.tsv): all 1,619 libraries with their fate
  (`member`, `not_selected`, `selected_flagged`).
- Generating script: [`scripts/select_panel_members.py`](../../scripts/select_panel_members.py)
  (unit tests `tests/unit/test_select_panel_members.py`).

```bash
# freya, repository root; env ~/miniforge3/envs/cxsv-population
R=/mnt/sargasso1/CxSV/datasets/registry
python scripts/select_panel_members.py --sheets-dir $R/sample_sheets \
    --flags calibration/library_qc/flagged_v1.1.tsv \
    --strata calibration/cn_linkage/panel_strata_v1.tsv \
    --members-out config/panel_v1.4_members.tsv \
    --status-out docs/panel_v1.4/library_status.tsv \
    --sheets-out /mnt/sargasso1/CxSV/build/panel-v1.4/config/sample_sheets \
    --registry $R/sample_registry.tsv \
    --population-libraries /mnt/sargasso1/CxSV/population/part_a/inventory/libraries.tsv
# libraries 1619; individuals 1582; multi-library individuals 35
# flagged libraries 24 (selected 22)
# status: member 1560, not_selected 37, selected_flagged 22
# registry check: OK; population module set: 1560 genomes; equal to members: True
```

The registry check confirms that every sample-sheet row is a `verified` row of
`sample_registry.tsv` with the same `coverage_x`.

## 2. Library-QC flag criteria (docs/LIBRARY_QC.md)

- Two call-level metrics per library, from the merged three-caller call set
  (`merged_sv.vcf`), i.e. upstream of CxSV discovery and scoring: SVIM-only
  (`SUPP_VEC` 010) BND/TRA records per Gb, and SVIM-only records of any type per Gb.
  Gb = coverage estimated from 20 fixed 1-Mb windows of unique autosomal sequence
  (`config/library_qc_windows.hs1.bed`) x the length of chr1-22 + chrX.
- Per calibration group (platform stratum) and metric: coverage-adjusted robust
  z = (log10(m + 0.001) - (a + b log10(coverage)) - r0) / mad, with a, b a Theil-Sen
  fit over the group's panel genomes and r0, mad the median and 1.4826 x MAD of the
  residuals (`calibration/library_qc/calibrate.py`, `config/library_qc.yaml`).
- **Flag when either z > 6.** Read-level supplementary-alignment fractions are reported
  but are not part of the flag. 24 of 1,619 libraries (1.5%) were flagged
  (`flagged_v1.1.tsv`): 4 ONT 1kGP-1019, 12 ONT LRSC R10, 8 ONT LRSC R9.

## 3. Methods paragraph (manuscript)

> **Background panel composition.** The background panel was built from 1,619 verified
> long-read libraries of 1,582 individuals from the 1000 Genomes Project; 35 individuals
> had been sequenced more than once (37 additional libraries). To count each person once,
> we kept one library per individual, the library with the highest sequencing depth
> (ties broken by platform: PacBio HiFi, then ONT R10.4.1, ONT R9.4.1 and ONT 1kGP
> libraries). We then removed every selected library that failed library quality control,
> without substituting another library of the same individual. A library was flagged as
> chimeric or noisy when, within its platform group, either of two call-level metrics
> exceeded a coverage-adjusted robust z-score of 6: SVIM-only breakend/translocation
> records per Gb of sequence, or SVIM-only records of any type per Gb. Both metrics are
> computed from the merged three-caller call set before complex SV discovery and scoring.
> For each metric and platform group, log10 of the rate was regressed on log10 of the
> library's coverage (estimated from 20 fixed 1-Mb windows of unique autosomal sequence)
> with a Theil-Sen fit over the group's panel genomes, and z is the residual minus the
> median residual, divided by 1.4826 times the median absolute deviation. Twenty-four
> libraries (1.5%) were flagged; 22 of them were the selected library of their
> individual, and these 22 individuals were removed. The final panel comprises 1,560
> genomes from 1,560 individuals (987 ONT 1kGP, 229 ONT R10.4.1, 211 ONT R9.4.1 and 133
> PacBio HiFi), the same set used for the population analyses. Per-sample SV calls,
> callability masks and binned read depth were reused unchanged from the previous
> release; every step that pools samples (the copy-number panel of normals and the
> per-sample copy-number segmentation and linkage that depend on it, junction-site
> clustering and carrier counts, callability tables, Sniffles2 population genotyping and
> the release manifest) was recomputed on the 1,560 genomes.

## 4. How the build takes the member list

The panel workflow builds from the cohort sample sheets named in its config
(`panel_cohorts.<cohort>.samples`, `workflow/rules/common.smk` -> `KEYS`). panel-v1.4
uses member-restricted copies of the registry sheets (`select_panel_members.py
--sheets-out`, every column and the row order kept), named in the build's
`aggregate.yaml` by `make_aggregate_yaml.py --sample-sheets-dir`. No workflow code
changes, so the calling fingerprint is unchanged (`aa64baf08272`, panel-v1.3's):
the fingerprint covers calling code, parameters, reference and tool versions, not
the sample list. `cn_params.pon_exclude` still lists the 24 flagged libraries
(fingerprinted); none of them is a member any more, so the list has no effect.

The downstream-only rebuild (`scripts/panel_build/rebuild_downstream.sh`, docs/PANEL_BUILD.md)
holds the callers, filters, merge, callability masks and depth. A membership change
also changes outputs that pool held per-sample files, which no dry run plans, so
`CXSV_REBUILD_FORCERUN` (new, build tooling, not fingerprinted) forces them and takes
them off the held list:

- `panel_callability_masks`: the release `callability/` directory and `samples.tsv`;
- `panel_sniffles_population`: Sniffles2 population mode over the members' `.snf` files;
- `cohort_population_vcf`, `cohort_consensus_vcf`: the cohort SURVIVOR merges (QC
  description only);
- `plot_breakpoint_resolution`: a cohort QC plot over the held per-sample caller VCFs.

Their downstream rules follow. The non-member sample directories of panel-v1.3 are not
linked into the new tree (`link_upstream.py --exclude`).

## 5. Release build (2026-12-13/14, freya)

| | |
|---|---|
| build root | `/mnt/sargasso1/CxSV/build/panel-v1.4` (panel-v1.3 untouched) |
| source | main `39988f364cd3bd4e29ba56511e021aeb23a660f8` (PR #66; git archive, `code/COMMIT`; release.json `source.dirty` false) |
| release | **`cxsv-panel-20261213-aa64baf08272`**, `results/panel/release`, **VERIFIED**: 1,581 files, 2,343,759,149 bytes |
| release_manifest.tsv sha256 | `6f3558f60f2153ecf64c22781a2d099b4c025ef400680307a42b7ed29aebff7f` |
| calling fingerprint | `aa64baf08272fc45a730a54ac19e706cf804abbe8d884199e5d97dc0dac60533` = panel-v1.3 (code digest `fa204bc02219…`) |
| image | `cxsv-pipeline:ba820f7b2bd3`, SIF `9f4e049fe5c5…` (the panel-v1.3 build image, `bundles/_images/img-ba820f7b2bd3`) |
| reused (hard links) | 55,000 files (1,120.9 GB) from panel-v1.3; `link_upstream.py --verify`: 0 changed |
| depth | copied from `build/cn_depth_v1` and sha256-checked (`cn_depth.sh` precomputed mode; no alignment was read) |
| guards | tree snapshots of panel-v1.3 (sha256 of its release) and `cn_depth_v1` before and after: **0 differences** |
| status | **not tagged, not finalized**; no deployment change |

Generating code: [`calibration/panel_v14/build_v14.sh`](../../calibration/panel_v14/build_v14.sh)
(stages `prep`, `plan`, `link`, `dry`, `run`, `resume`, `plots`, `sniffles`); every command
is in `provenance/rebuild_commands.log`, timings in `provenance/rebuild_timing.txt`, memory
events in `provenance/memory_watchdog.log`, checkpoint in `provenance/STATUS.md`.

Run history. The first prep/plan used the PR head a33164a and was redone from the merge
commit (identical tree; superseded files in `provenance/superseded_prep_a33164a/`). The dry
run planned 17,209 jobs. Run 1: three cohort-plot R jobs reached about 107 GB together and
were killed by hand; then the Snakemake process hung 25 min in a CIFS wait and was killed at
step 1,620. The nine cohort plots were then made one at a time (`plots` stage), and
`--resume` ran the other per-sample and aggregate jobs, except Sniffles2 population mode,
which was killed when MemAvailable fell to 2 GB. Alone it was OOM-killed at 10 threads and
finished at 6 threads (4,084 s, the panel-v1.0 setting). The final `--resume` (2,510 s) built
and verified the release.

## 6. panel-v1.3 vs panel-v1.4

Generating code: [`calibration/panel_v14/compare_panels_v14.py`](../../calibration/panel_v14/compare_panels_v14.py)
(full table [`panel_deltas.md`](panel_deltas.md); also `pon_strata.tsv`,
`site_carrier_bins.tsv`, `af_shift_hist.tsv`).

| | panel-v1.3 | panel-v1.4 | delta |
|---|---:|---:|---:|
| libraries / individuals | 1,619 / 1,582 | 1,560 / 1,560 | −59 / −22 |
| individuals with > 1 library | 35 | 0 | −35 |
| per-genome CxSV calls | 1,733,865 | 1,661,579 | −72,286 |
| junction sites | 1,304,862 | 1,108,373 | −196,489 |
| sites seen in one individual | 656,926 (50.3%) | 480,952 (43.4%) | −175,974 |
| sites with ≥ 10 carrier individuals | 264,661 | 259,011 | −5,650 |
| v1.3 sites carried only by removed genomes | 170,246 | – | expected loss |
| matched sites (same key) with carriers = v1.3 carriers among members | 904,933 of 964,301 | | fewer 56,195, more 3,173 |
| matched sites: abs(AF shift) > 0.001 / > 0.01; max | | 27,455 / 379; 0.204 | |
| matched sites crossing AF 1% (up / down); 5% | | 52 / 1,426; 128 / 254 | |
| panel CxSV loci (merged intervals) | 11,899 | 10,099 | −1,800 |
| CN PoN members (1019 / R10 / R9 / PacBio) | 1,013 / 235 / 212 / 135 | 987 / 229 / 211 / 133 | −26 / −6 / −1 / −2 |
| libraries excluded from chrX/chrY public counting (sex-discordant) | 4 | 0 | −4 |
| panel CN segments | 37,562 | 35,385 | −2,177 (members: 35,299 on v1.3) |
| Sniffles2 population sites | 1,019,647 | 998,618 | −21,029 |
| release files | 1,640 | 1,581 | −59 (masks) |

Sites are re-clustered in panel-v1.4, so 170,315 v1.3 sites that still have member carriers
moved to a new key and 144,072 v1.4 keys are new. "Fewer carriers than expected" at a
matched site means a removed duplicate library had contributed the carrier's junction there
(the selected library lacks it) or re-clustering split the site.

**Panel status of the members' own loci (LOFO), v1.3 → v1.4** (1,661,569 / 1,661,447 loci;
`status_transitions.tsv`): 1,655,323 keep their status; public → shared_junctions 5,074,
public → private 18, shared_junctions → public 952, shared_junctions → private 37,
private → private 2,956; 165 locus ids exist only in v1.3 and 43 only in v1.4 (the per-sample
discovery was re-run against the new copy-number PoN, so copy-number-linked loci can change). Of the loci that are Tier 1 in either release, 2 moved
public → shared_junctions; all other Tier 1 loci kept their status.

## 7. Healthy calibration on panel-v1.4 (each genome scored with its own family left out)

Same procedure as panel-v1.3: `calibration/oversized_clusters/panel_rates.sh` (locus
callability, LOFO panel statuses, depth/catalogue inputs, library QC, deployed scorer with
the population ceiling, conservative mode and the depth-noise gate), driven by
[`calibration/panel_v14/lofo_v14.sh`](../../calibration/panel_v14/lofo_v14.sh) on freya
(12 parallel, 4,293 s), with `LOCUS_CALLABILITY_EXTRA=--skip-individuals-without-mask`
(the item-10 families table still lists the 22 removed individuals, who have no panel-v1.4
mask). Depth rows of unchanged loci were reused from the panel-v1.3 run; per-genome
library-QC tables were copied from the panel-v1.2 pass (conservative mode demoted no locus). Scorer: main
39988f3 (the panel-v1.3 numbers were scored at 1c9c80d, before the non-reference-contig
quarantine; none of the v1.3 Tier 1 loci touches a non-reference contig). Outputs:
`/mnt/sargasso1/CxSV/calibration/panel_v14/lofo/persample/*/*/scores_LOFO.tsv`.

Table: [`calibration_v13_v14.md`](calibration_v13_v14.md), made by
[`calibration/panel_v14/lofo_collect_v14.py`](../../calibration/panel_v14/lofo_collect_v14.py)
(per genome `lofo_v14_per_genome.tsv`, strata `lofo_v14_strata.tsv`, Tier 1 loci
`lofo_v14_tier1_loci.tsv`, changes `lofo_v14_tier1_changes.tsv`). The middle column scores the
same 1,560 genomes against panel-v1.3; it separates the effect of removing the flagged and
duplicate genomes from the genomes scored (composition) from the effect of the smaller
background (panel). The collector reproduces every panel-v1.3 number of manuscript draft 0.5
exactly from the same score files.

| quantity | v1.3 (1,619; draft 0.5) | v1.3, members only | **v1.4 (1,560)** |
|---|---|---|---|
| Tier 1 loci per genome | 0.2075 | 0.1686 | **0.1705** |
| genomes with no Tier 1 | 1,376 (85.0%) | 1,332 (85.4%) | 1,331 (85.3%) |
| Tier 1 loci (private / shared / public) | 336 (157 / 179 / 0) | 263 (126 / 137 / 0) | 266 (126 / 140 / 0) |
| platform: ONT 1kGP / LRSC R10 / LRSC R9 / PacBio | 0.2124 / 0.2551 / 0.1682 / 0.1481 | 0.1631 / 0.2096 / 0.1659 / 0.1429 | 0.1641 / 0.2140 / 0.1659 / 0.1504 |
| platform range | 0.148–0.255 | 0.143–0.210 | 0.150–0.214 |
| sex call male / female (ambiguous) | 0.2327 / 0.1811 (0.2778, n 18) | 0.1789 / 0.1559 (0.2778) | 0.1828 / 0.1559 (0.2778) |
| coverage <5 / 5–10 / 10–20 / 20–30 / ≥30x | 0.0435 / 0.0909 / 0.1508 / 0.2877 / 0.2436 | 0.0476 / 0.0952 / 0.1380 / 0.1951 / 0.1983 | 0.0476 / 0.0952 / 0.1380 / 0.1986 / 0.2017 |
| library-QC PASS genomes | 0.1687 (n 1,595) | 0.1686 (n 1,560) | 0.1705 (n 1,560) |
| library-QC FLAG genomes | 2.7917 (n 24; 112 demoted, 67 kept) | N/A | N/A (none in the panel) |
| chrX Tier 1 per genome | 0.0185 | 0.0135 | 0.0141 |
| copy-number-track Tier 1 loci | 31 (gain 14, DUP-TRP 8, loss 5, nested 4) | 23 (11, 7, 3, 2) | 23 (11, 7, 3, 2) |
| depth-noise gate: libraries flagged; loci demoted | 32 (ONT 1kGP 22, PacBio 10); 0 | 31 (21, 10); 0 | 31 (21, 10); 0 |
| LRSC R10: Tier 2 per genome; genomes with any Tier 1 | 4.5830; 19.0% | 3.7162; 19.2% | 3.7205; 19.2% |

Reading. Almost all of the drop from 0.2075 to 0.1705 is composition: the 24 flagged
libraries carried 67 of the 336 Tier 1 loci and the duplicate libraries another 6. On the same
1,560 genomes, the smaller background raises the rate by 0.0019 (263 → 266 Tier 1): no Tier 1
locus was lost and 3 were gained, each because the only other panel carrier of a junction
was a removed genome (HG04019 chr17 Nested_SV and HG01579 chr11 Chromothripsis_like,
public → shared_junctions; NA19747 chrX BND_cluster, privacy points +1.00 with status
unchanged). The HG01579 locus (chr11:1,467,459-1,516,071) lies in the *BRSK2* region that was
capped at Tier 2 as public in test genome BOC_2057; re-scoring the test genomes on panel-v1.4
should check that locus. No public locus reaches Tier 1; the one public locus with Tier 1
points is still capped. The depth-noise thresholds (`config/scoring.yaml`, derived from the
1,619 panel-v1.3 libraries) were not re-derived; the members' sigma, recomputed against the
panel-v1.4 PoN, flag 31 libraries (ONT 1kGP 21, PacBio 10), the same count the members had on panel-v1.3.

Commands (freya):

```bash
LOCUS_CALLABILITY_EXTRA=--skip-individuals-without-mask bash calibration/panel_v14/lofo_v14.sh 12
conda activate cxsv-population
python calibration/panel_v14/lofo_collect_v14.py \
    --v13 /mnt/sargasso1/CxSV/calibration/panel_v13/lofo/persample \
    --v14 /mnt/sargasso1/CxSV/calibration/panel_v14/lofo/persample \
    --v13-per-genome /mnt/sargasso1/CxSV/calibration/panel_v13/deliverables/lofo_v13_per_genome.tsv \
    --status /mnt/sargasso1/CxSV/build/panel-v1.4/config/library_status.tsv \
    --v14-pon-members /mnt/sargasso1/CxSV/build/panel-v1.4/results/panel/release/cn/pon/pon_members.tsv \
    --v14-samples /mnt/sargasso1/CxSV/build/panel-v1.4/results/panel/samples \
    --scoring /mnt/sargasso1/CxSV/build/panel-v1.4/code/config/scoring.yaml \
    --out /mnt/sargasso1/CxSV/calibration/panel_v14/collect
python calibration/panel_v14/compare_panels_v14.py \
    --v13 /mnt/sargasso1/CxSV/build/panel-v1.3/results/panel/release \
    --v14 /mnt/sargasso1/CxSV/build/panel-v1.4/results/panel/release \
    --status /mnt/sargasso1/CxSV/build/panel-v1.4/config/library_status.tsv \
    --out /mnt/sargasso1/CxSV/calibration/panel_v14/compare
```

## 8. Bundle and offline validation (not deployed; bundle deleted)

> **Deleted 2026-12-15.** This bundle was superseded by `cxsv-bundle-20261214-1d7222b69ccd` (main 1d7222b,
> gene-dosage run fix, PR #69; validated 20/20) and deleted with PI approval. Its provenance (README,
> MANIFEST.sha256, bundle.env, bundle.json, size) is in `/mnt/sargasso1/CxSV/build/panel-v1.4/provenance/deleted_bundle_20261214-39988f364cd3/`;
> its validation records stay in `/mnt/sargasso1/CxSV/build/panel-v1.4/validation/`. The table below is the record.

| | |
|---|---|
| bundle | `cxsv-bundle-20261214-39988f364cd3` (untagged; **deleted 2026-12-15**, provenance in `build/panel-v1.4/provenance/deleted_bundle_20261214-39988f364cd3/`) |
| built from | main `39988f3` (`scripts/make_bundle.sh bundle --commit 39988f3… --release build/panel-v1.4/results/panel/release`; 518 s) |
| image | `cxsv-pipeline:ddfe0617e229` reused (image key = Dockerfile + conda lock + pip lock, unchanged since panel-v1.3), SIF `b1aed2bb…` |
| panel release | `cxsv-panel-20261213-aa64baf08272` (manifest `6f3558f6…`), lit-v1.0 |
| files / size | 2,332 files in MANIFEST.sha256, 10,480,512,878 bytes; `run_cxsv.sh verify-bundle`: all verified |
| MANIFEST.sha256 sha256 | `7f581f9db87bac97373f9eeaf3df10a9ebe380f25da8b50154c4f979a47f2c24` |

`CORES=16 STANDIN_RUN=standin_HG01868 bash tests/lab/validate_bundle.sh BUNDLE WORKDIR STANDIN_DIR`
on freya (stand-in HG01868 copied to freya scratch, sha256 checked; 9,630 s, run alongside the
healthy calibration): **failures 0**, every check PASS. Records:
`/mnt/sargasso1/CxSV/build/panel-v1.4/validation/` (`validation.log`, `standin.tsv`, HG01868
scores, quarantine table and clinician report, `bundle.json`, `bundle.env`, MD5SUMS.txt).

| check | result |
|---|---|
| 1 bundle integrity | PASS (36 s) |
| 2 release integrity | PASS |
| 3 network off (Singularity, Docker, both controls) | PASS |
| 4 offline Singularity run | PASS (3,915 s) |
| 5 offline Docker run | PASS (2,634 s) |
| 6 run outside the bundle (repo + conda) | PASS (2,602 s) |
| 7 records identical (4 vs 6, 5 vs 6) | PASS: 87 files, 79 identical, 4 after path normalization, 4 run-record, 0 unexpected |
| 8 tampered release refused (byte, extra file) | PASS |
| 9 literature set shipped (lit-v1.0) | PASS |
| 10 locus ids well-formed; quarantine table | PASS (2,155 ids, 0 malformed; 0 quarantined) |

**HG01868 on panel-v1.4: 0 Tier 1, 4 Tier 2, 26 Tier 3, 1,047 Benign_likely**, the same tier
counts as on panel-v1.3 (bundle 9a10f01e67a7). The release check record shows fingerprint
`aa64baf08272` for run and panel (compatible).

At the time (2026-12-14) patients stayed on `cxsv-bundle-20261113-718df799a826` (rollback
84d380e08cc4). The tag, the finalized release and the patient switch followed on 2026-12-15
(section 9).

## 9. Tag, finalized release, tagged bundle and patient switch (2026-12-15)

PI approval 2026-12-15: tag panel-v1.4 and switch patients to the panel-v1.4 bundle with the
gene-dosage fix. The procedure is the one used for panel-v1.3 ([panel_v1.3/README.md](../panel_v1.3/README.md)
section 6). Scripts: [calibration/panel_v14_tag/](../../calibration/panel_v14_tag/README.md); run record
`/mnt/sargasso1/CxSV/patient_test_runs/panel_v14_tag_20261215/` (README, MD5SUMS).

**Tag commit.** The patient bundle must carry the current report code, so the tag is on main
`cbe4ac1` (PR #72 merge). It descends from the release source `39988f3`. The 17 calling-code files
(`cxsv_fingerprint.CALLING_CODE`) and `config/calling.yaml` are identical between the two (18 paths).
Between the validated bundle commit `1d7222b` and `cbe4ac1` the code changes are text only: the
Skein name in the score-report and clinician-report titles and the PDF author (PR #71), plus comments
in `scripts/run_pipeline.sh`. The container inputs (Dockerfile, conda and pip locks) are unchanged.

**Tag (PI).** Annotated tag `panel-v1.4`, object `308b674128213a3cda26ed9e6b417071c3a78256`, on
`cbe4ac1ec7484b3d560533d27f1632d913c3d8af` (tagger Chris Faulk). The message records the release id,
source commit 39988f3, the calling fingerprint, the descendant relation and the PI approval of
2026-12-15 (`calibration/panel_v14_tag/tag_message.txt`).

**Finalize.** `write_release_metadata.py --finalise … --git-tag panel-v1.4 --allow-descendant-tag`.
`source.commit` stays 39988f3; `source.git_tag_commit` cbe4ac1 and `source.git_tag_relation` are
recorded; `finalised_utc` 2026-12-15T18:40:58Z. Only the `release.json` row of the manifest changed:
manifest sha256 `6f3558f6…` → `7ca28089ba13929f7a1ae1891cdcb50c8959d797fd9e0838f2634602e31dfb92`;
`release.json` sha256 `7168cdf6921017d7ec4548f5c88032a272e01ce254f1243cb004031f89eea024`; 1,581 files
VERIFIED (`provenance/verify_panel_release_final.txt`). Pre-finalize copies:
`build/panel-v1.4/provenance/pre_finalise/`.

**Tagged bundle.** `make_bundle.sh bundle --commit panel-v1.4` from a freya clone at the tag (93 s).

| | |
|---|---|
| bundle | `/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261215-cbe4ac1ec748` |
| size | 10,482,663,985 bytes; 2,381 files in `MANIFEST.sha256` (sha256 `036ca8f230e4b2b16c34b1b10d8012b06b3a07c47902187fc231776f6b4c09f5`) |
| image | `cxsv-pipeline:ddfe0617e229` reused, SIF `b1aed2bb…` |
| `bundle.json` | `source.git_tag` `panel-v1.4` (object `308b6741…`); `panel_release.git_tag` `panel-v1.4`, `finalised_utc` 2026-12-15T18:40:58Z, `release_manifest_sha256` `7ca28089…`, `release_json_sha256` `7168cdf6…` |
| checks | `run_cxsv.sh verify-bundle`: all 2,381 files verified; `verify-release`: VERIFIED; the embedded `release.json` and `release_manifest.tsv` are byte-identical to the finalized release |
| vs the validated untagged bundle `1d7222b69ccd` (deleted 2026-12-15) | 2,345 of 2,370 shared manifest rows identical, 11 files new (repository files added by PRs #70-#72). The 25 differing rows are `bundle.json`, `bundle.env` and `README.md` (bundle id, tag fields), the embedded `release.json` and `release_manifest.tsv` (finalized), `source/` (archive and git bundle of the new commit), the `__pycache__` bytecode file (ROADMAP item 19 note) and 17 `repo/` files changed between 1d7222b and cbe4ac1 (docs, records, the Skein strings). The image, reference, resources, catalogues, literature set and every other release file are byte-identical. |

**Validation** (`validate_bundle.sh`, CORES=16, STANDIN_RUN=standin_HG01868, stand-in copied to
freya scratch and checked against its `.sha256`; 9,516 s, run alongside the positive control):
**20 PASS, 0 FAIL**. Records: `/mnt/sargasso1/CxSV/build/panel-v1.4/validation_cxsv-bundle-20261215-cbe4ac1ec748/`.

| check | result |
|---|---|
| 1 bundle integrity | PASS (197 s) |
| 2 release integrity | PASS |
| 3 network off (Singularity, Docker, both controls) | PASS (4) |
| 4 offline Singularity run | PASS (3,236 s) |
| 5 offline Docker run | PASS (3,021 s) |
| 6 run outside the bundle (repo + conda) | PASS (2,679 s) |
| 7 records identical (4 vs 6, 5 vs 6) | PASS: 87 files, 79 identical, 4 after path normalization, 4 run-record, 0 unexpected |
| 8 tampered release refused (byte, extra file) | PASS (2) |
| 9 literature set shipped (lit-v1.0) | PASS (3) |
| 10 locus ids well-formed; quarantine table | PASS (2,155 ids in each run, 0 malformed; 0 quarantined) |

**Post-tag checks against the untagged bundle `1d7222b69ccd`** (`compare_post_tag.py`):

| run | result |
|---|---|
| HG01868 (stand-in) | `cxsv_scores.tsv` byte-identical in all three runs and to the 1d7222b run: **0 Tier 1 / 4 Tier 2 / 26 Tier 3 / 1,047 Benign_likely**; `quarantined_loci.tsv` identical. The clinician report differs only in the title (Skein) and the bundle id / code commit; 2 pages. |
| HG00318 positive control, whole genome (12 cores, 7,561 s; `PC_INDIVIDUAL=HG00318`, `PANEL_EXCLUDE=HG00318`, E13 + L01-L04 re-spliced) | `cxsv_scores.tsv` byte-identical: 1,234 loci, **17 / 11 / 25 / 1,181**, 0 loci with a changed score or tier; L01 *PLP1* **1.72, Tier 1**; 87/87 junctions exact; `score.txt`, `score.events.tsv`, `score.junctions.tsv`, `score.offtarget.tsv`, `junctions.tsv`, `cxsv_panel_status.tsv`, `cn/segments.tsv`, `cn/cn_loci.tsv`, `cn/stats.json`, `cxsv_score_features.tsv` and `recon_vs_truth.tsv`/`.json` identical. 116 of 152 shared files are byte-identical. Of the other 36, the caller and CxSV VCF bodies are identical (headers differ in date and command line), logs and run records differ in dates, paths and the finalized manifest sha256, the score report differs in the Skein title and the manifest sha256, the PDFs (plots, reports) carry their creation date, and the clinician report also shows the Skein title and the bundle id. One line of `pos_control.tier1_reconstruction.tsv` lists a junction's type labels in a different order ("INV/DUP" vs "DUP/INV"): `_type_note` in `workflow/lib/cxsv_recon.py` joins a Python set, so the order follows string-hash randomization (text only; follow-up: `sorted()`). |

**Patient switch.** The current patient configuration is now:

| | |
|---|---|
| bundle | `/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261215-cbe4ac1ec748` (tag `panel-v1.4`, commit cbe4ac1) |
| panel release | `cxsv-panel-20261213-aa64baf08272` (panel-v1.4, finalized), embedded in the bundle |
| replaces | `cxsv-bundle-20261113-718df799a826` (panel-v1.3), kept as the rollback |
| new for patients | panel-v1.4 (1,560 genomes, one per individual, library-QC-flagged genomes removed); gene dosage over runs of adjacent copy-number segments (SCORING.md 6h); reconstruction panels and long-list fixes (PRs #57, #59, #60); `panel_exclude_individuals` (empty for patients); Skein report titles |

Patient-run instructions are unchanged (RELEASE_AND_BUNDLE.md section 5): `run_cxsv.sh verify-bundle`,
`run_cxsv.sh verify-release`, then `run_cxsv.sh patient …`; read the sex call and the quarantine line in
the report.

**Deposit copy refreshed.** `/mnt/sargasso1/CxSV/deposits/CxSV_background-panel-v1.4_cxsv-panel-20261213-aa64baf08272/data/`
now holds the finalized `release.json` and `release_manifest.tsv`. Its MD5SUMS was regenerated from the
finalized release (1,582 files; only those two lines changed), `md5sum -c` passes, the copy verifies
against the finalized manifest, and the README states the tag, the tag commit and the finalization.

Bundles on the NAS at the switch. **Update 2026-12-15 17:09 CST:** with PI approval the three superseded
bundles were deleted; their bundle.json, MANIFEST.sha256, bundle.env, README, size and DELETED.txt are in
`/mnt/sargasso1/CxSV/build/panel-v1.4/provenance/deleted_bundle_20261214-1d7222b69ccd/`, `/mnt/sargasso1/CxSV/build/panel-v1.3/provenance/deleted_bundle_20261212-9a10f01e67a7/` and `/mnt/sargasso1/CxSV/build/panel-v1.2-r2/provenance/deleted_bundle_20261109-84d380e08cc4/`.
The NAS now holds only the patient bundle (2,381/2,381 files verified) and the rollback (2,302/2,302).

| bundle | role | bytes |
|---|---|---|
| cxsv-bundle-20261215-cbe4ac1ec748 | patient bundle 2026-12-15 to 2026-12-26 (tag panel-v1.4); kept | 10,482,663,985 |
| cxsv-bundle-20261113-718df799a826 | rollback (tag panel-v1.3) | 10,600,573,455 |
| cxsv-bundle-20261214-1d7222b69ccd | superseded: validated untagged panel-v1.4 bundle (gene-dosage fix); **deleted 2026-12-15** | 10,481,901,457 |
| cxsv-bundle-20261212-9a10f01e67a7 | superseded: report-only panel-v1.3 bundle, never deployed (ROADMAP item 20); **deleted 2026-12-15** | 10,601,783,819 |
| cxsv-bundle-20261109-84d380e08cc4 | superseded: former rollback (tag panel-v1.2); **deleted 2026-12-15** | 10,577,419,887 |

## 10. Literature test A on panel-v1.4 (2026-12-15)

Re-run with the PI's approval through bundle `cxsv-bundle-20261214-1d7222b69ccd` (deleted 2026-12-15 after the run; results, attribution and per-event
explanations: [docs/literature_v14](../literature_v14/README.md)). Junction track 8/63 called, 7 Tier 1 (unchanged);
both tracks 39/63, 35 Tier 1 (v1.3: 40, 34); DUP-TRP/INV-DUP 26/26, 24 Tier 1 (v1.3: 23). The simulation grid was not
re-run.
The scoring and classification code of this bundle is identical to that of the tagged patient bundle
`cxsv-bundle-20261215-cbe4ac1ec748` (section 9; digest b4bf0fa32daa vs a74b4c1de310, differing only in the
score-report title line), so these results hold for the tagged bundle.

## 11. Patient bundle rebuilt with the report fix (2026-12-26)

**Why.** The feature table of the clinician report had "1,582" (the panel-v1.3 size) typed into its text, while the
header and the locus rows printed the run's own 1,560. PR #76 (merge 3150ca0) fills the number from the run's
`Panel_Individuals` and adds a unit test. Calls, scores and tiers do not change.

| | |
|---|---|
| bundle | `/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261226-3150ca03144d` |
| commit | main 3150ca03144d184c7f661efd1b13b98b834a73b7 (untagged; the tag `panel-v1.4` stays on cbe4ac1) |
| release | `cxsv-panel-20261213-aa64baf08272`, finalized, manifest `7ca28089…` (unchanged) |
| image | `cxsv-pipeline:ddfe0617e229` reused, SIF `b1aed2bb…` |
| size | 10,483,303,808 bytes; 2,407 files in `MANIFEST.sha256` (sha256 `0105e2c5276b40b88688890cd99fcda273b41559b53e23234d91fb5c6cf75707`) |
| vs `cxsv-bundle-20261215-cbe4ac1ec748` | pipeline files changed: `config/clinician_report.yaml` and `workflow/scripts/clinician_report.py`; the rest is docs, records, tests, `source/` and bundle identity files. Calling code and `config/calling.yaml` identical |
| validation | `validate_bundle.sh`, stand-in HG01868, CORES=16, 8,409 s: **20 PASS, 0 FAIL**; `cxsv_scores.tsv` of all three runs byte-identical to the cxsv-bundle-20261215-cbe4ac1ec748 run; the report prints 1,560 |
| records | `/mnt/sargasso1/CxSV/build/panel-v1.4/validation_cxsv-bundle-20261226-3150ca03144d/` |

The whole-genome positive control was not re-run: no calling, classification or scoring file changed.

**Reports re-rendered.** The panel-v1.4 clinician reports of the nine children and four breast cancer cell lines were
rendered again from their existing run outputs: `/mnt/sargasso1/CxSV/patient_test_runs/clinician_reports_v14_20261226/`
(README, script, MD5SUMS). The findings are unchanged; the reports inside the original run folders are kept as they were.

**Patients** used `cxsv-bundle-20261226-3150ca03144d` from 2026-12-26 to 2026-12-27 (PI approval 2026-12-26; now section 12). `cxsv-bundle-20261215-cbe4ac1ec748` and the
rollback `cxsv-bundle-20261113-718df799a826` are kept.

## 12. Patient bundle rebuilt with the copy-loss wording (2026-12-27)

**Why.** The reconstruction notes of the clinician report said "lost on one copy" for a deletion at copy number 0 and marked the
locus ambiguous, because one normal copy was assumed (seen at 9p21, *CDKN2A*, in MDA-MB-231). PR #78 (merge 2377ab6) says
"lost on every copy" there and adds a unit test. Calls, scores and tiers do not change.

| | |
|---|---|
| bundle | `/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261227-2377ab6be9d3` |
| commit | main 2377ab6be9d3b9d2f06d428a5dbf6c0603c3e205 (untagged; the tag `panel-v1.4` stays on cbe4ac1) |
| release, image | unchanged: `cxsv-panel-20261213-aa64baf08272` (manifest `7ca28089…`), `cxsv-pipeline:ddfe0617e229` |
| size | 10,483,310,665 bytes; `MANIFEST.sha256` sha256 `cc78d12486ae4373ae025801661b0b735487b1150628ffc3d204edae5fe8a58a` |
| vs `cxsv-bundle-20261226-3150ca03144d` | pipeline file changed: `workflow/lib/cxsv_recon.py`; the rest is docs, one test, `source/` and bundle identity files |
| validation | `validate_bundle.sh`, stand-in HG01868, CORES=12, 8,500 s: **20 PASS, 0 FAIL**; `cxsv_scores.tsv` of all three runs byte-identical to the cxsv-bundle-20261226-3150ca03144d run. A first run had 2 FAIL in check 7 only because the clinician report's UTC date changed at midnight between the runs (`run1_failed_utc_midnight/` in the records); the full validation was repeated |
| records | `/mnt/sargasso1/CxSV/build/panel-v1.4/validation_cxsv-bundle-20261227-2377ab6be9d3/` |

The whole-genome positive control was not re-run: no calling, classification or scoring file changed.

**Patients** use `cxsv-bundle-20261227-2377ab6be9d3` since 2026-12-27 (PI approval 2026-12-27). `cxsv-bundle-20261226-3150ca03144d`,
`cxsv-bundle-20261215-cbe4ac1ec748` and the rollback `cxsv-bundle-20261113-718df799a826` are kept.
