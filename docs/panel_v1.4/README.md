# panel-v1.4: one genome per individual, library-QC-flagged genomes removed

Status: membership defined and build tooling added (this file, sections 1-4). The build
record, the comparison with panel-v1.3 and the healthy calibration follow in sections 5-8
once the release is built. **Not tagged, not finalized, no deployment switch**: the PI
approves tags and patient switches. Patients stay on `cxsv-bundle-20261113-718df799a826`
(panel-v1.3).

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
  description only).

Their downstream rules follow. The non-member sample directories of panel-v1.3 are not
linked into the new tree (`link_upstream.py --exclude`).
