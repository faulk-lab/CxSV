# Positive control on HG00318 and nine test genomes against panel-v1.4 (2026-12-14)

> **Superseded result (2026-12-15).** These runs used the first panel-v1.4 bundle (39988f3). The
> gene-dosage fix (PR #69) changes only L01 (0.72 Tier 2 -> 1.72 Tier 1); the current numbers
> (17 Tier 1, 12 of 13 designed events at Tier 1) are in docs/POSITIVE_CONTROL.md, with the
> comparison figure `docs/figures/pc_hg00318_v14/pc_hosts_3559v13_hg00318v14fix.png` and tables
> `pc_hosts_3559v13_hg00318v14fix.*` in this folder.

Validation runs of the first panel-v1.4 bundle `cxsv-bundle-20261214-39988f364cd3` (untagged; deleted 2026-12-15,
provenance in `build/panel-v1.4/provenance/deleted_bundle_20261214-39988f364cd3/`; patients stay on 718df79).
Full records (outputs, logs, MD5SUMS) are on the NAS:

- `/mnt/sargasso1/CxSV/patient_test_runs/pos_control_HG00318_v14_20261214/`
- `/mnt/sargasso1/CxSV/patient_test_runs/test_genomes_v14_20261214/`

Scripts: `tests/lab/pos_control_full_genome.sh` and `tests/lab/pos_control_regression.sh` (new `PC_INDIVIDUAL`,
`PANEL_EXCLUDE` options), `tests/lab/rescore_downstream.sh`, `tests/lab/compare_patient_tiers.py`,
`tests/positive_control/compare_pos_control_hosts.py`, `tests/positive_control/compare_regression_hosts.py`,
`calibration/pc_hg00318_v14/` (exact commands, BOC_3559 re-intake). Tables in this folder; figure
`docs/figures/pc_hg00318_v14/pc_hosts_v13_v14.png`.

![HG00318 vs BOC_3559 positive control](../figures/pc_hg00318_v14/pc_hosts_v13_v14.png)

*Figure: (a) points of the best-scoring locus per planted event, BOC_3559 host on panel-v1.3 (open) and HG00318 host
on panel-v1.4 (filled); dashed lines are the Tier 2 (0.5) and Tier 1 (0.99) thresholds; n = 1 genome per host.
(b) per-event checks from `score_pos_control.py` (called, class, panel status, tier as expected; "-" = no
expectation). E13 is expected public only against a panel that carries the spike-in, so it fails against the real
panel on both hosts; L03 is split into many loci on both hosts.*

## Part 1. Positive control
Full-genome and ten-slice runs of the positive control rebuilt on the public 1kGP LRSC R10 genome HG00318
(release `/mnt/sargasso1/CxSV/datasets/pos_control_HG00318/`, CRAM md5 `32c6b05993ce68a5e0624577bb6e5d93`),
compared with the published BOC_3559-hosted control on panel-v1.3 (manuscript draft 0.5, `docs/panel_v1.3/README.md`).

| item | value |
|---|---|
| bundle | `cxsv-bundle-20261214-39988f364cd3`, deleted 2026-12-15 (main 39988f3; image `cxsv-pipeline:ddfe0617e229`, SIF `b1aed2bb...`) |
| panel release | `cxsv-panel-20261213-aa64baf08272` (panel-v1.4, 1,560 individuals; manifest `6f3558f6...`), VERIFIED before and after |
| calling fingerprint | `aa64baf08272...`, COMPATIBLE |
| host exclusion | `panel_exclude_individuals: [HG00318]` + sheet `individual_id HG00318` |
| node | freya (32 cores, 123 GB); patient workflow at 12 cores, network off, Singularity |
| driver | `tests/lab/pos_control_full_genome.sh` from branch `pc-hg00318-v14-runs` (adds `PC_INDIVIDUAL`, `PANEL_EXCLUDE`; MD5 looked up by CRAM basename); bundle code for every pipeline step |

### Full genome (`full_genome/`)

Add-ons spliced: E13, L01, L02, L03, L04 (re-simulated for this host). Splice: 18,572,936 records in, 37,827 dropped,
30,898 simulated, 18,566,007 out (`input/*.splice.ok`, 730 s). Patient workflow 5,978 s (driver total 6,807 s
including MD5 and splice). The spliced CRAM (58 GB) is not kept; it is rebuilt deterministically from the release
and add-ons by the driver.

**Exclusion took effect.** `run/results/patient/samples/pos_control/pos_control/scoring/scoring_params.json`
`panel_exclusion` = {individuals [HG00318], n_excluded 1, panel_individuals_release 1560, panel_individuals_used 1559,
cn_public_left_out [HG00318], sample_individual_id HG00318}; `Panel_Individuals` = 1559 for all 1,234 loci; HG00318
appears in none of the `private/`, `scoring/cxsv_scores.tsv`, `cn/cn_loci.tsv` tables (only in scoring_params.json and
the score report's exclusion line).

Genome-wide: 1,234 loci = 16 Tier 1, 12 Tier 2, 25 Tier 3, 1,181 Benign_likely. All 16 Tier 1 loci lie in planted
events (replace windows), **0 off-target Tier 1**. Junctions 87 exact, 0 partial, 0 missed of 87. Verdicts 13/17
(FAIL: E13 and L03 as on 3559, plus L01 and L02, see below). Structural reconstruction (`recon_vs_truth/`):
16 Tier 1 loci, 13 exact, 1 in alternatives (E03), 0 mismatch, 2 without a truth path (L03).

Per-event table and comparison: `comparison/pc_hosts_v13_v14.per_event.md`, `.genome_wide.md`, figure
`comparison/pc_hosts_v13_v14.png`.

### Why two literature events fall to Tier 2 on HG00318

- **L01 (PLP1 DUP-TRP/INV-DUP), 1.53 Tier 1 -> 0.72 Tier 2.** At 52x the copy-number track now resolves the nested
  4-copy segment (class `DUP-TRP_INV-DUP` instead of 3559's `CN_linked_gain`, closer to the design), but its left
  boundary was placed at chrX:102,226,000 (10 kb bins; the true copy-number change is at the C segment start,
  102,285,212). That boundary falls inside *PLP1* (chrX:102,223,462-102,239,585). `score_cxsv.py` counts a gene as
  `gained` only when it lies wholly inside ONE gained depth segment (+/- `margin_bp` 200), so *PLP1* straddling two
  adjacent gained segments (3 and 4 copies) is neither gained nor broken, and its triplosensitivity points (+1.00,
  ClinGen TS 3) are lost. The region-dosage feature already merges adjacent gained segments (`merge_runs`); the
  gene-dosage test does not. This is a scorer limitation (not fingerprinted), exposed by the new host; it is not
  changed here (PI decision).
- **L02 (17p13.3 DEL-INV-DEL), 1.04 Tier 1 -> 0.97 Tier 2.** HG00318 carries a common inter-chromosomal BND
  (chr1:2,298,945 - chr17:2,667,166; 122 panel carriers) 32 kb from L02's right junction. The 50 kb clustering joins
  it to the planted locus (chr17:2,204,479-2,667,167), whose status becomes `shared_junctions` (privacy +0.24 -> 0)
  and class `Multi_breakpoint_cluster`. The two planted junctions themselves stay private (0 carriers). Host
  background effect; 3559 has no such call there.
- E03, E10 and L04 lose 0.20 each from caller agreement (+0.10 -> -0.10: fewer junctions with >= 2 callers on the
  new read model); E03 and L04 stay Tier 1, E10 stays Tier 3 (as designed). E08 is now three Tier 1 loci (chr4, chr9,
  chr13) instead of one, and all three of its junctions are exact (3559: one partial).

### Ten slices (`regression/`)

`tests/lab/pos_control_regression.sh` (conda env `cxsv-pipeline`, repository code at the branch commit, CORES=8,
RERUN=1) with `PC`, `POS_CRAM` and `PC_INDIVIDUAL=HG00318`; E13 spliced into the control and its three ONT-1019
carriers (HG00125, HG00111, HG00096); 16 regions, 34.4 Mb; 1,603 s. Exit 0: **13/13 events PASS, 41/41 junctions
exact, 0 new failures, `known_failures.tsv` still empty**, determinism rerun byte-identical for all 12 record files.
E13 public with exactly 3 carriers. Slice loci: 32 (12 Tier 1, all planted; 0 off-target Tier 1). The 3559 baseline
(2026-10-29, docs/POSITIVE_CONTROL.md) had 40/1/0 junctions and one host Tier 1 outside the events (*EHMT1*
chr9:150,076,936-150,111,418, 1.00); on HG00318 the nearby host locus chr9:150,089,766-150,182,024 is Tier 3 (0.23).
Comparison: `comparison/regression_10slice_3559_vs_HG00318.md`. The baseline scores predate later scorer changes
(e.g. type-agnostic caller agreement and the public-locus Tier 2 cap of panel-v1.3), so point differences there mix
host and code effects; in the full-genome comparison above both runs use the panel-v1.3-era scorer (718df79 vs 39988f3 differ in report
layout and the new exclusion option, not in scoring rules).

### Files

- `full_genome/`: driver log and copy, `score.*` (score_pos_control.py), `run/results` (all patient outputs except
  CRAMs), `run/config`, `input/` (sheet, yaml, splice record, replace BED, dropped read names), `recon_vs_truth/`.
- `regression/`: driver log and copy, `results/` (slice panel + patient), `score.*`, sheets, `site*.yaml`.
- `comparison/`: old-vs-new tables (`.md`, `.tsv`) and figure (`.png`, `.pdf`).
- `code/`: generating scripts (`compare_pos_control_hosts.py`, `compare_regression_hosts.py`, `commands.sh`).
- `MD5SUMS`.

## Part 2. Nine test genomes
The nine monkey_meth test genomes (BOC_1882, 2057, 2865, 3537, 3559, 4433, 5002, 5883, 7308; ONT R10.4.1) were
re-scored with bundle `cxsv-bundle-20261214-39988f364cd3` (panel-v1.4 release `cxsv-panel-20261213-aa64baf08272`,
1,560 individuals) **without re-calling**. Source: the panel-v1.3 final runs (bundle 718df79,
`monkeymeth_v13_20261112/final_bundle_718df799a826/`), the canonical v1.3 tables of manuscript draft 0.5.
Patients stay on the deployed bundle 718df79; this is a validation run only.

### Method (`code/rescore_downstream.sh`)

- Per genome, a new node-local workdir: the v1.3 intake CRAM and index are hard-linked (read-only inputs); all other
  `results/` files are copied (`rsync -a`, mtimes kept), because `cn_linkage.py` rewrites some files in place.
- `run_cxsv.sh patient --workdir W --config W/sheet/run.yaml --bind W/sheet --cores N -- --rerun-triggers mtime
  --allowed-rules <downstream rules>`; allowed: sample_vcf_to_bed, sample_cluster_sv, sample_classify_cxsv,
  sample_extract_cxsv_vcf, cn_params_json, cn_segment, sample_cn_linkage, sample_annotate_cxsv, sample_junctions,
  calling_fingerprint, verify_panel_release, check_panel_compatibility, classify_patient_cxsv, catalogue_hits,
  locus_depth, scoring_params, score_cxsv, clinician_report_text, clinician_report, patient_private_vcf,
  sample_sv_summary, patient_plot_*, tool_versions, all.
- **Dry runs (all nine): 22 jobs each, no caller, filter, merge, cn_depth, library_qc, index or reference-check rule**
  (`<sample>/dryrun.rescore.txt`; the script stops otherwise). Every run: exit 0, COMPATIBLE, network off
  (`<sample>/rescore_record.tsv`), 953-1,857 s per genome.
- Nodes: the v1.3 workdirs (with their intake CRAMs) live only on the node that ran them, so eight genomes were
  re-scored in place via SSH from freya: shadowfax (1882, 2057), keurig (3537, 7308), betsy (2865, 4433), athena
  (5002, 5883); BOC_3559 on freya.
- **BOC_3559:** its v1.3 workdir had been cleared from freya and the NAS copy has no CRAM, which `locus_depth` needs.
  The intake was therefore re-run (`code/reintake_boc3559.sh`: same raw modBAM, same intake settings and workdir path,
  v1.4 bundle; intake code and image identical to the v1.3 run). Reads in 13,928,513, primary mapped 13,903,090,
  unmapped 25,423, supplementary 987,087: all identical to the v1.3 intake record, and `flagstat`/`idxstats` are
  byte-identical. The CRAM md5 differs (`09eda47a...` vs `328fbfb9...`); the header's `samtools sort` `@PG` line
  carries a process-specific temporary path, so byte identity is not expected; record-level identity was not
  checked because the v1.3 CRAM no longer exists. The v1.3 `results/patient` tree was copied from the NAS next to it.

### Result

| | v1.3 (718df79) | v1.4 (39988f3) |
|---|---|---|
| Tier 1 | 1 (0.111 per genome; 1 of 9 genomes) | 1 (0.111 per genome; 1 of 9 genomes) |
| Tier 2 | 46 | 47 |
| Tier 3 | 266 | 265 |
| Benign_likely | 10,330 | 10,329 |
| loci | 10,643 | 10,642 |

Per genome: `comparison/test_genomes_v13_v14.tier_counts.md`. Of 10,641 loci kept under the same id, 1 changed
tier, 51 changed panel status (50 between `public` and `shared_junctions`, all Benign_likely or Tier 3 with
unchanged tier), 13 changed total points and 8,366 changed only their carrier counts (smaller panel)
(`.locus_changes_summary.tsv`, `.status_changes.tsv`).

Tier changes (`.tier_changes.md`):

| genome | locus | v1.3 | v1.4 | reason |
|---|---|---|---|---|
| BOC_3537 | chr9:4,716,208-4,719,867 (Complex_other, *AK3* broken) | Tier 3 (0.30) | **Tier 2 (0.57)** | `shared_junctions` -> `private` (privacy +0.00 -> +0.27). Its only panel match in v1.3 was HG00268 (one 71 bp DEL at chr9:4,716,278), a library-QC-flagged genome removed from panel-v1.4 |
| BOC_7308 | chr14:16,037,000-16,599,000 (CN_linked_loss) | Benign_likely (-0.37) | no locus | The v1.4 PoN re-segments the loss as chr14:16,174,000-16,599,000, which no longer contains the linked junction at chr14:16,046,045, so no CN-linked locus forms |
| BOC_1882 | chr14:16,058,000-16,703,568 -> chr14:16,039,000-16,703,568 (CN_linked_loss) | Benign_likely (-0.34) | Benign_likely (-0.34) | id only: CN segment start moved by 19 kb with the v1.4 PoN |

Highlighted loci:

- **BOC_4433 *NF1*** chr17:31,902,782-32,067,453 (DEL+INV, private, 0 carriers): **Tier 1, 1.66 points, unchanged**;
  caller agreement 2/2; Panel_Callable 1,339 of 1,560 (v1.3 1,361 of 1,582).
- **BOC_2057 *BRSK2*** chr11:1,465,980-1,509,727 (Chromothripsis_like): **public, 61 of 1,560 carriers** (v1.3 65 of
  1,582); 1.06 points (Tier 1 by points), **capped at Tier 2** (`Tier_Ceiling`: public), unchanged. Its nine junctions
  are common deletions (panel carrier frequency 4-94%). The v1.4 healthy Tier 1 in HG01579
  (chr11:1,467,459-1,516,071, Chromothripsis_like, LOFO) lies in the same repeat-rich region; HG01579 carries several
  of the same common junctions (e.g. the chr11:1,467,466 DEL, 789 carriers), and BOC_2057's locus remains public and
  capped, so the manuscript statement is unchanged.

### Files

- `<sample>/`: `results/` (all patient outputs except CRAMs), `sheet/`, `config/`, `dryrun.rescore.txt`,
  `run_cxsv.rescore.log`, `netcheck.rescore.txt`, `rescore_record.tsv`.
- `comparison/`: tier counts, tier changes, status changes, key loci (`.md`/`.tsv`).
- `code/`: `rescore_downstream.sh`, `reintake_boc3559.sh`, `compare_patient_tiers.py`, `commands.sh`.
- `logs/`: dry runs and runs per node; BOC_3559 re-intake log and header lines.
- `MD5SUMS`.
