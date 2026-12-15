# Literature test A: panel-v1.3 vs panel-v1.4 (2026-12-15)

Literature test A (lit-v1.0: 63 published germline CxSVs resolved to junctions; 26 DUP-TRP/INV-DUP) was re-run
against panel-v1.4 (release `cxsv-panel-20261213-aa64baf08272`, 1,560 genomes, one per individual,
library-QC-flagged genomes removed) through the validated bundle `cxsv-bundle-20261214-1d7222b69ccd` (deleted 2026-12-15 after the run; same
scoring code as the patient bundle `cxsv-bundle-20261215-cbe4ac1ec748` apart from report titles), the way the
panel-v1.3 run was done (scripts and settings: [calibration/literature_v14](../../calibration/literature_v14/README.md)).
The simulation grid was not re-run.

## Totals

| test | group | v1.3 called / Tier 1 | v1.4 called / Tier 1 |
|---|---|---|---|
| junction track | all 63 | 8 / 7 | 8 / 7 |
| both tracks (released copy-number rule) | all 63 | 40 / 34 | 39 / 35 |
| both tracks | DUP-TRP/INV-DUP 26 | 26 / 23 | 26 / 24 |
| both tracks | other 37 | 14 / 11 | 13 / 11 |
| both tracks, v1.2 chrX/chrY public rule | all 63 | 38 / 32 | 39 / 35 |
| both tracks, v1.2 chrX/chrY public rule | DUP-TRP/INV-DUP 26 | 24 / 21 | 26 / 24 |

Junction-level results are identical in all four discovery modes ([counts_v13_v14.tsv](counts_v13_v14.tsv)). Of the
26 DUP-TRP/INV-DUP events, 19 are classed DUP-TRP_INV-DUP and 7 CN_linked_gain (v1.3: 17 and 9).

![Literature test A, panel-v1.3 vs panel-v1.4](literature_v13_v14.png)

## Attribution

A counterfactual arm (the same bundle code against the panel-v1.3 release) reproduces every v1.3 count, with
copy-number segments identical to v1.3 for all 63 events ([attribution_counts.tsv](attribution_counts.tsv)). So the
code changes since the v1.3 run (gene-dosage run fix) change only three scores, and every count and tier change
comes from the panel change. 18 of 63 events changed; each has a written explanation in
[literature_v13_v14_changes.tsv](literature_v13_v14_changes.tsv) ([.md](literature_v13_v14_changes.md)):

- **Segmentation against the v1.4 panel of normals (7).** The ONT_LRSC_R10 stratum that both donors are normalized
  against lost 6 of 235 members. GRO24_BAB15705 goes from Tier 3 (0.37) to Tier 1 (2.65): the gain boundary now falls
  within linkage tolerance of a published 1.22 Mb inversion junction, so both junctions link and 39 Xq28 genes are
  scored as gained. NP18_P2109_150 goes from Tier 2 (0.81) to not called: the nested step is not segmented and the
  event becomes a simple CNV. A ~46 kb triplicated segment (chrX:152.54-152.58 Mb) is near the nested-segment
  detection limit: it is now resolved in GRO24_BAB2727, GRO24_BAB3274 and GRO24_BAB15418 and no longer in
  GRO24_BAB14547 (class flips, all stay Tier 1). With the triplication as a separate segment without panel carriers,
  BAB2727 and BAB3274 are no longer all-public under the v1.2 rule. NP18_P2109_176 links a second long record and
  meets the CN-oscillation criterion.
- **Gene-dosage run fix (3, code).** GRO24_BAB15428, GRO24_BAB15789, GRO24_BAB2801: +0.45 gene-count points; all
  were already Tier 1.
- **Panel carriers and callability (8).** Score -0.01 from the callable fraction of the smaller panel, or a changed
  per-segment panel copy-number carrier; no tier change.

Scoring / classification code digest: bundle 1d7222b `b4bf0fa32daa`; tagged bundle cxsv-bundle-20261215-cbe4ac1ec748
`a74b4c1de310` (differs only in the Markdown score-report title line; [scoring_code_digest.txt](scoring_code_digest.txt)).
