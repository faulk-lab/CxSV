# Literature test A on panel-v1.4 (2026-12-15)

Re-run of literature test A (lit-v1.0; 63 junction-level events, 26 DUP-TRP/INV-DUP) against panel-v1.4 through the
validated bundle `cxsv-bundle-20261214-1d7222b69ccd` (deleted 2026-12-15 after this run; provenance
`/mnt/sargasso1/CxSV/build/panel-v1.4/provenance/deleted_bundle_20261214-1d7222b69ccd/`), done exactly as the panel-v1.3 run
(`calibration/panel_v13/deliverables/literature_v13.sh` on the NAS): the same two drivers (byte-identical), the same
donors, prototype summary and `--jobs`. Neither driver uses random numbers. Results and explanations:
[docs/literature_v14/README.md](../../docs/literature_v14/README.md). Lab record (all outputs, logs, MD5SUMS):
`/mnt/sargasso1/CxSV/patient_test_runs/literature_test_v14_20261215/`.

| script | what it does |
|---|---|
| `run_literature_v14.sh OUTDIR` | arm C: `tests/literature/score_literature_set.py` and `calibration/cn_linkage/literature_cn_release.py` from the bundle's `repo/`, in the bundle SIF, against the bundle's panel-v1.4 release, with the bundle's `resources/` and `reference/hs1.fa.fai` |
| `run_literature_decomposition.sh OUTDIR` | arm B (counterfactual): the same, against the panel-v1.3 release; separates code changes from panel membership |
| `compare_literature_v13_v14.py --old --new --out` | totals per test and group, per event, per locus (all point groups, panel status/carriers/callable, genes), per junction privacy, CN segmentation |
| `attribute_v13_v14.py --arm-a --arm-b --arm-c --out` | each changed event and track: code step (A to B) and panel step (B to C) with the reason (segmentation, public filter, panel CN carriers, callable fraction, gene-dosage run fix) |
| `explain_v13_v14.py ATTRIBUTION OUT_PREFIX` | per-item table with a written explanation for every changed event (stops if one is missing) |
| `plot_literature_v13_v14.py COUNTS CHANGES OUT_PREFIX` | two-panel figure (counts; per-event CN-track score v1.3 vs v1.4 by cause); run in the bundle SIF on freya |
| `scoring_code_digest.py TREE [--compare TREE2] [--out TSV]` | sha256 identity of the scoring / classification code the drivers run (11 workflow scripts, `workflow/lib/*.py`, `config/scoring.yaml`, `config/calling.yaml`, the two drivers), which the calling fingerprint does not cover |

Order: `run_literature_v14.sh` -> `run_literature_decomposition.sh` -> `compare_literature_v13_v14.py` ->
`attribute_v13_v14.py` -> `explain_v13_v14.py` -> `plot_literature_v13_v14.py`; the exact command lines are in the
record's `commands.sh.txt`.

Scoring / classification code digest: bundle 1d7222b `b4bf0fa32daa`; tagged patient bundle
`cxsv-bundle-20261215-cbe4ac1ec748` (tag panel-v1.4) `a74b4c1de310`. They differ only in the title line of the
Markdown score report in `score_cxsv.py` (Skein rename), so the results hold for the tagged bundle.
