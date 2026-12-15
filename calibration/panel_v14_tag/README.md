# panel-v1.4: tag, finalized release, tagged bundle and patient switch (2026-12-15)

Scripts that tagged panel-v1.4, finalized its release, built and checked the tagged patient bundle
and refreshed the NAS deposit copy. The record is
[docs/panel_v1.4/README.md](../../docs/panel_v1.4/README.md) section 9; the run outputs are in
`/mnt/sargasso1/CxSV/patient_test_runs/panel_v14_tag_20261215/` (MD5SUMS). The procedure is the
one used for panel-v1.3 ([docs/panel_v1.3/README.md](../../docs/panel_v1.3/README.md) section 6).

| file | step |
|---|---|
| `tag_message.txt` | message of the annotated tag `panel-v1.4` (release id, source commit, fingerprint, PI approval 2026-12-15) |
| `finalize_v14.sh` | pre-finalize copies, `write_release_metadata.py --finalise … --git-tag panel-v1.4 --allow-descendant-tag`, `verify_panel_release.py` |
| `validate_v14tag.sh` | `tests/lab/validate_bundle.sh` on the tagged bundle (CORES=16, STANDIN_RUN=standin_HG01868) |
| `pc_full_v14tag.sh` | HG00318 positive control, whole genome, through the tagged bundle (same driver and options as the untagged 1d7222b bundle's run) |
| `compare_post_tag.py` | byte comparison of a tagged-bundle run with the untagged-bundle run, plus tier counts and per-locus score/tier agreement |
| `classify_diffs.py` | explains each file that differs in the control comparison (VCF bodies, path/bundle/commit normalization) |
| `refresh_deposit_v14.sh` | replaces `release.json` and `release_manifest.tsv` in the NAS deposit copy with the finalized files and regenerates its MD5SUMS |
| `commands.sh` | the commands as run (a record, not a pipeline) |

All scripts ran on freya from a clone of this repository checked out at the tag (detached HEAD).
