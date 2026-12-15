# analysis/population — population landscape of long-read CxSVs

Descriptive, population-scale characterisation of the complex structural
variants (CxSVs) in the Skein background panel (1,619 long-read libraries,
1,582 1kGP individuals).  This is **Part A** (complete 2026-11-29); the short-read vs long-read
detection comparison (Part B) is held and will plug into the same
junction-site tables.

The module is **analysis-only**: nothing here is part of the calling
fingerprint, and nothing here changes a panel release or a patient bundle.
It reads one pinned panel release and its per-sample build outputs and
writes tables and figures under `paths.out_dir` (NAS
`/mnt/sargasso1/CxSV/population/`).

Full design, decisions and how to re-run: `docs/POPULATION_LANDSCAPE.md`.

## Layout

| path | what |
|---|---|
| `config/population.yaml` | input paths, the pinned release (id + manifest sha256), parameters |
| `Snakefile` | the module workflow (one rule per analysis stage) |
| `lib/popcfg.py` | config loading and the release-pin check |
| `lib/ids.py` | individual IDs, one-library-per-individual rule, unrelated set |
| `lib/popio.py` | readers for release tables and per-sample build outputs |
| `scripts/` | one script per stage (inventory, catalog, truth, validation, HC freeze, burden_*, spectrum_*, frequency_*, reconcile_sites) |
| `rules/` | Snakemake rules of the Phase 2 tracks (included by `Snakefile`) |
| `figures/` | figure scripts (track figures; `landscape_figures.py` = manuscript Figure 7 + Supplementary Figure S1) |
| `config/` | `population.yaml` (shared) + one YAML per track |
| `tests/` | unit tests (synthetic data only; run in CI) |

## Run

```bash
conda activate cxsv-population          # envs/cxsv-population.explicit.txt
cd analysis/population
snakemake -c 16 --configfile config/population.yaml all
```
