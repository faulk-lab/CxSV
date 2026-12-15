# Gene dosage across a copy-number step: standalone re-score (2026-12-15)

The change and its rule are described in `docs/SCORING.md` section 6h. This directory holds the
quick real-data check that came with it.

`rescore_standalone.py` reads the exact `score_cxsv.py` command from each run's Snakemake log.
It copies that command's `/work` inputs to scratch, so the NAS record is only read. It then runs
the bundle's scorer (old) and a code tree's scorer (new) on identical inputs in the bundle SIF.
It checks that old reproduces the saved `cxsv_scores.tsv` byte for byte, and lists every locus
whose points, total, tier or affected-gene labels differ.

```
python3 calibration/gene_dosage_runs/rescore_standalone.py \
  --bundle /mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-39988f364cd3 \
  --new-tree <this checkout> --scratch <scratch dir> --out changes.tsv \
  HG00318_PC=<pos_control_HG00318_v14_20261214>/full_genome/run:<...>/full_genome/patient_run.log \
  BOC_1882=<test_genomes_v14_20261214>/BOC_1882:<...>/BOC_1882/run_cxsv.rescore.log  ...
```

Runs: the HG00318 positive control full genome and the nine test genomes on panel-v1.4
(`/mnt/sargasso1/CxSV/patient_test_runs/{pos_control_HG00318_v14_20261214,test_genomes_v14_20261214}`).
The old scorer reproduced all ten saved score tables.

| Run | Loci | Loci changed | Points / tier changes |
|---|---:|---:|---|
| HG00318_PC | 1,234 | 1 | L01 chrX:101752000-102494000: 0.72 Tier 2 to 1.72 Tier 1 (`gene_dosage` 0.00 to 1.00, *PLP1* gained) |
| BOC_1882 | 1,140 | 1 | none (label only) |
| BOC_2057 | 1,274 | 0 | byte-identical |
| BOC_2865 | 1,207 | 0 | byte-identical |
| BOC_3537 | 1,198 | 0 | byte-identical |
| BOC_3559 | 1,211 | 1 | none (label only) |
| BOC_4433 | 1,149 | 2 | none (label only) |
| BOC_5002 | 1,172 | 1 | none (label only) |
| BOC_5883 | 1,190 | 6 | none (label only) |
| BOC_7308 | 1,101 | 2 | none (label only) |

Each label-only change is a gene that has a breakend at a CN 1 / CN 0 step inside one loss, so
the gene goes from broken to lost. No feature's points change at these loci (the
locus maximum is unchanged), and every such locus is Tier 3 or Benign_likely. Per-locus table: `changes_v14_standalone.tsv`.

A first version of the rule let a gained run take precedence over *broken*. That version cost
one BOC_3559 locus (chr19:56960017-57041206) 0.15 points: *CACNG7* went from broken (HI) to
gained (TS 0). The rule was revised so that a gene both disrupted and inside a gained run keeps
the larger of its HI-broken and TS-gained points.
