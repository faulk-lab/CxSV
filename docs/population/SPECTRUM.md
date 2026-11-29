# Spectrum track — class, size, structure, genomic distribution and assembly adjudication

Branch `population-spectrum` (from `population-landscape` 74ddf5d). Code:
`analysis/population/{lib/spectrum.py, lib/spectrum_assembly.py, scripts/spectrum_*.py,
figures/spectrum_figures.py, rules/spectrum.smk, config/spectrum.yaml, tests/test_spectrum_*.py}`.
Outputs: `/mnt/sargasso1/CxSV/population/part_a/spectrum/{structure,distribution,adjudication,mechanism,figures}`
and `key_numbers.tsv`, which holds every number quoted below. Inputs: HC catalog hc-v1.1, sha256-verified
against `hc/hc_freeze.json` at every run, and release panel-v1.3 (pin checked).

## Denominators

* **Per-genome rates.** n = 1,560 QC-pass selected genomes, given by `lib.spectrum.selected_genomes`.
  Selected libraries with `library_qc_flag` are excluded because HC requires library-QC pass, so those
  libraries have zero HC calls by construction (lead decision 2026-11-29). Zero-call genomes are kept in the
  zero-filled distributions.
* **Frequencies.** n = 1,498 unrelated individuals whose selected library is QC-pass
  (`lib.spectrum.frequency_individuals`).
* Rates are always shown per platform stratum: ONT 1kGP-1019 n = 987, ONT LRSC R9 n = 211,
  ONT LRSC R10 n = 229, PacBio HiFi n = 133.

## 1. Class, size and structure (`scripts/spectrum_structure.py`)

* **Burden.** Headline classes average 13.15 calls/genome (median 12, IQR 9.75–16). Supplement classes
  average 151.0 (median 152). Per platform, headline means are 10.75 (ONT 1kGP-1019), 14.49 (R9),
  17.81 (R10) and 20.79 (HiFi). The platform/coverage gradient seen in Burden holds here too, so all class
  rates are shown within stratum.
* **Class mix.** The supplement classes dominate: Multi_breakpoint_cluster 44.4% of calls, Nested_SV 32.8%,
  Complex_other 14.5%. The largest headline classes are DEL+INV (4.89/genome), Chromothripsis_like (3.15),
  Complex_inversion (1.57), CN_plus_orientation_change (1.50) and DEL+DUP+INV (1.01). Per-platform rates of
  every class lie within 5-fold of each other (`platform_rate_ratio_max_min` ≤ 4.94).
* **Size.** The median linked-core span is 3.8 kb (IQR 2.4–6.9 kb; intra-chromosomal calls). CN-supported
  classes are far larger: median 186–740 kb for CN_linked_*, CN_nested_gain and DUP-TRP/INV-DUP.
  DEL+DUP+INV and DUP+INV medians are above 100 kb. 1.2% of calls are inter-chromosomal; most of these are
  in CN_plus_orientation_change (92%) and BND_cluster (32%).
* **Junction count.** Most calls have 2–4 linked junctions. CN-supported classes often have 0 linked
  junctions: they are read-depth calls that bypass the junction rule.
* **Arrangement around the inversion** (`flank_patterns.tsv`):
  * DEL+INV: INV with an internal CN junction 33.4%, DEL-INV-DEL 20.5%, DEL-INV 16.8%.
  * DUP+INV: DUP-INV-DUP 71.2%.
  * DEL+DUP+INV: DUP-INV-DUP 64.1%.

  DUP-INV-DUP is the DUP-TRP/INV-DUP-like architecture.
* **Class label vs linked core.** 13% of DEL+INV calls have a DEL-only linked core and 12% an INV-only core
  (`composition.tsv`). `Cmplx_Class` comes from the whole 50 kb locus, not from the linked core.

## 2. Genomic distribution, enrichment and hotspots (`scripts/spectrum_distribution.py`)

* **Callable mask.** A base is callable if it is callable in ≥ 90% of QC-pass selected libraries, from the
  release `callability/<cohort>__<sample>.callable.bed.gz` (a sweep-line over 1,560 beds). The mask is
  sex-aware:
  * Autosomes use all libraries.
  * chrX uses female libraries (n = 776). Male chrX is haploid and largely fails the depth rule; over all
    libraries the chrX mask was empty.
  * chrY uses male libraries (n = 766), but only 9.9 kb pass. chrY (1,374 sites) is therefore excluded
    from the null.

  The mask covers 72.3% of hs1. Release beds were chosen over `panel_junction_callability.tsv` because the
  beds give base-level intervals, which the span shuffle needs.
* **Population sites.** HC calls in selected libraries are clustered into sites with the panel_match rule:
  ≥ 75% of linked-core junctions matched within 500 bp, type-aware, required in both directions; greedy
  clustering with a bucket index (`lib.spectrum.cluster_sites`). Result: 60,392 sites from 255,927 calls on
  chr1–22, X, Y. This table is built independently of the Frequency track's sites table; see open issues.
* **Null.** Each site's core span is re-placed uniformly inside the mask on its own chromosome, span length
  preserved, with both ends callable for 99.998% of placements. 1,000 permutations, seed 20261129.
  Fold = observed / permutation mean, with 95% permutation CI.
* **Two site sets.** The primary, callability-matched set uses only sites with both core ends callable:
  15,205 sites, or 25.8% of sites. Only a quarter of HC CxSV sites lie wholly inside the strict mask.
  The second set uses all sites against the same null and is shown for reference.

| feature (sites, callability-matched) | observed | expected | fold (95% CI) |
|---|---|---|---|
| breakend in SD | 0.244 | 0.041 | 6.02 (5.59–6.50) |
| breakend in tandem repeat | 0.202 | 0.120 | 1.69 (1.62–1.76) |
| breakend ≤ 500 kb from telomere | 0.033 | 0.005 | 6.35 (5.10–8.07) |
| span overlaps gene | 0.414 | 0.523 | 0.79 (0.78–0.80) |
| span overlaps exon | 0.161 | 0.283 | 0.57 (0.55–0.58) |

Satellite breakends are depleted by construction, because hc-v1.1 removes satellite-anchored calls. Over all
sites the SD fold rises to 9.12 and the subtelomere fold to 11.17: unmatched callability inflates enrichment.
For headline sites, the gene-overlap fold is 0.97 (0.93–1.01) and the exon fold 0.91 (0.87–0.95). Large
headline spans almost always hit genes, so the depletion is weaker than for the supplement classes.

**Hotspots.** A 1 Mb bin is a hotspot when its distinct-site count exceeds the 99th percentile of the
per-permutation maximum bin count (139 sites/bin; FWER 1%). There are 86 hotspot bins.

* **Context class** (first rule that fires):
  1. subtelomeric: ≥ 50% of sites subtelomeric;
  2. SD/NAHR substrate: ≥ 50% of sites with an SD breakend;
  3. TR-driven: the same test for TR;
  4. other.
* **Artefact flag.** A hotspot is flagged as a possible mapping artefact when < 50% of the bin is callable
  or the per-platform carrier-rate ratio is > 3.

Counts:
* 67 of 86 bins are flagged. They cover acrocentric p-arms, pericentromeric SD blocks, the 9q12/HSat and
  other heterochromatin, chr1q21 pericentromere, 16p11 and the chrY ampliconic region.
* 19 are callable and platform-consistent:
  * 12 SD/NAHR substrate: HLA class II (chr6:32 Mb), LCE/FLG (chr1:151 Mb), MUC4/MUC20 (chr3:198 Mb),
    KIR/LILR (chr19:57 Mb), 11p15.4, 19q13.42 and others;
  * 3 subtelomeric: 17p13.3, 15q26.3, 9p24.3;
  * 4 other: TAS2R/PRH (chr12:10 Mb), SIRPB1 (chr20:1 Mb), ARID1B (chr6:158 Mb), 9q34.3.

These are known hypervariable or NAHR loci, which makes the callable set biologically plausible. See
`hotspots.tsv` (genes, per-platform carrier rates) and `hotspot_regions.tsv`. Recombination-rate and
fragile-site enrichment were **not** tested: no hs1 resource exists in `resources/`.

## 3. Headline adjudication against haplotype assemblies (`scripts/spectrum_adjudication_sample.py`, `spectrum_fetch_assemblies.py`, `spectrum_adjudicate.py`)

**Sample.**
* Calls are drawn seeded (seed + class index), up to 30 HC headline calls per class.
* Eligible calls come from selected QC-pass libraries of individuals with an assembly (`in_hgsvc3` or
  `in_hprc_r2`; the two sets are disjoint here) and have no satellite core breakend.
* INV-bearing classes draw from HGSVC3 first. The pool holds no CN_linked_gain, CN_linked_loss or
  CN_linked_gain_loss calls at all, and only 2 DUP-TRP/INV-DUP and 1 CN_nested_gain call.
* Drawn: 193 calls in 48 individuals (150 HGSVC3, 43 HPRC r2; `sample_pool.tsv`).

**Data** (open, in `/mnt/sargasso1/CxSV/datasets/assemblies/`, 223 GB; `MANIFEST.spectrum.tsv` records
size, md5 and sha256 for all 480 files):
* **HGSVC3.** Verkko v1.4.1 hap1/hap2 FASTA (+ .fai/.gzi) and the consortium's minimap2 v2.26
  contig→T2Tv2 BAMs, from IGSR FTP `working/2023*_verkko_batch{1,2}` and `20240201_verkko_batch3`.
  md5 is verified against the batch manifests.
* **HPRC release 2.** hifiasm hap1/hap2 FASTA (+ .fai/.gzi; md5 from the `.md5` sidecars) and winnowmap
  contig→CHM13v2 BAMs (`alignments_to_ref_chm13_winnowmap_hprc_r2_v1.1` index), from the
  human-pangenomics S3 bucket.

**Method** (`lib/spectrum_assembly.py`).
1. **Blocks.** For each call and haplotype, fetch the primary and supplementary contig alignments
   (secondaries ignored) within ±50 kb of every core breakend. Each contig's full alignment set is completed
   from its SA tag. Alignments are cut into blocks at CIGAR D/I/N ≥ 50 bp.
2. **Local realignment.** Contig gaps ≥ 200 bp between consecutive blocks next to a call window are
   extracted from the haplotype FASTA and mapped with minimap2 (mappy, asm20) to the call's reference
   windows. This recovers rearranged segments the published alignment left unaligned. Example: a 16.6 kb
   inversion between inverted repeats at chr16:81.25 Mb appeared only as a contig gap.
3. **Adjacencies.** Consecutive blocks along the contig define adjacencies (exit of A → entry of B,
   strand-aware).
4. **Junction matching.** A core junction is matched when an adjacency joins its two positions within 1 kb,
   in either order. Junctions shorter than 2 kb also need a comparable reference jump. DUP/INS junctions
   can also be matched by a contig insertion of ≥ 0.5 length ratio.
5. **Call status:**
   * **SUPPORTED:** some haplotype matches ≥ 50% of the core junctions.
   * **CONTRADICTED:** every expected haplotype (2; 1 for male chrX/chrY calls) spans every core breakend
     ±2 kb with one unbroken block, and no junction is matched.
   * **UNRESOLVED:** everything else, split into *partial* (< 50% matched), *one haplotype only* and
     *no spanning contig*.
6. **Controls.** A shifted-junction null (+20 kb), a 2 kb-tolerance sensitivity run and a run without
   realignment.
7. **Comparison.** VCF-based support for the same calls is the representation-aware call support at 1 kb
   from `validation/call_support.parquet`.

**Results** (`adjudication/class_precision.tsv`, `call_adjudication.tsv`):

| class | drawn | supported | contradicted | unresolved | precision (Wilson 95% CI) | VCF-based support |
|---|---|---|---|---|---|---|
| DEL+INV | 30 | 15 | 2 | 13 | 0.882 (0.657–0.967) | 0.467 |
| DUP+INV | 10 | 10 | 0 | 0 | 1.000 (0.722–1.000) | 0.000 |
| DEL+DUP+INV | 30 | 21 | 0 | 9 | 1.000 (0.845–1.000) | 0.133 |
| Complex_inversion | 30 | 20 | 0 | 10 | 1.000 (0.839–1.000) | 0.733 |
| DUP-TRP_INV-DUP | 2 | 2 | 0 | 0 | 1.000 (0.342–1.000) | 0.000 |
| CN_nested_gain | 1 | 1 | 0 | 0 | 1.000 (0.207–1.000) | 0.000 |
| Chromothripsis_like | 30 | 13 | 1 | 16 | 0.929 (0.685–0.987) | 0.467 |
| CN_plus_orientation_change | 30 | 28 | 0 | 2 | 1.000 (0.879–1.000) | 0.800 |
| BND_cluster | 30 | 23 | 0 | 7 | 1.000 (0.857–1.000) | 0.600 |
| **all sampled** | **193** | **133** | **3** | **57** | **0.978 (0.937–0.992)** | **0.497** |

* **Precision.** Adjudicated precision is 0.978 over resolved calls. The class-frequency-weighted headline
  precision is 0.938; the adjudicated classes cover 98.95% of headline calls.
* **Null.** The shifted-junction null supports 0.016 of calls (BND_cluster 0.10).
* **Lower bound.** If all 57 unresolved calls were false, precision would be 133/193 = 0.689. 31 of the 57
  are *partial* (some junctions matched) and 37 have ≥ 50% of breakends at an alignment breakpoint.
* **Sensitivity.** Precision is 0.980 at 2 kb tolerance and 0.939 without local realignment. Realignment
  turned 22 UNRESOLVED and 3 CONTRADICTED calls into SUPPORTED, and 1 UNRESOLVED call into CONTRADICTED, and 2 CONTRADICTED calls into UNRESOLVED.
* **VCF support is a representation limit.** VCF-based support underestimates precision 2-fold overall and
  most strongly for duplication-bearing classes (DUP+INV 0/10 VCF vs 10/10 assembly; DEL+DUP+INV 0.13 vs
  1.00). Graph/VCF records do not represent the complex alleles.
* **Caveats.** The results are provisional for the rare CN classes. CN_linked_gain, CN_linked_loss and
  CN_linked_gain_loss have no calls in the assembly individuals. CN-supported calls without linked
  junctions need a copy-number test from assemblies, which is not implemented. DNA comes from LCLs; an
  assembly from a different cell passage could miss a culture-acquired call, which would bias toward
  CONTRADICTED.

## 4. Junction signatures (optional; `scripts/spectrum_mechanism.py`)

**Scope.** For SUPPORTED calls, each matched core junction (first matching haplotype) is classed from the
contig gap or overlap between its two blocks:
* blunt;
* microhomology (1–20 bp);
* homology (21–200 bp);
* long homology (> 200 bp; NAHR-compatible);
* inserted sequence (1–20 bp, or > 20 bp);
* within-alignment indel: a CIGAR deletion, where the aligner places the gap so homology can't be resolved.

The data are 426 junctions of 133 calls, split by site carrier frequency among the 1,498 frequency
individuals: rare < 0.01 (67 calls) vs common (66).

**Results.**
* Within-alignment indels dominate: 64.6% of rare and 45.8% of common junctions.
* Among resolved classes the two groups differ (χ² = 29.7, 5 df, p = 1.7e-5, n = 189 junctions).
  Insertions > 20 bp make up 42.7% of resolved common junctions vs 11.4% of rare ones, and small 1–20 bp
  insertions 20.9% vs 44.3%.
* Microhomology vs blunt does not differ (Fisher p = 0.80).

These classes come from alignment-end placement, not a dedicated breakpoint caller. They are approximate and
**provisional**.

## Figures (`figures/spectrum_figures.py`, PNG + PDF; all pass the figstyle overlap check, `figures/figure_checks.tsv`)

* `spectrum_classes`: class rates per platform; per-genome headline/supplement distributions; headline class
  mix by platform.
* `spectrum_size_structure`: span ridgelines; junction-count heatmap; arrangement around the inversion.
* `spectrum_ideogram`: distinct sites per 1 Mb bin; hotspots by context, with flagged bins shown open;
  < 50%-callable bins marked.
* `spectrum_enrichment`: forest plot of fold enrichment vs the callability-matched null.
* `spectrum_adjudication`: per-class outcome; precision vs VCF support vs null.
* `spectrum_gallery`: six assembly-derived reconstructions in the clinician-report event style
  (`workflow/lib/cxsv_recon_figure.py`). Reference segments come from contig block ends; the derivative row
  is the contig's block order.
* `spectrum_mechanism`: junction signatures, rare vs common.

## Reproduce

```
cd analysis/population
python scripts/spectrum_structure.py      --config config/population.yaml --spectrum-config config/spectrum.yaml --out $OUT/spectrum/structure
python scripts/spectrum_distribution.py   --config config/population.yaml --spectrum-config config/spectrum.yaml --out $OUT/spectrum/distribution --workers 16
python scripts/spectrum_adjudication_sample.py --config config/population.yaml --spectrum-config config/spectrum.yaml --out $OUT/spectrum/adjudication
python scripts/spectrum_fetch_assemblies.py    --config config/population.yaml --spectrum-config config/spectrum.yaml --sample-dir $OUT/spectrum/adjudication
~/miniforge3/envs/cxsv-pop-spectrum/bin/python scripts/spectrum_adjudicate.py --config config/population.yaml --spectrum-config config/spectrum.yaml --sample-dir $OUT/spectrum/adjudication --workers 16
python scripts/spectrum_mechanism.py      --config config/population.yaml --spectrum-config config/spectrum.yaml --adjudication $OUT/spectrum/adjudication --distribution $OUT/spectrum/distribution --out $OUT/spectrum/mechanism
python figures/spectrum_figures.py        --spectrum-dir $OUT/spectrum --out $OUT/spectrum/figures
python scripts/spectrum_summary.py        --spectrum-dir $OUT/spectrum
```

Alternatively, include `rules/spectrum.smk` and run `snakemake spectrum_all`. The adjudication env
(`cxsv-pop-spectrum`: python 3.11, pandas 2.2, numpy 1.26, pysam, mappy) is locked in
`analysis/population/envs/cxsv-pop-spectrum.explicit.txt`.
