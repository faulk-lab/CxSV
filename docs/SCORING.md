# Scoring patient CxSVs (roadmap item 5)

The patient workflow scores every CxSV locus of a patient with an **explicit,
configurable points system**. The system is modelled on the ACMG/ClinGen CNV
scoring framework (Riggs et al., *Genet Med* 2020) and adds computed
chromothripsis criteria from the PI's design document
*germline-chromothripsis-pipeline-criteria*. Nothing is learned: labelled
pathogenic CxSVs are too few. Every call's report lists each feature's raw
value, the rule applied and its points, then the total and a tier. A reviewer
can therefore see why a call ranked where it did.

> **Framing.** No threshold or weight here has been validated against a
> constitutional truth set. Following the PI's document, every number is an
> **operational, cohort-specific choice, not a validated cutoff**. The report
> says so in its header. The scores rank calls for expert review. They are not
> a classification of pathogenicity and not a diagnosis.

Code: `workflow/lib/cxsv_scoring.py` (features, pure functions),
`workflow/scripts/score_cxsv.py` (inputs, ranking, report),
`workflow/scripts/match_catalogues.py` (catalogue hits, roadmap item 4),
`workflow/scripts/locus_segments.py` (segments for read depth),
`workflow/rules/patient_scoring.smk`. Settings: `config/scoring.yaml`. Tests:
`tests/unit/test_scoring.py` (each feature, the catalogue matcher and both
scripts end to end), and the synthetic CI test, where PRIVATE must rank first
in Tier 1 with an HPO match and COMMON must be found in a synthetic catalogue.

Scoring is **not fingerprinted**. It does not decide which loci exist, so
weights can be changed and a patient rescored against the same calls and panel
release. The classifier changes that came with this item *are* fingerprinted
(see "Classifier changes" below).

## 1. Where it runs

```
cxsv_master_table ─► classify_patient_cxsv (panel status, item 3)
                        │
                        ├─► catalogue_hits   private/cxsv_catalogue_hits.tsv, junction_catalogue_hits.tsv,
                        │                    catalogue_check.tsv
                        ├─► locus_depth      scoring/locus_segments.bed → samtools bedcov → locus_depth.tsv
                        ├─► scoring_params   scoring/scoring_params.json (weights, tiers, resources, patient info)
                        └─► score_cxsv       scoring/cxsv_scores.tsv, cxsv_score_features.tsv, cxsv_score_report.md
```

- `cxsv_scores.tsv`: one row per locus, ranked. Columns: total, tier, top-3
  contributions, chromothripsis points, panel and catalogue columns, affected
  genes, and `<feature>_value` / `<feature>_points` for every feature.
- `cxsv_score_features.tsv`: the same in long format (locus, feature, group,
  value, points, rule).
- `cxsv_score_report.md`: a ranking table, then one section per call with its
  feature table, genes and copy-number segments, and the run's resource
  versions and catalogue checks.

## 2. Features and default points

Positive points weigh towards pathogenic. Totals are sums. Every weight is in
`config/scoring.yaml → weights`.

| Group | Feature | Rule (defaults) | Modelled on |
|---|---|---|---|
| privacy | `panel_privacy` | private: **+0.30 × Panel_Callable / Panel_Individuals** (absent where the panel could not see it is no evidence; unknown callability × 0.5); public **−1.00**; shared_junctions: **graded** (item 10) **−1.00 × ramp(f)**, f = Panel_Junctions_Seen / Panel_Junctions, ramp 0 at f ≤ 0.55, 1 at f ≥ 0.70, linear between (section "Graded privacy") | ClinGen 4O (common in the population) |
| privacy | `catalogue_frequency` | the most severe catalogue that *contains* the locus (≥ 0.75 of its junctions matched): max AF ≥ 0.01 −1.00, ≥ 0.001 −0.50, lower or not given −0.25. Combined privacy = min(panel, catalogue); catalogues are **never summed** (they overlap each other and the panel) | ClinGen 4O |
| genes | `gene_dosage` | max over affected genes. A gene is **broken** (a breakend inside it), **lost** or **gained** (wholly inside a run of adjacent lost or gained read-depth segments, merged as for `region_dosage`; precedence in section 6h). Broken: HI 3 +0.90, HI 2 +0.45, HI 1 +0.15. Lost: HI 3 +1.00 / 2 +0.45 / 1 +0.15. Gained: TS 3 +1.00 / 2 +0.45 / 1 +0.15. Without curated HI evidence (not curated, 0 or 30, never over a curated 40): gnomAD LOEUF < 0.35 +0.30, < 0.6 +0.15 | ClinGen section 2 (2A, 2E, 2H) |
| genes | `region_dosage` | ClinGen **curated regions** (item 9), max over regions. A region is **contained** when it lies wholly inside one run of lost (HI score) or gained (TS score) segments: HI/TS 3 +1.00, 2 +0.45, 1 +0.15 (ClinGen 2A). **Partial** overlap: those points × 0.50 (loss) or × 0.25 (gain) × the fraction of the region covered. HI/TS 0, 30, 40: 0. Points = max(0, region − `gene_dosage`): the locus's dosage evidence is **max(gene, region)**, never summed | ClinGen section 2 (2A, 2B) |
| genes | `exons` | ≥ 1 exon in the rearranged interval or hit by a breakend +0.15 | ClinGen 2 (coding content) |
| genes | `gene_count` | ≥ 25 affected genes +0.45, ≥ 35 +0.90 | ClinGen section 3 |
| genes | `no_genes` | no gene broken, lost or gained, and no exon: −0.60 | ClinGen 1B |
| event | `complexity_class` | Chromothripsis_like +0.30, DEL+DUP+INV +0.20, BND_cluster +0.15, DEL+INV / DUP+INV / INS+DEL / Complex_inversion / Multi_breakpoint_cluster / Nested_SV +0.10, other +0.05 | |
| event | `size` | locus span ≥ 100 kb +0.05, ≥ 1 Mb +0.15 | |
| evidence | `caller_agreement` | ≥ 50% of junctions with ≥ 2 callers +0.10; all single-caller −0.10. Callers agree on a junction when their breakends match within the matching tolerance (500 bp), whatever SV type each gave (panel-v1.3, section 6e) | |
| evidence | `read_support` | a junction with < 5 supporting reads (max over the callers' SUPPORT / RE) −0.15 | |
| evidence | `artefact_context` | −0.30 × fraction of breakends (± 50 bp) in segmental duplications − 0.15 × fraction in simple repeats / low complexity / satellites (rebuilt per-element RepeatMasker) | artefact penalty |
| chromothripsis | `ct_interleaving` | largest interleaved junction component ≥ 3 +0.20, ≥ 6 +0.30 | PI criterion 1 |
| chromothripsis | `ct_breakpoint_tier` | intermediate (3–5 breakends) +0.05, extreme (> 5) +0.25 | PI criterion 2 |
| chromothripsis | `ct_cn_oscillation` | any copy-number change +0.10; a run of ≥ 3 segments alternating between two CN states +0.20. Supporting only, never a gate | PI criterion 5 |
| chromothripsis | `ct_clustering` | simulated q ≤ 0.2: +0.10 (descriptive) | PI criterion 7 |
| chromothripsis | `ct_bfb_modifier` | BFB-like (fold-backs ≥ 50% of inversion-type junctions, at least one over a CN gain): the chromothripsis points × 0.5 (× 0.25 if subtelomeric, < 5 Mb from a chromosome end) | PI criterion 8 |
| phenotype | `hpo_match` | optional: ≥ 1 patient HPO term matched by the affected genes' annotations +0.30, ≥ half +0.45 | ClinGen section 4 (phenotype specificity) |
| phenotype | `omim` | optional, **off by default** (needs the lab's licence: `scoring_resources.omim_genemap2`): an affected gene with an OMIM phenotype (mapping key 3) +0.15 | |
| inheritance | `inheritance` | optional (parents in the same run): de novo (absent in both) +0.45; inherited from an unaffected parent −0.30 (affected +0.15); one parent only: 0 | ClinGen 5A / 5D |

**Tiers** (total points; `config/scoring.yaml → tiers`):
`Tier1_high_priority` ≥ 0.99 (the ClinGen "pathogenic" boundary),
`Tier2` ≥ 0.50, `Tier3` ≥ 0, `Benign_likely` < 0.

### Feature details

- **Matching** is the item-3 matcher (`cxsv_matching.SiteIndex.query`)
  everywhere: panel, catalogues and parents. Svtype and contigs must agree and
  both ends lie within 500 bp. A catalogue site or a parent's junction is a
  point (its envelope is itself). There is one implementation.
- **Copy number (criterion 5).** For each locus, the distinct breakends define
  segments (trimmed by 200 bp), plus a 20 kb flank on each side after a 1 kb
  gap. `samtools bedcov -Q 20 -j` gives mean depth. CN = depth / flank
  baseline × the flank's ploidy. A change needs |CN − ploidy| ≥ 0.6. Ploidy:
  autosomes 2; chrX 1 in males outside the CHM13v2 PARs; chrY 1 in males.
  Sex comes from the sample sheet / `patients` config, or is inferred from the
  chrX / autosome flank depth (< 0.75 male, > 0.85 female). Segments < 1 kb get
  no call. The CN profile is reported per call. It drives `gene_dosage`
  (lost/gained genes), criterion 5 and the fold-back test.
- **Clustering (criterion 7).** The chromosome's breakends are those of the
  patient's junctions with no panel carriers (recurrent public / NAHR-hotspot
  SVs are not the patient's breakage), with segmental duplications masked.
  The null is chromosome-intrinsic: the same number of breakends placed
  uniformly on the masked chromosome, 1,000 seeded simulations. The statistic
  is the shortest span of k consecutive breakends vs the locus's span, plus the
  KS distance of the locus's spacings to the exponential of uniform breakage.
  Benjamini–Hochberg q over the run's loci. As the PI's document asks, this is
  **reported as a descriptive statistic** with a small weight, not as a
  diagnostic threshold. A 50 kb-clustered CxSV is clustered by construction,
  so p sits at the simulation floor (1/1001) for most loci.
- **Fold-back / BFB (criterion 8).** Junction orientation comes from the
  merged VCF's ALT brackets:
  - `t[p[` is DEL-like and `]p]t` DUP-like;
  - `t]p]` and `[p[t` are the two inversion-type joins (ShatterSeek's h2hINV /
    t2tINV);
  - a symbolic or sequence-resolved INV stands for both of its joins.

  The four-type balance is tested with a χ² goodness of fit against equal
  proportions (≥ 4 junctions). A **fold-back** is an inversion-type junction
  without a reciprocal (opposite join with both ends within 300 bp) and
  < 30 kb apart (Xing et al. 2019, as in the PI's document). BFB-like =
  fold-backs ≥ 50% of the inversion-type junctions and at least one over a CN
  gain. The modifier lowers only the chromothripsis points, as a confidence
  modifier. Pathogenicity points are untouched.
- **Region dosage (item 9).** The ClinGen gene list gives TS 0 to genes whose
  duplication syndromes are curated as **regions** (Xq28 *MECP2*, 17p12
  CMT1A/HNPP). The region list (`scoring/clingen_region_dosage.tsv`, section 3)
  is scored with the same read-depth calls as `gene_dosage`:
  - consecutive lost (or gained) segments are merged into one run when they are
    at most 2 × `margin_bp` apart (adjacent segments are split at a breakend
    and each trimmed by 200 bp);
  - a region is *contained* when its start ≥ run start − 200 bp and its end ≤
    run end + 200 bp. Contained: the full table points (2A). A gain or loss
    lying inside a large region, or covering only part of it, is *partial*:
    full × factor × fraction covered. ACMG/ClinGen 2B gives a partial overlap
    0 points unless the causative gene or critical region is included; the
    reduced factor (gain 0.25, loss 0.50; losses weigh more because a partial
    deletion of an HI region more often removes its critical gene) is an
    operational choice, as everywhere here;
  - losses are scored with the region's HI score, gains with its TS score;
  - **no double counting:** `region_dosage` adds only what exceeds
    `gene_dosage` (dosage = max(gene, region)); regions are never summed with
    each other. A locus whose genes already earn 0.90 gains at most +0.10 from a
    region.

  Raw values (region id, mode, HI/TS, bp covered / region bp, contained or
  partial, region points) are in `region_dosage_value`; the rule column names
  the best region and the gene points it was compared with. Weights:
  `config/scoring.yaml → weights.region_dosage`; resource:
  `scoring_resources.clingen_regions` (null = feature off).
- **HPO match.** Patient terms (sample-sheet column `hpo_terms` or
  `patients.<sample>.hpo_terms`) are compared with the HPO annotations of the
  affected genes. A patient term T matches when an annotation equals T, is a
  descendant of T, or is an ancestor of T below the roots (`hp.obo` is_a).

## 3. Resources (free sources only)

Built by `acquisition/resources/build_resources.py` (sources in
`acquisition/resources/sources.tsv`). Downloads are kept in
`/mnt/sargasso1/CxSV/resources/_downloads/20261029/` with `SOURCES.tsv`.
Every built file is recorded in `resources/resources_manifest.tsv` (bytes,
sha256, md5, source, version, URL, source sha256, retrieval time, licence).
`make_bundle.sh` verifies the manifest and ships `resources/` and
`resources/scoring/` in the bundle.

| File | Source, version | URL | sha256 (built file) |
|---|---|---|---|
| `repeats.final.bed` | T2T consortium CHM13v2 RepeatMasker 4.1.2p1.2022Apr14, per element (5,590,282 records) | `s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed` | `fb94ad9143cf…` |
| `scoring/clingen_dosage.tsv` | ClinGen gene curation list (GRCh38), file dated 2026-10-28, 1,538 genes | `ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv` | `c52a6c00e3b7…` |
| `scoring/clingen_region_dosage.tsv` | ClinGen region curation list (GRCh38), header date 2026-04-28, retrieved 2026-10-30 (source sha256 `06bd0333e2c9…`), CC0 1.0; 513 regions, **452 lifted to hs1** (see below) | `ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv` | `c57073a02580…` |
| `scoring/clingen_region_dosage.liftover.tsv` | every source region with its liftover status; header records the chain | (built) | `9036d51d396e…` |
| `scoring/gnomad_constraint.tsv` | gnomAD v4.1 constraint (LOEUF = `lof.oe_ci.upper`; MANE Select, else canonical), 17,941 genes | `storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv` | `0a2bcf947072…` |
| `scoring/hpo_genes_to_phenotype.txt` | HPO release v2026-09-01 | `github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-09-01/genes_to_phenotype.txt` | `507a17bff9c4…` |
| `scoring/hp.obo` | HPO release v2026-09-01 (data-version hp/releases/2026-09-01) | same release, `hp.obo` | `93dace952fcb…` |
| `scoring/par.bed` | CHM13v2 PARs (chrX 0–2,394,410 and 153,925,834–154,259,566; chrY 0–2,458,320 and 62,122,809–62,460,029) | `…/T2T/CHM13/assemblies/analysis_set/chm13v2.0_PAR.bed` | `9ba7f1ed5dfd…` |
| external catalogues | CoLoRSdb v1.2.0, HGSVC3 HGSVC2024v1.0, HPRC release2-mc-v2.1, gnomAD-SV v4.1 (lifted), shared junction-site schema; each table verified against its manifest's `output_sha256` before use | docs/EXTERNAL_CATALOGUES.md | `889bf2c0…`, `4015168c…`, `d13b6b53…`, `866b159f…` |

### ClinGen regions lifted to hs1 (item 9)

`build_resources.py` lifts each region with the chain the gnomAD-SV catalogue
liftover uses (UCSC `hg38ToHs1.over.chain.gz`, md5
`578ede17f56d43f595f23d174acfe592` as published in UCSC's md5sum.txt and
checked at build time, sha256 `926d4583eda8…`). Both end bases are lifted with
`acquisition/catalogues/liftover.lift_points` (the catalogue code) and
re-oriented. A region is kept when both ends land on the source chromosome
and the hs1 span is 0.5–2 × the GRCh38 span. When an end base does not lift,
the whole interval is lifted (`liftOver -multiple -minMatch=0.1`). The region
is then kept if ≥ 95% of its bases land on the source chromosome
(`lifted_interval`). The liftOver binary comes from `envs/cxsv-catalogues.yaml`;
the pipeline itself does not need it.

| Status | Regions | of which HI or TS 1–3 |
|---|---:|---:|
| lifted (span within 10%) | 415 | |
| lifted, span changed 10–50% | 32 | |
| lifted from the whole interval | 5 (incl. 17q12 RCAD, HI 3 / TS 3) | |
| **kept in total** | **452** | **68 of 69** |
| no coordinates in the source (`tbd`) | 8 | 1 (19p13.3 CR1, TS 1) |
| an end unmapped | 8 | 0 |
| ends on different contigs | 7 | 0 |
| hs1 span < 0.5 × or > 2 × the source | 38 (37 "population regions", 1 HI 30) | 0 |

16 kept regions are split across more than one chain block in hs1 (QC column
`interval_pieces`; reported, not filtered). Checks: *MECP2* region ISCA-46304
lands at chrX:152,282,217–152,383,941 (101,724 bp, span ratio 1.000), CMT1A
ISCA-37436 at chr17:14,102,392–15,425,871 (ratio 0.999), SMS/PTLS ISCA-37418
at chr17:16,852,790–20,258,555.

The region list has **no** 22q13.3 (Phelan-McDermid, *SHANK3*) or 9q34.3
(Kleefstra, *EHMT1*) region. Those syndromes are curated only at gene level,
so item 9 does not change them: *SHANK3* keeps its gene HI score, and *EHMT1*
(absent from the gene list) keeps its LOEUF fallback.

Downloads are reused: a source missing from today's `_downloads/<date>/` is
taken from the newest earlier download, unless `--refresh` is given. Because
freya's local date was still 2026-10-29, the region list and chain were saved
in `_downloads/20261029/`. Their retrieval time (UTC 2026-10-30T00:58) is in
`SOURCES.tsv` and the manifest. Rebuilding left the sha256 of every earlier
resource unchanged.

Genes are matched **by symbol** to `resources/genes.final.bed`. Its column 4
can hold several comma-separated symbols; each is used. `genes.final.bed`,
`exons.filtered.bed` and `segdup.final.bed` predate this item (UCSC hs1
tracks). Their checksums are in the manifest, but their provenance was never
recorded.

**OMIM** is optional and off by default. It is used only if the lab points
`scoring_resources.omim_genemap2` at its licensed `genemap2.txt`. The
pipeline never downloads it.

### Repeat annotation rebuilt (ROADMAP item 5, known issue)

`repeats.final.bed` held UCSC RepeatMasker "joined" spans. They covered
2.82 Gb (91%) of hs1, against 1.70 Gb (54.9%) for the per-element records.
The old file is kept as `repeats.final.bed.bak`.

**MECP2 re-checked** (gene chrX:152,295,253–152,371,375, 76,122 bp):

| Measure | Old (joined spans) | New (per element) | hs1 soft mask |
|---|---|---|---|
| repeat cover, gene | 83.75% | **50.57%** | 50.44% |
| exons (11,243 bp) | 3,480 bp (31.0%) | **408 bp (3.6%)** | |
| E01 span (chrX:152,320,014–152,349,014) | 100% | 69.9% | 71.4% |

The ROADMAP's "~1.9% soft-masked" could not be reproduced for the gene: the
soft mask covers 50.4% of the gene interval. The finding behind it holds,
though: the joined spans overstated repeats, and the per-element file now
agrees with the soft mask. The repeat feature uses **breakend windows (± 50 bp)**,
not the locus span, and only simple repeats / low complexity / satellites are
penalised. Breakends inside ordinary interspersed repeats (LINE, SINE) are
common in real CxSVs and are not treated as artefacts. `Repeat_Annotation` in
the master table remains a label (all classes the locus overlaps).

## 4. The PI's criteria 1–8: implemented vs deferred

| # | Criterion (PI document) | Status | Where |
|---|---|---|---|
| 1 | Region definition: SV **interleaving** (candidate floor Y ≥ 3–4; alternative ≥ 3 intra + ≥ 4 interchromosomal) | **implemented**: in the classifier (`Max_Interleaved`; `Chromothripsis_like` needs it) and scored (`ct_interleaving`) | `cxsv_classes.interleaved_components`; `cxsv_params.min_interleaved` 3, `interleave_alt_min_intra` 3, `interleave_alt_min_inter` 4 |
| 2 | **Breakpoint count** X: intermediate < 5 vs extreme > 5 | **implemented**: distinct breakends (`N_Breakpoints`/`N_Breakends`), tier in the classifier (`Chromothripsis_like` / `Multi_breakpoint_cluster` need extreme), scored (`ct_breakpoint_tier`). X and Y are kept non-redundant: X counts breakends, Y junctions. 5 itself counts as intermediate | `cxsv_params.extreme_min_breakends` 6 |
| 3 | **Single haplotype of origin** (read-backed phasing) | **deferred** (ROADMAP item 8) | needs read-backed SNV phasing |
| 4 | **Reconstructability** (derivative walk, ≥ 80%) | **deferred** (ROADMAP item 8) | needs multi-breakpoint reads / local assembly and a walk |
| 5 | **Copy-number oscillation**, supporting, never a gate; sex-aware, PAR excluded | **implemented**: read-depth CN per segment, scored (`ct_cn_oscillation`); also drives lost/gained genes | `copy_number` section |
| 6 | **Junction microhomology / templated insertion** from read sequence | **deferred** (ROADMAP item 8) | needs junction read sequence |
| 7 | **Breakpoint clustering** vs exponential under uniform breakage, chromosome-intrinsic null, hotspots masked, descriptive FDR | **implemented**: descriptive, small weight (`ct_clustering`); segdups and panel-public junctions masked | `clustering` section |
| 8 | **Fragment-join balance / fold-back** as a BFB confidence modifier | **implemented**: join-type counts and χ² balance, fold-back detector (Xing 2019), modifier of the chromothripsis points (`ct_bfb_modifier`) | `foldback` section |

Criteria 3, 4 and 6 are the axes the PI expects to adjudicate germline
events. Until they exist, `Chromothripsis_like` and the chromothripsis points
are a candidate tier, not a mechanism call.

## 5. Classifier changes that came with this item (fingerprinted)

The positive control exposed two classifier faults:
- **E12:** a simple inversion was called a CxSV. Duplicate reciprocal INV
  records made C2 fire.
- **Labels:** C5 overrode the type-based labels, so compact events were
  labelled `Chromothripsis_like`.

Both are fixed (`workflow/lib/cxsv_classes.py`; README "CxSV Definition" and
"Complexity Class Labels"):

1. C1–C5 run on **distinct junctions**. Duplicate and reciprocal records are
   collapsed with the junction tables' rule (`cxsv_junctions.collapse`, 300 bp),
   and SVIM's composite inversions are not counted.
2. C1 counts junctions (≥ 3), or ≥ 2 junctions with ≥ 3 breakends and an
   orientation change. This rescues delINVdel, dupINVdup and unbalanced
   reciprocal translocations, whose CxSV status used to rest on the duplicate
   records.
3. `Chromothripsis_like` needs the extreme tier **and** interleaving. Other
   events get type-based labels. `Complex_inversion` is new.

The calling fingerprint changes: the code hash and the new `cxsv_params`
keys. **Every panel release built before 2026-10-29 must be rebuilt.** A
patient run refuses an older release at `check_panel_compatibility`. The
regression's test panel went from fingerprint `ad454c604bdd` to
`cd7e1d194cd4`.

Effect on the item-3 regression samples (11 genomes, 34.4 Mb slices; old vs
new classifier on the same calls): CxSV loci 198 → 185. 15 loci were lost:
mostly two DEL records that had counted as ≥ 3 breakpoints through duplicate
records, plus E12. 2 were gained: an unbalanced BND pair on chr7 in two
genomes.

## 6. Validation

### Positive control (`tests/lab/pos_control_regression.sh`, fresh workdir, `RERUN=1`)

> **Current control (since 2026-12-13): host HG00318.** The runs in this subsection used the
> first host, BOC_3559, and are kept as dated records. Current result (panel-v1.4, fixed bundle
> `cxsv-bundle-20261214-1d7222b69ccd`, deleted 2026-12-15, scores reproduced byte for byte by the patient
> bundle `cxsv-bundle-20261215-cbe4ac1ec748`; HG00318 left out of panel matching, section 6g): 1,234 loci,
> 17 Tier 1 / 11 Tier 2 / 25 Tier 3 / 1,181 Benign_likely, 0 off-target Tier 1, 87/87 junctions
> exact, 12 of 13 designed high-priority events at Tier 1 (L02 Tier 2, 0.97, through a common host
> breakend 32 kb away); ten-slice regression 13/13 PASS, 41/41 exact. Details:
> [POSITIVE_CONTROL.md](POSITIVE_CONTROL.md), section "Current host: HG00318".

Run 2026-10-29 on freya: workdir `/home/minknow/scratch/cxsv_item5_regression`,
10 ONT backgrounds, 16 regions (34.4 Mb), panel rebuilt with the new
fingerprint. Release `TEST-posctrl-slices-20261028-cd7e1d194cd4` (test). The
run took 785 s. Every hard requirement holds:

- E12 is no longer a CxSV, and `known_failures.tsv` is empty.
- E01–E11 and E13 keep their detection and privacy verdicts; E13 is public
  with 3 carriers.
- E01–E09 are all Tier 1 (1.37–2.74); E10 (0.33, Tier 3) and E13 (−1.15,
  Benign_likely) score below them.
- E11 and E12 are not scored.
- The rerun gave byte-identical scoring outputs.

Full table: docs/POSITIVE_CONTROL.md.

**Re-run with region dosage (item 9).** Run 2026-10-30 on freya
(`RERUN=0`, fresh workdir `/home/minknow/scratch/cxsv_item9_regression`, 10
backgrounds; 963 s). 13/13 events PASS and `known_failures` is empty. All
28 scored loci keep every earlier column byte-identical to the item-5 run;
only the two `region_dosage` columns are new. **No total changed.** Region
overlaps of the planted events:

| Event | Region | Mode | Covered / region | Region points | gene_dosage | region_dosage |
|---|---|---|---|---:|---:|---:|
| E01 (*MECP2* dup-trp-dup) | ISCA-46304 Xq28 (*MECP2*), TS 3 | gained | 28,601 / 101,724 bp (28.1%), partial | 0.07 | 0.90 | 0.00 |
| E02 (*NF1* delINVdel) | ISCA-37431 17q11.2 NF1 microdeletion, HI 3 | lost | 9,275 / 1,157,826 bp (0.8%), partial | 0.00 | 0.90 | 0.00 |
| E03 (*PMP22* dupINVdup) | ISCA-37436 17p12 CMT1A/HNPP, TS 3 | gained | 9,676 / 1,323,479 bp (0.7%), partial | 0.00 | 0.90 | 0.00 |
| E04–E13 | none | | | | | 0.00 |

One host locus (chr4:1,332,557–1,439,160, Benign_likely, −0.49) touches
ISCA-37429 (HI 3) with a 1,449 bp loss (0.1%), which earns 0.00.

**The planted duplications do not contain their curated regions**, so E01 and
E03 receive no triplosensitivity points under the rule. E01's three gained
segments (CN 2.9, 3.8, 3.1) span 28.6 kb inside *MECP2* (76 kb), within the
102 kb region. E03's two gained segments (4.6 kb and 5.1 kb, CN 3.0 and 3.2)
sit inside *PMP22*, in the 1.32 Mb CMT1A region. In both, partial credit
(0.07 and 0.002) stays below the 0.90 the genes already earn by being broken
(HI 3). The rule was not loosened to make them score. Applied to the same
lifted regions, a hypothetical gain covering either whole region scores 1.00,
which gives region_dosage +0.10 over a 0.90 gene.

![E01 and E03 gains vs the curated regions](figures/item9_E01_E03_region_overlap.png)

*Read-depth copy-number segments of the best-scoring locus of E01 (a) and E03
(b) on the control (n = 1 genome), against the lifted ClinGen region and the
gene (genes.final.bed). Orange: CN gain (|CN − 2| ≥ 0.6); grey: unchanged.
Points follow config/scoring.yaml defaults.*

![Positive-control score breakdown](figures/pos_control_score_breakdown.png)

*Feature contributions of each planted event's best-scoring CxSV locus
(n = 1 control genome; 10-genome test panel; config/scoring.yaml defaults).
Positive points push to the right, penalties to the left; the diamond is the
total; dashed lines are the Tier 2 (0.5) and Tier 1 (0.99) thresholds.*

What the features show on the control:

- **Copy number (criterion 5) recovers the designed dosage of every event
  with segments ≥ 1 kb:**
  - E01: CN 3,4,3 (duplicated B, triplicated C, duplicated D; female, inferred
    from depth);
  - E02: 1,2,1 (deletions flanking the inversion);
  - E03: 3,2,3 (duplicated A and C);
  - E07: 1 (the 2 kb junction deletion on chr2);
  - E09 and E10: losses at the deleted fragments.
- **Fold-backs (criterion 8)** flag E01 (MECP2, subtelomeric, CN gain) and
  E03 (PMP22, CN gain) as BFB-like. Their chromothripsis points are reduced.
  These are the two replication-based inverted-duplication designs.
- E09 (the only designed chromothripsis) has an interleaved component of 10
  junctions, 13 breakends and a balanced join-type mix (χ² p 0.22). It is the
  only `Chromothripsis_like` call.
- No planted event matches any catalogue. Of the 16 host loci outside the
  events (12 public, 4 shared_junctions in the panel), 11 are contained in
  ≥ 1 catalogue, with max AF 0.45–0.83. 15 of the 16 are Benign_likely; the
  remaining one is Tier 1 (section 7).

### Synthetic (CI)

Since item 10 the synthetic patient also carries PARTIAL (chr20:1.100-1.126 Mb,
COMMON's shape) whose deletion is in panel1 and whose duplication is in panel2
as simple SVs: it must be `shared_junctions` with 0 carriers and get exactly
the graded points for its matched fraction (2/3 junctions seen -> -0.78).

`tests/synthetic/run_synthetic.sh` (stand-in scoring resources and a
synthetic catalogue SYNCAT):

- PRIVATE ranks 1, Tier 1, total 2.65 (gene_dosage +0.90 for the HI-3 stand-in
  gene, hpo_match +0.45, panel_privacy +0.30). Its 3 kb duplication fully
  contains the stand-in TS-3 region SYN-R1, which is worth 1.00, so
  region_dosage adds +0.10 over the gene's 0.90.
- COMMON (public, contained in SYNCAT 3/4) scores −0.59 and RARE −0.85, both
  Benign_likely.
- Feature points add up to every total, and the catalogue table verifies.

## 6b. Graded privacy for partly matched loci (roadmap item 10)

**Rule** (`weights.panel_privacy.graded`, on by default):

    points = shared_junctions + (public - shared_junctions) x w(f)        (0 + (-1) x w(f))
    f      = Panel_Junctions_Seen / Panel_Junctions
    w(f)   = 0 for f <= 0.55, 1 for f >= 0.70, linear in between

Only `shared_junctions` loci change: some of their junctions occur in the
panel, but no panel individual carries >= 0.75 of them. `f` is the item-3
matcher's own quantity (junctions with at least one panel carrier, same
500 bp / INS 0.5 rules); private (f = 0) and public loci keep their points.
`enabled: false` restores the flat 0. `shape: power` (w = f^k) is also
implemented. The report shows `k/n junctions seen` and the ramp arithmetic.

**Calibration (panel only; the positive control is a check, never an input).**
Code and step order: `calibration/graded_privacy/README.md`. Every one of the
1,619 panel genomes (1,582 individuals) had its own 1,586,131 CxSV loci scored
by the unchanged `score_cxsv.py` against panel-v1.0 with its whole family
removed (leave-one-family-out, LOFO; primary) and with only its own
individual removed (LOIO). Families come from the 1kGP 3,202 pedigree and the
phase-3 sample-info relatedness columns: 1,242 panel families, 621 individuals
with at least one panel relative; 13 individuals appear in neither source
(treated as unrelated). Leave-out subtracts the left-out carriers from the
released carrier table at query time; callability counts drop them too.

- Under LOFO, 108,606 loci (6.8%) are `shared_junctions` and 6,591 private.
  Their matched fractions cluster near 1 (70% have f >= 0.70): mostly loci
  made of common SVs that no single genome carries together.
- Before item 10, a healthy genome had **0.84 Tier-1 calls** (panel privacy
  only; 0.71 with the catalogue feature); 1,027 of the 1,364 Tier-1 calls
  were `shared_junctions`. With the chosen rule: **0.47** (0.46 with the
  catalogues); genomes with any Tier-1 call 36.6% -> 16.6%; Tier 2 7.0 -> 4.5.
  LOIO gives the same picture (0.84 -> 0.47). These panel-only figures are
  re-computed by the sweep from the scorer's 2-decimal output.
- Re-scoring all 1,619 genomes with the item-10 scorer itself (as deployed,
  catalogue feature included): Tier-1 calls 1,145 -> 740 (0.71 -> 0.46 per
  genome, LOFO; LOIO 1,140 -> 735); genomes with any Tier-1 call 28.5% ->
  15.4%; no locus moves up a tier, and only `shared_junctions` loci change
  points.
![Tier-1 calls per healthy genome and chance-demotion risk across the candidate rules](figures/item10_fig_tier1_vs_parameter.png)

Results tables: `calibration/graded_privacy/results/` (chosen parameters,
sweep curve, strata, stability, exact re-scoring, shortcut check,
positive-control check).

- Chance matches: moving every panel locus 1-5 Mb and matching it again,
  28% of the shifted loci share junctions with panel sites. A penalty that
  fires at low f therefore demotes real private events too. The guard: on the
  327 private Tier-1 loci of healthy genomes, the chance that a shifted-locus
  match pushes them below Tier 1 is 4.4% under the old rule (the private bonus
  is lost) and **5.3%** under the chosen rule (limit: +1 point). The
  unconstrained minimum (any shared junction = full public penalty) gives
  0.22 Tier-1 calls per genome but 10.2% chance demotion.
- Selection: the lowest Tier-1 rate within that limit, then the lowest
  demotion risk among rules within 2% of it; 215 candidate rules (200 ramps, 10 f^k, 5 1-(1-f)^k; the grid of 216 also holds the current rule as baseline)
  on two fraction definitions. The best-individual fraction gave 6% more
  Tier-1 calls, so the scorer's matched fraction is used. Stable on held-out
  halves of the families and leaving out each superpopulation (the rule chosen
  on the training part is ramp 0.55-0.70 or 0.55-0.65 every time).
- Residual Tier 1 after the rule: 327 private, 431 shared_junctions (95% with
  f <= 0.55), 10 public loci; mostly BND_cluster, CN_plus_orientation_change,
  Nested_SV and DEL+INV, driven by gene dosage. Tier-1 rates rise with
  coverage (>= 30x: 1.50 -> 0.89) and are highest on 1kGP-LRSC R10 (2.41 ->
  1.62); genomes below 5x (23) have 0.09 before and after.
- Leave-out shortcut vs a true rebuild (`validate_rebuild.sh`):
  `build_panel_sites.py` rerun without the family for 3 families (a trio, a
  pair, a singleton; 6 genomes, ONT and PacBio, 5,957 loci). Status identical
  for 5,954 loci; the 3 that differ (site envelopes shift when members leave)
  are Benign_likely either way; carrier counts differ for 128 loci; no tier
  differs.
- Check on the positive control (never used for tuning). The *EHMT1* host
  locus on the 10-background regression: 5/7 junctions seen (f = 0.71) ->
  -1.00 -> total 1.00 -> 0.00, Tier 1 -> Tier 3. Against the full panel-v1.0
  the same locus is public (14 carriers) under both scorers. E01-E13: no change
  of class, privacy verdict, score or tier, on the fresh regression
  (`RERUN=1`, 13/13 PASS, rerun byte-identical) or scored against the full
  panel (`tests/lab/score_pos_control_full_panel.sh`; E01-E10 are private
  there; E13 is private because its carriers exist only in the regression's
  spliced backgrounds, so its "public" expectation cannot hold against the real
  panel, under either scorer).
- Caveat: read depth was measured only for loci that are not public under
  leave-out (the loci a privacy rule can change). Public loci therefore lack
  copy-number features in 1,515 genomes; on the 104 genomes measured in full,
  public loci add 0.09 Tier-1 calls per genome under every rule.

## 6c. Literature match (roadmap item 11; annotation, no points)

When `literature_set.root` in `config/scoring.yaml` points at a literature set
(acquisition/literature, docs/LITERATURE_SET.md), rule `literature_hits`
(`workflow/scripts/match_literature.py`) labels each locus:

- `event`: at least 75% (`min_event_fraction`) of one published event's
  junctions are matched.
- `junction`: at least one junction is matched.
- `region`: reciprocal overlap of at least `region_min_overlap` (0.5) with a
  published hs1 region.
- `none`.

A junction matches when svtype and both contigs agree and each end is within
500 bp, 10 kb or 50 kb for sequence-resolved, approximate or region-level
literature junctions. The label and the matched events appear in
`cxsv_scores.tsv` (`Literature_Match`, `Literature_Events`) and in the report.
Score, tier and status do not change. Bundles built with
`make_bundle.sh --literature` turn it on. The root is null otherwise.

## 6d. Library QC and conservative mode (roadmap item 14)

Every patient run checks the library before scoring (docs/LIBRARY_QC.md). The check
does not depend on CxSV discovery or scores and is not part of the calling
fingerprint.
- **Flag.** SVIM-only BND/TRA and SVIM-only records per Gb of sequence (from
  `merged_sv.vcf`) are compared with the healthy panel genomes of the same platform
  group after a coverage adjustment. FLAG when either robust z > 6
  (`config/library_qc.yaml`). The supplementary-alignment fractions of reads over 20
  fixed windows are reported with it.
- **Group.** The calibration group comes from the sample sheet (`qc_group`) when set,
  else from the alignment header, else from the reads' base-quality profile, else
  the platform default. The report says which (docs/LIBRARY_QC.md section 4a).
- **Report.** The flag, group and metrics head every score report.
- **Conservative mode** (default on, PI decision 2026-11-05) acts only on a FLAGged
  library. A Tier-1 locus stays Tier 1 when more than half of its junctions are
  called by >= 2 callers or at least one copy-number segment changed; otherwise it
  is reported as Tier 2. Points and the total are unchanged, and column
  `Library_QC_Gate` says why.
- **Demotions are explicit.** The report says how many loci were demoted and lists
  them in "Library QC: loci demoted by conservative mode". A FLAGged library without
  any Tier-1 locus reads "no Tier-1 locus to gate".
- **Panel release in the header.** The report names the release id, whether it is a
  test release, and the sha256 of its `release_manifest.tsv`.
- **Effect.** On the 24 flagged panel genomes, Tier 1 went from 168 to 55. Every
  positive-control event stays Tier 1 with the mode forced on.

## 6e. panel-v1.3 scoring and report changes (roadmap item 16 c, e, f, h, l)

Not fingerprinted: re-scoring and a LOFO rerun, no panel rebuild (docs/PLAN_panel_v1.3.md).

- **Tier ceiling for public loci (16e, PI decision D1).** `tier_ceiling_by_status:
  {public: Tier2}` in `config/scoring.yaml`. The tier from the points is computed
  first (`Score_Tier`); a locus whose panel status is `public` is then reported at
  most as Tier 2. The points are unchanged. The report and the `Tier_Ceiling` column
  say "capped at Tier 2: seen in N healthy panel individuals". Motivating case:
  BOC_2057 chr11:1,465,980–1,509,727 (*BRSK2*), 65/1,582 carriers, 1.06 points. A
  `scoring_params.json` without the key (older runs, calibration scripts) gets the
  same default (`score_cxsv.DEFAULT_TIER_CEILING`); `{}` switches it off.
- **Type-agnostic caller agreement (16h).** SURVIVOR merges records of one SV type,
  so one deletion called DEL by Sniffles2 and INV/BND by SVIM became two
  single-caller junctions (BOC_4433 *NF1*: 0/2, −0.10). Now each kept junction is
  supported by its own callers plus those of every junction of the locus (composite
  records included) whose two breakends lie within `caller_agreement.tolerance_bp`
  (null = `panel_match.tolerance`, 500 bp) of its two breakends, in either order
  (`cxsv_scoring.junction_callers`). The library-QC conservative gate counts
  multi-caller junctions the same way.
- **One sex source (16c).** The flank-depth `infer_sex` (0.75 / 0.85) is removed.
  Ploidy for locus copy number is the copy-number track's ploidy sex
  (`cn/stats.json` `sex`, from `cxsv_cn.call_sex`); the sample-sheet sex is reported
  and compared, and used only when a run has no copy-number track. The score report
  has a section "Sample QC and sex check" with `sex_call`, `x_ratio`, `y_ratio`; an
  ambiguous call prints "possible sex-chromosome aneuploidy or mosaicism; chrX/chrY
  copy-number calls unreliable", and a sheet sex that disagrees with a male/female
  call is flagged.
- **Depth-noise gate (16f, PI decision D3).** `depth_noise` in `config/scoring.yaml`:
  the CN segmentation sigma of the sample (`cn/stats.json` `sigma`) against a
  per-PoN-stratum threshold `sigma_max[stratum]`. Above it the report prints
  "Depth noise high: copy-number-derived calls unreliable", and a Tier-1 locus built
  or classed by the copy-number track (`CxSV_Criteria` `CN_linked;…` or a class in
  `cn_classes`) stays Tier 1 only with more than half of its junctions multi-caller
  (read depth does not count as support); otherwise it is reported as Tier 2 with its
  points unchanged (`Depth_Noise_Gate` column). The thresholds are **placeholders
  (null = not calibrated, gate inactive, the report says so)** until the panel-v1.3
  design check sets them from the panel distribution per stratum.
- **New score columns** (appended after the feature columns): `Score_Tier`,
  `Tier_Ceiling`, `Depth_Noise_Gate`, `CN_Derived`. Order of the tier decisions:
  points → ceiling → library-QC gate → depth-noise gate.
- **Clinician report (16l).** Rule `clinician_report` (workflow/rules/clinician_report.smk)
  writes `report/<sample>.clinician_report.{docx,pdf}` and the Tier 1 points graphic
  `report/<sample>.tier1_points.png` from the run's outputs only
  (`workflow/scripts/clinician_report.py`, `workflow/lib/cxsv_report_figure.py`; prose
  in `config/clinician_report.yaml`). Sections: header (bundle, panel release,
  fingerprint), result box, sample quality (coverage, read length, library QC, sex
  check, depth noise, panel compatibility), every Tier 1 locus in full with every
  non-zero feature, the Tier 1 points graphic (manuscript Figure 3c/3d style; at most
  `figure_max_rows` loci, a note when there is none), a Tier 2 table, Tier 3 /
  likely-benign counts, what the tiers mean, limitations and the research-use footer.
  It needs python-docx and reportlab, which come from PyPI with hashes
  (`envs/cxsv-pipeline.pip.txt`): **the container image changes in panel-v1.3**.

## 6f. Non-reference contig quarantine (ROADMAP item 18; PI decision 2026-11-13)

Sniffles2 2.8.1 writes some BNDs near the chrY PAR with the ALT mate contig `chrN` while
`CHR2=chrY`, and SURVIVOR keeps `chrN`. The calling code (fingerprinted) is unchanged; the
scorer (`score_cxsv.py`, `cxsv_scoring.quarantine_nonreference`; not fingerprinted) checks every
locus against the reference `.fai` before any feature is computed:

- a locus whose contig is not a reference contig, or whose junctions **all** have a breakend
  on one (record contig, junction breakend contigs or BND ALT mate contig), is **removed** from
  scoring and tiering;
- in any other locus, the junctions with a non-reference breakend are **dropped** from the
  scoring pool and the locus is scored on the rest.

Both are listed in `scoring/quarantined_loci.tsv` (action `removed` / `junctions_dropped`) and
counted in one line, "Quarantined (non-reference contig)", of the score report (summary and
Sample QC section) and of the clinician report's QC table. Bundle validation check 10
(`tests/lab/check_locus_ids.py`) fails on any scored or reported locus id that is not
`contig:start-end` on a reference contig with `0 <= start < contig length` and
`start < end <= contig length + 1` (end = length + 1 is the unclamped BND window at a contig's
last base, accepted for panel-v1.3 by decision 22 and fixed in calling code in v1.4, ROADMAP item 19).

Effect on panel-v1.3: none of the 336 healthy-LOFO Tier 1 loci touches a non-reference contig.
608 LOFO loci touch one (129 removed: all Benign_likely or Tier 3; 479 lose junctions: 467 Benign,
10 Tier 3, 2 Tier 2); re-scored with the quarantine (366 genomes), Tier 1 is unchanged (118 -> 118; 4 Benign_likely<->Tier 3 changes; BH q-values of the clustering criterion shift slightly because removed loci leave the test set) (see
docs/panel_v1.3/README.md). Nine test genomes: BOC_5883 loses `chrN:62452837-62454007` (Benign)
and `chr17:0-5037000` (public CN_linked_loss, Tier 2, whose only junction is the artefact);
five loci in five genomes lose one junction each.

## 6g. Panel exclusion (`panel_exclude_individuals`; PI decision 2026-12-13)

A positive control built on a genome that is itself a panel member (the HG00318 control,
docs/POSITIVE_CONTROL.md) would find its own host's rearrangements in the panel. The patient
option `panel_exclude_individuals` (config/patient.yaml, default `[]`; not fingerprinted) scores
a run **as if the listed individuals were not in the panel**, with the leave-one-out rules of the
item-10 calibration (`calibration/graded_privacy/leaveout_status.py`, section 6b):

- **Junction and locus matching** (`classify_patient_cxsv.py --exclude-individuals`): the released
  junction sites are matched as before, but the excluded individuals are removed from every
  matched site's carriers (`cxsv_matching.ExcludingIndex`, shared with the calibration). So they
  no longer count in `Panel_Carriers` / `panel_carriers`, `Panel_Junctions_Seen`,
  `Panel_Best_Junction_Fraction`, the platform and superpopulation breakdowns or the
  informational `Panel_Region_Carriers` / `Panel_Hotspot`. `Panel_Status` and `panel_status`
  follow from those counts.
- **Denominators:** they are removed from `Panel_Individuals` (and thus from `Panel_Carrier_Freq`)
  and from `Panel_Callable` / `panel_callable`.
- A junction's `panel_af` is `.` when a matched site counted an excluded carrier, because the
  released allele frequency includes them.
- Every id must be an individual of the release's `panel_individuals.tsv`. The workflow stops
  when it is parsed otherwise, so a typo cannot exclude nobody without notice.
- **Stated in the outputs:** `scoring/scoring_params.json` gets a `panel_exclusion` block (ids,
  panel size before and after, copy-number handling, below). The score report gets a
  "panel exclusion" line under the panel-release line, and the clinician report gets a
  "Panel exclusion" row in its QC table plus "(N left out)" next to the background-panel size.
- **Default:** with the option empty none of this appears, and every output is byte-identical to
  a run without the option. Checked on the synthetic run (main c0c95bd vs this change: all status,
  score, feature and catalog-hit tables identical; the other differences are run timestamps, the
  release's git `dirty` flag (the change was tested uncommitted) and the release-manifest sha256
  that both feed) and on real data (HG00318's own panel-v1.3 loci: all four classifier outputs
  identical).

**Copy-number 'public' labeling is not covered by the option.** A copy-number-linked candidate
whose segments are all seen in other panel genomes is dropped as `public_cn` before it becomes a
locus. That decision is made in fingerprinted code (`scripts/cn_linkage.py`, rule
`sample_cn_linkage`), which leaves out only the **sample's own `individual_id`** (sample-sheet
column). Changing it would change the calling fingerprint, so this option does not touch it.
For a control on a panel genome, set the control's sample-sheet `individual_id` to the host's
panel id: copy-number counting then leaves the host out too. The report says which case applies
("copy-number public labeling leaves out the same individual" or "... still counts <ids>").
Two smaller gaps remain, both in fingerprinted code:

- The host's library stays one of the PoN libraries of its stratum (HG00318: 1 of 235
  `ONT_LRSC_R10` PoN members), so its depth is one of the 235 values behind the per-bin PoN
  median.
- Listed individuals other than the sample's own `individual_id` still count in copy-number
  public labeling.

For the HG00318 control the copy-number gap is small. HG00318 has 11 segments in panel-v1.3's
`cn/panel_cn_segments.tsv`, and none overlaps the simulation window of any of the 17 planted
events (E01–E13, L01–L04). The nearest is 2.54 Mb from E07. The host's segments can affect only
the host's own copy-number candidates, and only if `individual_id` is not set to HG00318.

**Validation** (2026-12-13):

- *Against the calibration* (`calibration/graded_privacy/check_panel_exclusion.sh`): HG00318's
  own 1,207 panel-v1.3 CxSV loci (33,253 junctions) were classified as a patient against the
  panel-v1.3 release. Without the option, all 1,207 are
  public. With `HG00318` excluded, 1,013 are public, 191 shared_junctions and 3 private, and
  `Panel_Individuals` is 1,581 instead of 1,582. Every column (`Panel_Callable` aside) is
  identical to `leaveout_status.py` LOIO for that genome, with 0 differing cells over all loci
  and junctions. `Panel_Callable` drops by 1 at 966 loci. At the other 241, HG00318's own mask
  is not callable at every junction.
- *Unit tests:* `tests/unit/test_panel_exclusion.py` covers several cases. A locus whose only
  carrier is excluded becomes private. Excluding one of two carriers keeps a locus public with
  one carrier. The callability denominators drop. An empty option is byte-identical. An unknown
  id stops the run. The report lines appear only when the option is set. None of the touched
  files is in `CALLING_CODE`.
- *Synthetic CI test:* `tests/synthetic/check_panel_exclude.sh` runs a second synthetic patient
  run with `panel_exclude_individuals: [panel2]`. RARE (panel2's alone) becomes private, COMMON
  stays public with 2 carriers, and `Panel_Individuals` and `Panel_Callable` are 2. The CxSV
  master and junction tables and the calling fingerprint match the default run, and the
  exclusion is stated in all three reports. An unknown id is refused at parse time.
- The calling fingerprint is unchanged: aa64baf08272 (panel-v1.3) for main and for this change.

## 6h. Gene dosage across a copy-number step (PI decision 2026-12-14)

*Finding.* The HG00318 positive control on panel-v1.4 (bundle 39988f3) scored event L01, the
*PLP1* duplication-triplication on chrX, 0.72 (Tier 2); the earlier BOC_3559-host control on
panel-v1.3 had scored it 1.53 (Tier 1). With this fix it scores 1.72 (Tier 1). At 52x the
copy-number track split the gain into adjacent 3- and 4-copy segments, and the step
(chrX:102,226,000) lies inside *PLP1* (chrX:102,223,462-102,239,585). The gene rule needed a
gene to lie wholly inside **one** gained segment, so *PLP1* was neither gained nor broken and
lost its TS 3 points (+1.00). Region dosage already merged adjacent segments into runs; gene
dosage did not.

*Rule* (`cxsv_scoring.affected_genes`, called by `score_cxsv.py`). Adjacent same-direction
depth segments are merged into runs with `merge_runs`, the region-dosage rule: segments on the
same chromosome at most 2 x `margin_bp` (400 bp) apart. Any copy-number states with CN above
ploidy form one gained run, and CN 1 and CN 0 form one lost run. A gain next to a loss, or two
gains separated by a copy-neutral segment, are not merged. A gene's mode is the first that
applies:

1. wholly inside a lost run (+/- `margin_bp`): **lost**;
2. wholly inside one gained segment: **gained** (the rule before this change);
3. a breakend inside the gene: **broken**;
4. wholly inside a gained run: **gained**. A gene already *broken* by step 3 becomes gained
   only when its TS points exceed its HI-broken points, so a gene that is both duplicated
   and disrupted is scored by the larger of the two; ties keep *broken*.

Points depend on the mode only, not on the copy-number level, so a duplication and a
triplication of a TS 3 gene both earn +1.00, and no run minimum or majority segment needs to
be chosen. *lost* is placed ahead of *broken* because `hi_lost` >= `hi_broken` at every HI
score (LOEUF points are the same for both), so the change to *lost* never lowers a gene's points.
With no adjacent segments the rule is the single-segment rule exactly. With adjacent segments
the set of affected genes only grows, and no gene's points drop
(`tests/unit/test_gene_dosage_runs.py`, including a randomized check). The affected-gene set
also feeds the gene count, HPO and OMIM features.

*Effect on saved panel-v1.4 runs.* `score_cxsv.py` was re-run standalone on the saved inputs
in the bundle SIF, old and new scorer on identical inputs
(`calibration/gene_dosage_runs/rescore_standalone.py`; the old scorer reproduced every saved
`cxsv_scores.tsv` byte for byte). In the HG00318 full genome, L01 (chrX:101752000-102494000)
goes from 0.72 Tier 2 to 1.72 Tier 1 (`gene_dosage` 0.00 to 1.00, *PLP1* gained), and no
other locus changes. In the nine test genomes no total or tier changes. Thirteen loci in six
genomes relabel a gene from broken to lost (a breakend at a CN step inside a loss) with no change
in any feature's points, and three genomes are byte-identical. Per-locus table:
`calibration/gene_dosage_runs/README.md`.

*Through the fixed bundle* (`cxsv-bundle-20261214-1d7222b69ccd`, validated 20/20, deleted 2026-12-15; record
`patient_test_runs/dosage_fix_v14_20261215`). The full HG00318 control changes only L01
(1.72, Tier 1; 12 of 13 designed-top events at Tier 1, 0 off-target Tier 1). The ten-slice
regression and the nine test genomes keep every tier. The healthy LOFO is unchanged (0.1705
Tier 1 per genome, 0 tier changes, no new false positives). Details:
`calibration/gene_dosage_runs/README.md`.

`score_cxsv.py`, `cxsv_scoring.py` and `config/scoring.yaml` are outside `CALLING_CODE`. The
calling fingerprint stays aa64baf08272 (panel-v1.4), so the change needs re-scoring only.

## 7. Known limitations and open findings

- **The ClinGen gene list underserves duplications here.** The 2026-10-28 file
  gives TS 0 for *MECP2* and *PMP22*, the classic duplication genes, while
  listing a TS disease id. It does not list *EHMT1* at all. The region list
  (item 9, `region_dosage`) now scores duplications of the *MECP2* and CMT1A
  regions. The rule needs the **whole region** gained, though, and the
  control's planted duplications are intragenic, so they earn no region points
  (section 6). Kleefstra (9q34.3) and Phelan-McDermid (22q13.3) are not
  curated as regions. On the control, *EHMT1* is still scored through its
  LOEUF (0.16).
- **Region rule, open choices.** ClinGen 2A also gives full points when the
  region's *causative gene* or critical region is fully contained, even if the
  rest of the region is not. The region list does not name a causative gene in
  a parseable field ("includes X" is descriptive), so this is not implemented.
  Neither is ClinGen 2F (a loss inside an established benign region,
  HI 40): population frequency is handled by the privacy features. Both are
  candidates for the PI.
- **Resolved by item 10: one host locus reached Tier 1.** chr9:150,076,936–150,111,418
  scored exactly 1.00 on the 10-background regression: an 11-breakend DEL/DUP
  cluster breaking *EHMT1*, `shared_junctions` (5 of 7 junctions seen in the
  panel). Partly matched loci now get the graded penalty, tuned on the panel
  (section "Graded privacy"), and the locus falls below Tier 1.
- **Partial catalogue matches are still not penalised.** The graded rule acts
  on the panel's matched fraction only. Catalogue containment (≥ 0.75 of the
  junctions) is unchanged: the catalogues share individuals with the panel
  (HPRC, HGSVC3 and CoLoRSdb contain 1kGP genomes), so a partial-catalogue rule
  cannot be calibrated by leave-out on the panel without leakage. Candidate for
  the PI.
- Criterion 7 is at its simulation floor for nearly every locus (see above).
  It is descriptive.
- On the regression slices, the chromosome breakend sets cover only 34 Mb, so
  clustering statistics there mean nothing outside the test.
- Translocation partner chromosomes contribute genes and copy number. A locus
  is still defined per chromosome, so a two-chromosome event appears as two
  loci with the same genes (E07: both loci 1.60).
- Criteria 3, 4 and 6 are deferred (ROADMAP item 8).
- **Records longer than 500 kb are not part of any locus** (roadmap item 13,
  docs/OVERSIZED_CLUSTERS.md): a real large rearrangement contributes only its
  local junctions to the loci at its ends, and its genes are not counted. Letting
  such a junction into a locus (`long_span_rule: breakends`) made the scorer count
  genes and read depth over its whole interval (up to 129 Mb) and raised healthy
  Tier 1 from 0.196 to 0.371 per genome, against 0.237 with the records left out.
  Scoring long junctions by their breakends only would be needed before they can
  be let back in.
- **SVIM-only low-quality breakend records are not part of any locus**
  (`single_caller_bnd_rule: svim_lowq`, 2026-11-05, docs/R10_EXCESS.md). With
  the item-13 rule alone, healthy Tier 1 on the full panel rose to 0.851 per
  genome (R10 3.91): genomes with chimeric libraries carry thousands of SVIM-only
  BND/TRA records at QUAL 5 that clustered with real deletions into BND_cluster
  loci. Leaving out SVIM-only BND/TRA with QUAL < 10 gives 0.251 (R10 0.320)
  with the scoring weights unchanged. Three genomes stay noisy (HG01879, HG00268,
  HG01867; not addressed).

## 8. Changing the scoring

- Edit `config/scoring.yaml`, or put a `weights` / `tiers` / `scoring_resources`
  overlay in the site config. Then rerun the patient workflow: only the
  scoring rules rerun.
- Patient information goes in the sample sheet (`sex`, `hpo_terms`, `mother`,
  `father`, `parents_affected`) or under `patients.<sample_id>`.
- Parents must be samples of the same patient run. Their junction tables are
  matched with the panel matcher (≥ `panel_match.min_junction_fraction` of
  the locus's junctions).
