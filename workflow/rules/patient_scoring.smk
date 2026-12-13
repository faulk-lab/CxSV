# ═══════════════════════════════════════════════════════════════════════════════
# PATIENT — EXTERNAL CATALOGUE HITS AND SCORING  (roadmap items 4 and 5)
#
# Not fingerprinted: neither step decides which loci exist. Settings in
# config/scoring.yaml (docs/SCORING.md, docs/EXTERNAL_CATALOGUES.md).
#
#   private/cxsv_catalogue_hits.tsv     per locus: junctions matched / total, max AF,
#                                       contains yes/no for every catalogue
#   private/junction_catalogue_hits.tsv per locus junction: matched sites, max AF
#   private/catalogue_check.tsv         every catalogue table verified against its manifest
#   scoring/locus_segments.bed, scoring/locus_depth.tsv   read depth of locus segments
#   scoring/scoring_params.json         the weights, tiers and patient info used
#   scoring/cxsv_scores.tsv             ranked loci with every feature's value and points
#   scoring/cxsv_score_features.tsv     the same in long format
#   scoring/cxsv_score_report.md        human-readable per-call report
#   private/cxsv_literature_hits.tsv    per locus: match to the curated literature set of published
#                                       pathogenic germline CxSVs (item 11; annotation only, no points;
#                                       only when config literature_set.root is set)
# ═══════════════════════════════════════════════════════════════════════════════

import csv as _csv
import json as _json

CATS = config.get("external_catalogues") or {}
CAT_MATCH = CATS.get("match", {})
SCORING_RES = config.get("scoring_resources") or {}
CN = config["copy_number"]
LIT = config.get("literature_set") or {}
LIT_MATCH = LIT.get("match") or {}


def catalogue_specs():
    """[(name, version, table, manifest)] from external_catalogues.root/tables."""
    root = CATS.get("root")
    if not root:
        return []
    out = []
    for t in CATS.get("tables") or []:
        d = os.path.join(root, t["name"], t["version"])
        out.append((t["name"], t["version"], os.path.join(d, f"{t['name']}.{t['version']}.junction_sites.tsv.gz"),
                    os.path.join(d, f"{t['name']}.{t['version']}.manifest.tsv")))
    return out


def scoring_resource_files():
    return {k: v for k, v in SCORING_RES.items() if v}


def patient_info(cohort, sample):
    """sex, hpo_terms, mother, father, parents_affected: sample-sheet columns, then
    config scoring 'patients' entries (which win)."""
    info = {}
    spec = COHORT_SPECS.get(cohort) or {}
    sheet = spec.get("samples") if isinstance(spec, dict) else None
    if sheet and os.path.exists(sheet):
        with open(sheet, newline="") as fh:
            for r in _csv.DictReader(fh, delimiter="\t"):
                if (r.get("sample_id") or "").strip() == sample:
                    for k in ("sex", "hpo_terms", "mother", "father", "parents_affected"):
                        if (r.get(k) or "").strip():
                            info[k] = r[k].strip()
    info.update((config.get("patients") or {}).get(sample) or {})
    terms = info.get("hpo_terms") or []
    if isinstance(terms, str):
        terms = [t.strip() for t in terms.replace(";", ",").split(",") if t.strip()]
    info["hpo_terms"] = sorted(set(terms))
    pa = info.get("parents_affected", False)
    info["parents_affected"] = pa if isinstance(pa, bool) else str(pa).lower() in ("yes", "true", "1")
    return info


def panel_exclusion_record(cohort, sample):
    """scoring_params.json 'panel_exclusion' block (only when panel_exclude_individuals is set).

    Junction- and locus-level panel matching leave every listed individual out
    (classify_patient_cxsv.py). Copy-number 'public_cn' labeling of copy-number-
    linked candidates is decided in fingerprinted code (scripts/cn_linkage.py), which
    leaves out only the sample's own individual_id (sample sheet column); listed
    individuals other than that one still count there, and the report says so."""
    if not PANEL_EXCLUDE:
        return None
    with open(f"{PANEL_RELEASE}/panel_individuals.tsv") as fh:
        n_release = sum(1 for _ in fh) - 1
    own = SAMPLE_TABLE[(cohort, sample)].individual_id
    return {"individuals": list(PANEL_EXCLUDE), "n_excluded": len(PANEL_EXCLUDE),
            "panel_individuals_release": n_release,
            "panel_individuals_used": n_release - len(PANEL_EXCLUDE),
            "sample_individual_id": own,
            "cn_public_left_out": [x for x in PANEL_EXCLUDE if x == own],
            "cn_public_still_counted": [x for x in PANEL_EXCLUDE if x != own]}


def parent_junctions(wildcards):
    info = patient_info(wildcards.cohort, wildcards.sample)
    out = {}
    for role in ("mother", "father"):
        pid = info.get(role)
        if pid:
            if (wildcards.cohort, pid) not in SAMPLE_TABLE:
                raise ValueError(f"[scoring] {wildcards.sample}: {role} '{pid}' is not a sample of run "
                                 f"'{wildcards.cohort}'; parents must be in the same patient run")
            out[role] = f"{SAMPLES_ROOT}/{wildcards.cohort}/{pid}/junctions/junctions.tsv"
    return out


rule catalogue_hits:
    """Which external catalogue contains each patient CxSV locus (item-3 matcher)."""
    input:
        junctions = f"{S}/junctions/junctions.tsv",
        loci      = f"{S}/private/cxsv_panel_status.tsv",
        tables    = [t for _, _, t, _ in catalogue_specs()],
        manifests = [m for _, _, _, m in catalogue_specs()],
        script    = f"{SCRIPTS}/match_catalogues.py"
    output:
        loci      = f"{S}/private/cxsv_catalogue_hits.tsv",
        junctions = f"{S}/private/junction_catalogue_hits.tsv",
        check     = f"{S}/private/catalogue_check.tsv"
    params:
        cats      = " ".join(f"--catalogue {n}:{v}:{t}:{m}" for n, v, t, m in catalogue_specs()),
        tolerance = CAT_MATCH.get("tolerance", 500),
        ins_ratio = CAT_MATCH.get("ins_len_ratio", 0.5),
        fraction  = CAT_MATCH.get("min_junction_fraction", 0.75)
    log: f"{S}/logs/catalogue_hits.log"
    shell:
        "python {input.script} --junctions {input.junctions} --loci {input.loci} {params.cats} "
        "--tolerance {params.tolerance} --ins-len-ratio {params.ins_ratio} "
        "--min-junction-fraction {params.fraction} --out-loci {output.loci} "
        "--out-junctions {output.junctions} --out-check {output.check} 2> {log}"


def literature_hits_input(wildcards):
    """The literature annotation, when a literature set is configured (item 11)."""
    if not LIT.get("root"):
        return {}
    return {"literature": f"{SAMPLES_ROOT}/{wildcards.cohort}/{wildcards.sample}/private/cxsv_literature_hits.tsv"}


if LIT.get("root"):
    rule literature_hits:
        """Which published pathogenic rearrangement (docs/LITERATURE_SET.md) each locus matches; no points."""
        input:
            junctions = f"{S}/junctions/junctions.tsv",
            loci      = f"{S}/private/cxsv_panel_status.tsv",
            lit_j     = f"{LIT['root']}/literature_junctions.tsv",
            lit_e     = f"{LIT['root']}/literature_events.tsv",
            script    = f"{SCRIPTS}/match_literature.py"
        output: f"{S}/private/cxsv_literature_hits.tsv"
        params:
            root = LIT["root"],
            tol  = LIT_MATCH.get("tolerance_bp", 500),
            tola = LIT_MATCH.get("tolerance_approximate", 10000),
            tolr = LIT_MATCH.get("tolerance_region", 50000),
            frac = LIT_MATCH.get("min_event_fraction", 0.75),
            rmin = LIT_MATCH.get("region_min_overlap", 0.5)
        log: f"{S}/logs/literature_hits.log"
        shell:
            "python {input.script} --junctions {input.junctions} --loci {input.loci} --literature {params.root} "
            "--tolerance-bp {params.tol} --tolerance-approximate {params.tola} --tolerance-region {params.tolr} "
            "--min-event-fraction {params.frac} --region-min-overlap {params.rmin} --out {output} 2> {log}"


rule locus_depth:
    """Mean read depth (MAPQ >= copy_number.min_mapq) over each locus's segments and flanks."""
    input:
        unpack(caller_inputs),
        junctions = f"{S}/junctions/junctions.tsv",
        loci      = f"{S}/private/cxsv_panel_status.tsv",
        cn_loci   = f"{S}/cn/cn_loci.tsv",
        fai       = f"{REFERENCE}.fai",
        script    = f"{SCRIPTS}/locus_segments.py"
    output:
        bed   = f"{S}/scoring/locus_segments.bed",
        depth = f"{S}/scoring/locus_depth.tsv"
    params:
        collapse  = config["junction_params"]["collapse_distance"],
        composite = config["cxsv_params"]["composite_fraction"],
        flank = CN["flank_bp"], gap = CN["gap_bp"], margin = CN["margin_bp"], mapq = CN["min_mapq"]
    log: f"{S}/logs/locus_depth.log"
    shell:
        HTS_ENV + """
        python {input.script} --junctions {input.junctions} --loci {input.loci} --fai {input.fai} \
            --collapse-distance {params.collapse} --composite-fraction {params.composite} \
            --flank {params.flank} --gap {params.gap} --margin {params.margin} --cn-loci {input.cn_loci} \
            --out {output.bed} 2> {log}
        if [ -s {output.bed} ]; then
            samtools bedcov -Q {params.mapq} -j --reference {REFERENCE} {output.bed} {input.aln} \
                > {output.depth} 2>> {log}
        else
            : > {output.depth}
        fi
        """


rule scoring_params:
    """The weights, tiers, resources and patient information this run scores with."""
    input:
        release  = f"{PANEL_RELEASE}/{cxsv_release.METADATA}",
        manifest = f"{PANEL_RELEASE}/{cxsv_release.MANIFEST}",
        individuals = f"{PANEL_RELEASE}/panel_individuals.tsv"
    output: f"{S}/scoring/scoring_params.json"
    params:
        panel_exclude = ",".join(PANEL_EXCLUDE)    # a change of the option re-runs this rule
    run:
        with open(input.release) as fh:
            rel = _json.load(fh)
        body = {
            "weights": config["weights"], "tiers": config["tiers"], "copy_number": config["copy_number"],
            "clustering": config["clustering"], "foldback": config["foldback"],
            # roadmap item 16e / 16f (panel-v1.3)
            "tier_ceiling_by_status": config.get("tier_ceiling_by_status") or {},
            "depth_noise": config.get("depth_noise") or {"enabled": False},
            "scoring_resources": scoring_resource_files(),
            "panel_match": {"tolerance": MATCH.get("tolerance", 500),
                            "ins_len_ratio": MATCH.get("ins_len_ratio", 0.5),
                            "min_junction_fraction": MATCH.get("min_junction_fraction", 0.75)},
            "collapse_distance": config["junction_params"]["collapse_distance"],
            "composite_fraction": config["cxsv_params"]["composite_fraction"],
            "panel_release_id": rel.get("release_id"),
            "panel_release_test": bool(rel.get("test_release")),
            "panel_release_manifest_sha256": cxsv_release.sha256_file(input.manifest),
            "patient": patient_info(wildcards.cohort, wildcards.sample),
            # rules/library_qc.smk; the gate acts only on a FLAGged library with the switch on
            "library_qc": {k: (config.get("library_qc") or {}).get(k)
                           for k in ("conservative_mode", "conservative", "k")},
        }
        excl = panel_exclusion_record(wildcards.cohort, wildcards.sample)
        if excl:                                   # absent by default: output unchanged without the option
            body["panel_exclusion"] = excl
        with open(output[0], "w") as fh:
            _json.dump(body, fh, indent=2, sort_keys=True)


rule score_cxsv:
    """Explainable points per locus, total, tier, report (scripts/score_cxsv.py)."""
    input:
        unpack(lambda wc: {f"parent_{k}": v for k, v in parent_junctions(wc).items()}),
        unpack(literature_hits_input),
        status    = f"{S}/private/cxsv_panel_status.tsv",
        cats      = f"{S}/private/cxsv_catalogue_hits.tsv",
        check     = f"{S}/private/catalogue_check.tsv",
        junctions = f"{S}/junctions/junctions.tsv",
        jstatus   = f"{S}/private/junction_panel_status.tsv",
        vcf       = f"{S}/cxsv/cxsv_only.vcf",
        sniffles  = f"{S}/callers/sniffles_filtered.vcf",
        cutesv    = f"{S}/callers/cutesv_filtered.vcf",
        svim      = f"{S}/callers/svim_filtered.vcf",
        depth     = f"{S}/scoring/locus_depth.tsv",
        params    = f"{S}/scoring/scoring_params.json",
        svim_ok   = f"{S}/qc/svim_check.tsv",       # rules/caller_checks.smk: no report from a cut SVIM call set
        libqc     = f"{S}/qc/library_qc.tsv",       # rules/library_qc.smk: flag in the report, conservative gate
        cn_only   = f"{S}/cn/cn_only.tsv",          # rules/cn.smk: copy-number-only candidates, listed untiered
        cn_stats  = f"{S}/cn/stats.json",           # rules/cn.smk: PoN stratum and its source
        genes     = config["annotation"]["genes_bed"],
        exons     = config["annotation"]["exons_bed"],
        repeats   = config["annotation"]["repeats_bed"],
        segdups   = config["annotation"]["segdup_bed"],
        fai       = f"{REFERENCE}.fai",
        resources = list(scoring_resource_files().values()),
        script    = f"{SCRIPTS}/score_cxsv.py"
    output:
        tsv      = f"{S}/scoring/cxsv_scores.tsv",
        features = f"{S}/scoring/cxsv_score_features.tsv",
        report   = f"{S}/scoring/cxsv_score_report.md",
        quarantine = f"{S}/scoring/quarantined_loci.tsv"   # loci on non-reference contigs (ROADMAP item 18)
    params:
        parents = lambda wc: " ".join(f"--parent {k}={v}" for k, v in parent_junctions(wc).items()),
        literature = lambda wc: " ".join(f"--literature-hits {v}" for v in literature_hits_input(wc).values())
    log: f"{S}/logs/score_cxsv.log"
    shell:
        "python {input.script} --status {input.status} --catalogue-hits {input.cats} "
        "--catalogue-check {input.check} --junctions {input.junctions} --junction-status {input.jstatus} "
        "--vcf {input.vcf} --caller-vcf Sniffles2={input.sniffles} --caller-vcf cuteSV={input.cutesv} "
        "--caller-vcf SVIM={input.svim} --depth {input.depth} --params {input.params} "
        "--genes {input.genes} --exons {input.exons} --repeats {input.repeats} --segdups {input.segdups} "
        "--fai {input.fai} {params.parents} {params.literature} --library-qc {input.libqc} --cn-only {input.cn_only} --cn-stats {input.cn_stats} --sample {wildcards.sample} "
        "--out-tsv {output.tsv} --out-features {output.features} --out-report {output.report} "
        "--out-quarantine {output.quarantine} 2> {log}"
