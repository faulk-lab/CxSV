#!/usr/bin/env python3
"""Score every patient CxSV locus with the configurable points system (roadmap item 5).

Reads the patient's CxSV loci with their panel status (private/cxsv_panel_status.tsv),
catalogue hits (private/cxsv_catalogue_hits.tsv), junctions, merged-VCF records,
caller VCFs (supporting reads), locus read depth (scoring/locus_depth.tsv) and the
annotation / scoring resources, computes every feature of
workflow/lib/cxsv_scoring.py and writes

  --out-tsv       one row per locus, ranked: total, tier, top-3 contributions and,
                  for every feature, <feature>_value and <feature>_points
  --out-features  long format: Locus_ID Rank feature group value points rule
  --out-report    human-readable per-call report (markdown)

Weights, tiers and patient information come from --params (JSON written by the
workflow from config/scoring.yaml). Thresholds are operational choices, not
validated cutoffs (docs/SCORING.md); the report says so.
"""
import argparse
import csv
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import cxsv_classes as cc      # noqa: E402
import cxsv_junctions as cj    # noqa: E402
import cxsv_matching as cm     # noqa: E402
import cxsv_scoring as sc      # noqa: E402

CALLERS = ("cuteSV", "SVIM", "Sniffles2")      # SURVIVOR sample-column order
# Used when scoring_params.json has no tier_ceiling_by_status key (params written before
# roadmap item 16e): PI decision D1, a public locus is never reported above Tier 2.
DEFAULT_TIER_CEILING = {"public": "Tier2"}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def info_dict(s):
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def read_merged_vcf(path):
    """{record id: {chrom, pos, alt, svtype, caller_ids: {caller: [ids]}}}"""
    recs = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            info = info_dict(f[7])
            ids = {}
            if len(f) > 9:
                keys = f[8].split(":")
                if "ID" in keys:
                    k = keys.index("ID")
                    for ci, col in enumerate(f[9:12]):
                        v = col.split(":")
                        if k < len(v) and v[k] not in ("NaN", "NA", "."):
                            ids[CALLERS[ci]] = v[k].split(",")
            recs[f[2]] = {"chrom": f[0], "pos": int(f[1]), "alt": f[4],
                          "svtype": info.get("SVTYPE", "."), "caller_ids": ids}
    return recs


def read_support(paths):
    """{caller: {record id: supporting reads}} from the callers' filtered VCFs."""
    keys = {"Sniffles2": ("SUPPORT",), "cuteSV": ("RE",), "SVIM": ("SUPPORT",)}
    out = {}
    for caller, path in paths.items():
        d = {}
        if path and os.path.exists(path):
            with open(path) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.split("\t", 8)
                    if len(f) < 8:
                        continue
                    info = info_dict(f[7])
                    for k in keys[caller]:
                        if k in info:
                            try:
                                d[f[2]] = int(float(info[k]))
                            except ValueError:
                                pass
                            break
        out[caller] = d
    return out


def load_dosage(path):
    if not path:
        return {}
    return {r["gene_symbol"]: {"hi": r["hi_score"] or None, "ts": r["ts_score"] or None} for r in read_tsv(path)}


def load_regions(path):
    """ClinGen curated regions lifted to hs1 (scoring/clingen_region_dosage.tsv,
    acquisition/resources/build_resources.py): [{chrom, start, end, isca_id,
    name, hi, ts}], 0-based half-open."""
    if not path:
        return []
    return [{"chrom": r["chrom"], "start": int(r["start"]), "end": int(r["end"]), "isca_id": r["isca_id"],
             "name": r["region_name"], "hi": r["hi_score"] or None, "ts": r["ts_score"] or None}
            for r in read_tsv(path)]


def load_constraint(path):
    if not path:
        return {}
    out = {}
    for r in read_tsv(path):
        try:
            out[r["gene_symbol"]] = float(r["loeuf"])
        except ValueError:
            pass
    return out


def load_hpo(path):
    g = defaultdict(set)
    if path:
        for r in read_tsv(path):
            g[r["gene_symbol"]].add(r["hpo_id"])
    return g


def load_omim(path):
    """Genes with an OMIM phenotype (genemap2.txt, mapping key 3) — licensed, optional."""
    genes = set()
    if not path:
        return genes
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) > 12 and "(3)" in f[12]:
                for g in (f[8], *f[6].split(", ")):
                    if g:
                        genes.add(g.strip())
    return genes


def resource_versions(manifest):
    if not manifest or not os.path.exists(manifest):
        return []
    return [(r["file"], r["source"], r["source_version"], r["sha256"][:12], r["retrieved_utc"])
            for r in read_tsv(manifest)]


def junction_obj(r):
    return cj.Junction(r["chrom1"], r["pos1"], r["chrom2"], r["pos2"], r["svtype"], r["svlen"],
                       r["supp_vec"], r["dosage"], r["record_ids"].split(","))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for k in ("status", "catalogue-hits", "junctions", "junction-status", "vcf", "depth", "params",
              "genes", "exons", "repeats", "segdups", "fai", "out-tsv", "out-features", "out-report"):
        ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--caller-vcf", action="append", default=[], help="CALLER=path (Sniffles2, cuteSV, SVIM)")
    ap.add_argument("--parent", action="append", default=[], help="ROLE=junctions.tsv of a sequenced parent")
    ap.add_argument("--catalogue-check", default=None)
    ap.add_argument("--literature-hits", default=None,
                    help="private/cxsv_literature_hits.tsv (match_literature.py): annotation columns, no points")
    ap.add_argument("--library-qc", default=None,
                    help="qc/library_qc.tsv (library_qc.py): reported; conservative Tier-1 gate when FLAG "
                         "and library_qc.conservative_mode")
    ap.add_argument("--cn-stats", default=None, help="cn/stats.json (cn_segment.py): stratum, sex, PoN size")
    ap.add_argument("--cn-only", default=None,
                    help="cn/cn_only.tsv (cn_linkage.py): copy-number-only candidates, listed untiered")
    ap.add_argument("--sample", default="patient")
    ap.add_argument("--out-quarantine", default=None,
                    help="TSV of loci removed from scoring because a contig is not in the reference (.fai), "
                         "plus scored loci that lost junctions for that reason (ROADMAP item 18)")
    a = ap.parse_args()

    P = json.load(open(a.params))
    W, res = P["weights"], P.get("scoring_resources", {})
    tol = int(P["collapse_distance"])
    cls_p = {**cc.DEFAULTS, "collapse_distance": tol, "composite_fraction": float(P["composite_fraction"])}
    order = cj.contig_order(a.fai)
    chrom_len = {}
    for line in open(a.fai):
        f = line.split("\t")
        chrom_len[f[0]] = int(f[1])

    status = read_tsv(a.status)
    cat_rows = {r["Locus_ID"]: r for r in read_tsv(a.catalogue_hits)}
    cat_names = [c[:-len("_Contains")] for c in (next(iter(cat_rows.values())).keys() if cat_rows else [])
                 if c.endswith("_Contains")]
    by_locus = defaultdict(list)
    for r in cj.read_table(a.junctions):
        for L in r["loci"]:
            by_locus[L].append(r)
    jstatus = read_tsv(a.junction_status)
    recs = read_merged_vcf(a.vcf)
    # non-reference contig quarantine (ROADMAP item 18): before any feature is computed
    ref = set(chrom_len)
    status, quarantined, dropped = sc.quarantine_nonreference(status, by_locus, recs, ref)
    a.dropped_rows = {}
    for row in status:
        L = f"{row['Chr']}:{row['Start']}-{row['End']}"
        if L in dropped:
            a.dropped_rows[L] = (row, len(by_locus[L]))
            by_locus[L] = [r for r in by_locus[L] if not sc.junction_nonreference(r, recs, ref)]
    a.quarantine = (quarantined, dropped)
    support = read_support(dict(x.split("=", 1) for x in a.caller_vcf))
    depth = defaultdict(list)
    for line in open(a.depth):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 7:
            s, e = int(f[1]), int(f[2])
            depth[f[3]].append((f[0], s, e, f[4], float(f[6]) / max(1, e - s)))
    genes = sc.IntervalIndex(sc.read_bed(a.genes, split_labels=True))
    exons = sc.IntervalIndex(sc.read_bed(a.exons))
    lowc_classes = set(W["artefact_context"]["low_complexity_classes"])
    reps = sc.IntervalIndex([r for r in sc.read_bed(a.repeats) if r[3] in lowc_classes])
    segdup_rows = sc.read_bed(a.segdups)
    segdups = sc.IntervalIndex(segdup_rows)
    par = [(c, s, e) for c, s, e, _ in sc.read_bed(res["par_bed"])] if res.get("par_bed") else []
    dosage = load_dosage(res.get("clingen_dosage"))
    constraint = load_constraint(res.get("constraint"))
    regions = load_regions(res.get("clingen_regions"))
    region_index = sc.IntervalIndex([(r["chrom"], r["start"], r["end"], i) for i, r in enumerate(regions)])
    hpo_genes = load_hpo(res.get("hpo_annotations")) if P["patient"].get("hpo_terms") else {}
    hpo_parents = sc.read_obo_parents(res["hpo_ontology"]) if hpo_genes and res.get("hpo_ontology") else {}
    omim_genes = load_omim(res.get("omim_genemap2"))
    parents = {}
    for spec in a.parent:
        role, path = spec.split("=", 1)
        parents[role] = cm.SiteIndex(cm.junction_point_sites(cj.read_table(path), role))

    # sex: one source, the copy-number track's call (cn/stats.json; roadmap item 16c).
    # The sample-sheet sex is reported and compared, and used only without a CN track.
    cn_stats = load_cn_stats(a.cn_stats)
    SX = sc.resolve_sex(cn_stats, P["patient"].get("sex"))
    sex, sex_note = SX["sex"], SX["note"]
    ca_tol = int(W["caller_agreement"].get("tolerance_bp") or P["panel_match"]["tolerance"])

    # chromosome breakend sets for criterion 7: non-public junctions, segdups masked
    eff = {}
    mask = defaultdict(list)
    if P["clustering"].get("mask_segdups", True):
        for c, s, e, _ in segdup_rows:
            mask[c].append((s, e))
    chrom_bk = defaultdict(list)
    for r in jstatus:
        if r.get("panel_carriers", "0") not in ("0", "NA"):
            continue
        for c, p in ((r["chrom1"], int(r["pos1"])), (r["chrom2"], int(r["pos2"]))):
            if c in ref:
                chrom_bk[c].append(p)

    def eff_of(c):
        if c not in eff:
            eff[c] = sc.EffectiveCoords(chrom_len.get(c, 0), mask.get(c, []))
        return eff[c]

    def merge(ps):
        out = []
        for p in sorted(ps):
            if not out or p - out[-1] > tol:
                out.append(p)
        return out

    loci = []
    for row in status:
        L = f"{row['Chr']}:{row['Start']}-{row['End']}"
        jr = by_locus.get(L, [])
        pool = [junction_obj(r) for r in jr]
        kept, comp = cc.distinct_junctions(pool, order, cls_p)
        callers = sc.junction_callers(kept, pool, ca_tol)
        bk = cc.breakends(kept, tol)
        orients = []
        reads = []
        for j in kept:
            o, best = set(), None
            for rid in j.record_ids:
                rec = recs.get(rid)
                if not rec:
                    continue
                o |= sc.record_orientation(rec["chrom"], rec["pos"], rec["alt"], rec["svtype"])
                for caller, ids in rec["caller_ids"].items():
                    for i in ids:
                        v = support.get(caller, {}).get(i)
                        if v is not None:
                            best = v if best is None else max(best, v)
            orients.append(o)
            reads.append(best)
        segs = sc.cn_segments(depth.get(L, []), sex, par, P["copy_number"])
        gains = [(c, s, e) for c, s, e, cn, st, pl, ch in (segs or []) if ch and st > pl]
        losses = [(c, s, e) for c, s, e, cn, st, pl, ch in (segs or []) if ch and st < pl]
        # affected genes: wholly lost / gained (depth), else broken by a breakend
        affected = {}
        for mode, ivs in (("lost", losses), ("gained", gains)):
            for c, s, e in ivs:
                for gs, ge, g in genes.overlapping(c, s, e):
                    if gs >= s - P["copy_number"]["margin_bp"] and ge <= e + P["copy_number"]["margin_bp"]:
                        affected.setdefault(g, mode)
        for c, p in bk:
            for gs, ge, g in genes.overlapping(c, p - 1, p):
                affected.setdefault(g, "broken")
        # curated ClinGen regions (item 9): runs of lost / gained segments, same depth calls
        margin = int(P["copy_number"]["margin_bp"])
        reg_hits = [h for mode, ivs in (("lost", losses), ("gained", gains))
                    for h in sc.region_hits(region_index, regions, sc.merge_runs(ivs, 2 * margin), mode, margin)]
        # exons: in the rearranged interval of each chromosome, or hit by a breakend
        ex = set()
        per_chrom = defaultdict(list)
        for c, p in bk:
            per_chrom[c].append(p)
        for c, ps in per_chrom.items():
            for s, e, g in exons.overlapping(c, min(ps) - 1, max(ps)):
                ex.add((c, s, e))
        n_genes = len(affected)
        # artefact context
        wbp = int(W["artefact_context"]["window_bp"])
        f_sd = sum(1 for c, p in bk if segdups.overlapping(c, p - wbp, p + wbp)) / len(bk) if bk else 0.0
        f_lc = sum(1 for c, p in bk if reps.overlapping(c, p - wbp, p + wbp)) / len(bk) if bk else 0.0
        # criterion 7
        chrom = row["Chr"]
        E = eff_of(chrom)
        lpos = [p for c, p in bk if c == chrom and not E.masked(p)]
        cpos = merge([p for p in chrom_bk.get(chrom, []) if not E.masked(p)] + lpos)
        clus = sc.clustering_test(lpos, cpos, E, int(P["clustering"]["n_simulations"]),
                                  sc.seed_of(L, int(P["clustering"]["seed"]))) if len(lpos) >= 3 else None
        # criterion 8
        intra = [(j, o) for j, o in zip(kept, orients) if j.chrom1 == j.chrom2]
        counts, p_bal = sc.join_balance([o for _, o in intra])
        fb = sc.foldbacks([j for j, _ in intra], [o for _, o in intra], tol,
                          int(P["foldback"]["max_span"]), gains)
        n_inv = sum(1 for _, o in intra if o & {("+", "+"), ("-", "-")})
        start, end = int(row["Start"]), int(row["End"])
        subtel = min(start, chrom_len.get(chrom, end) - end) < int(P["foldback"]["subtelomeric_bp"])
        # inheritance
        mjf = float(P["panel_match"]["min_junction_fraction"])
        par_res = {}
        for role, idx in parents.items():
            k, n, _ = cm.match_fraction(jr, idx, int(P["panel_match"]["tolerance"]),
                                        float(P["panel_match"]["ins_len_ratio"]))
            par_res[role] = bool(n) and k / n >= mjf - 1e-9
        loci.append(dict(L=L, row=row, kept=kept, comp=comp, callers=callers,
                         n_multi=sum(1 for c in callers if len(c) >= 2), bk=bk, orients=orients, reads=reads, segs=segs,
                         affected=affected, reg_hits=reg_hits, n_exons=len(ex), n_genes=n_genes, f_sd=f_sd,
                         f_lc=f_lc, clus=clus,
                         counts=counts, p_bal=p_bal, fb=fb, n_inv=n_inv, subtel=subtel, par_res=par_res))

    qs = sc.bh_qvalues([x["clus"]["p_scan"] if x["clus"] else None for x in loci])
    for x, q in zip(loci, qs):
        row = x["row"]
        feats = []
        pp = sc.f_panel_privacy(row["Panel_Status"], row["Panel_Carriers"], row["Panel_Individuals"],
                                row.get("Panel_Callable", "NA"), W["panel_privacy"],
                                seen=row.get("Panel_Junctions_Seen"), n_junctions=row.get("Panel_Junctions"))
        feats.append(pp)
        cr = cat_rows.get(x["L"], {})
        x["cat"] = cr
        cats = []
        for n in cat_names:
            af = cr.get(f"{n}_Max_AF", ".")
            cats.append((n, cr.get(f"{n}_Junctions_Matched", "0/0"), None if af in (".", "") else float(af),
                         cr.get(f"{n}_Contains") == "yes"))
        feats.append(sc.f_catalogue_frequency(cats, pp.points, W["catalogue_frequency"]))
        feats.append(sc.f_gene_dosage(x["affected"], dosage, constraint, W["gene_dosage"]))
        feats.append(sc.f_region_dosage(x["reg_hits"], feats[-1].points, W["region_dosage"], bool(regions)))
        feats.append(sc.f_exons(x["n_exons"], W["exons"]))
        feats.append(sc.f_gene_count(x["n_genes"], W["gene_count"]))
        feats.append(sc.f_no_genes(x["n_genes"], x["n_exons"], W["no_genes"]))
        feats.append(sc.f_class(row["Cmplx_Class"], W["complexity_class"]))
        feats.append(sc.f_size(int(row["End"]) - int(row["Start"]), W["size"]))
        feats.append(sc.f_caller_agreement(x["callers"], W["caller_agreement"], ca_tol))
        known = [r for r in x["reads"] if r is not None]
        feats.append(sc.f_read_support(min(known) if known else None, W["read_support"]))
        feats.append(sc.f_artefact(x["f_sd"], x["f_lc"], W["artefact_context"]))
        feats.append(sc.f_interleaving(int(row.get("Max_Interleaved", 0) or 0), W["ct_interleaving"]))
        feats.append(sc.f_breakpoint_tier(row.get("Complexity_Tier", "NA"), row.get("N_Breakends", "NA"),
                                          W["ct_breakpoint_tier"]))
        feats.append(sc.f_cn_oscillation(x["segs"], W["ct_cn_oscillation"], sex_note))
        feats.append(sc.f_clustering(x["clus"], q, W["ct_clustering"]))
        ct_sub = sum(f.points for f in feats if f.name in sc.CT_FEATURES)
        feats.append(sc.f_bfb(ct_sub, x["counts"], x["p_bal"], len(x["fb"]), sum(1 for _, g in x["fb"] if g),
                              x["n_inv"], x["subtel"], P["foldback"], W["ct_bfb_modifier"]))
        terms = P["patient"].get("hpo_terms") or []
        gene_terms = set().union(*(hpo_genes.get(g, set()) for g in x["affected"])) if hpo_genes else set()
        feats.append(sc.f_hpo(terms, sc.hpo_match(terms, gene_terms, hpo_parents) if terms else set(),
                              W["hpo_match"]))
        feats.append(sc.f_omim({g for g in x["affected"] if g in omim_genes}, bool(omim_genes), W["omim"]))
        feats.append(sc.f_inheritance(x["par_res"], bool(P["patient"].get("parents_affected")), W["inheritance"]))
        x["feats"] = feats
        x["ct"] = round(sum(f.points for f in feats if f.group == "chromothripsis"), 4)
        x["total"] = round(sum(f.points for f in feats), 4)
        x["score_tier"] = sc.tier_of(x["total"], P["tiers"])
        x["q"] = q
    apply_tier_ceiling(loci, P)

    qc = (read_tsv(a.library_qc) or [{}])[0] if a.library_qc else {}
    apply_library_qc_gate(loci, qc, P)
    dn = sc.depth_noise(cn_stats, P.get("depth_noise"))
    apply_depth_noise_gate(loci, dn, P)

    lit = {r["Locus_ID"]: r for r in read_tsv(a.literature_hits)} if a.literature_hits else None
    for x in loci:
        x["lit"] = (lit or {}).get(x["L"], {})
    loci.sort(key=lambda x: (-x["total"], x["L"]))
    write_outputs(a, P, loci, cat_names, SX, lit is not None, qc, dn)


def load_cn_stats(path):
    """cn/stats.json of the copy-number track, or None when absent."""
    if not path or not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def ceiling_config(P):
    """tier_ceiling_by_status of the params; DEFAULT_TIER_CEILING when the key is absent,
    no ceiling when it is set to null or {}."""
    return P["tier_ceiling_by_status"] if "tier_ceiling_by_status" in P else DEFAULT_TIER_CEILING


def apply_tier_ceiling(loci, P):
    """Tier by points, then the ceiling of the locus's panel status (roadmap item 16e,
    PI decision D1: a public locus is not reported above Tier 2). Points unchanged.
    Sets x['tier'], x['ceiling'] (None or the capping tier) and x['ceiling_note']."""
    cfg = ceiling_config(P)
    for x in loci:
        r = x["row"]
        x["tier"], x["ceiling"] = sc.tier_ceiling(x["score_tier"], r.get("Panel_Status"), cfg, P["tiers"])
        x["ceiling_note"] = (f"capped at {sc.tier_label(x['ceiling'])}: seen in {r.get('Panel_Carriers', 'NA')} "
                             f"healthy panel individuals (panel status {r.get('Panel_Status')}; "
                             f"{sc.tier_label(x['score_tier'])} by points)") if x["ceiling"] else ""


def apply_depth_noise_gate(loci, dn, P):
    """Conservative mode for copy-number-derived loci of a noisy-depth sample (roadmap
    item 16f, PI decision D3). When the gate state is 'high', a top-tier locus built or
    classed by the copy-number track (sc.is_cn_derived) is kept only if more than
    depth_noise.conservative.min_multi_caller_fraction of its junctions have >= 2
    callers (type-agnostic; read depth does not count as support), else it is reported
    at depth_noise.conservative.demote_to. Points unchanged. Sets x['dn_gate']."""
    D = P.get("depth_noise") or {}
    w = D.get("conservative") or {"min_multi_caller_fraction": 0.5, "demote_to": "Tier2"}
    classes = D.get("cn_classes") or ()
    top = max(P["tiers"], key=lambda t: t["min"])["name"]
    for x in loci:
        x["cn_derived"] = sc.is_cn_derived(x["row"], classes)
        x["dn_gate"] = "not_applied"
        if dn["state"] != "high" or not x["cn_derived"]:
            continue
        if x["tier"] != top:
            x["dn_gate"] = "flagged: copy-number-derived locus in a noisy-depth sample"
            continue
        n = len(x["kept"])
        frac = x["n_multi"] / n if n else 0.0
        why = f"{x['n_multi']}/{n} junctions with >= 2 callers"
        if n and frac > float(w["min_multi_caller_fraction"]):
            x["dn_gate"] = "kept: " + why
        else:
            x["dn_gate"] = "demoted: " + why + "; depth noise high"
            x["tier"] = w.get("demote_to", "Tier2")


def apply_library_qc_gate(loci, qc, P):
    """Conservative mode (docs/LIBRARY_QC.md): for a FLAGged library with
    library_qc.conservative_mode true, a Tier-1 locus without multi-caller or depth
    support is reported at library_qc.conservative.demote_to. Points are unchanged."""
    LQ = P.get("library_qc") or {}
    on = bool(LQ.get("conservative_mode")) and qc.get("qc_flag") == "FLAG"
    top = max(P["tiers"], key=lambda t: t["min"])["name"]
    for x in loci:
        x["qc_gate"] = "not_applied"
        x["tier_before_qc"] = x["tier"]
        if not on or x["tier"] != top:
            continue
        multi = x["n_multi"] if "n_multi" in x else sum(1 for j in x["kept"] if j.supp_vec.count("1") >= 2)
        changed = sum(1 for s in x["segs"] if s[6]) if x["segs"] else 0
        keep, why = sc.library_qc_gate(multi, len(x["kept"]), changed, LQ["conservative"])
        x["qc_gate"] = ("kept: " if keep else "demoted: ") + why
        if not keep:
            x["tier"] = LQ["conservative"].get("demote_to", "Tier2")


def library_qc_report(qc, P, loci):
    """(summary lines, section lines) of the library QC for the score report.

    The summary says the flag, the metrics and what conservative mode did; when it
    demoted loci, the section lists every one (tier before and after, reason)."""
    if not qc:
        return [], []
    LQ = P.get("library_qc") or {}
    flag, mode = qc.get("qc_flag", "NA"), bool(LQ.get("conservative_mode"))
    w = LQ.get("conservative") or {}
    rule = (f"a Tier-1 locus needs more than {w.get('min_multi_caller_fraction', 'NA')} of its junctions "
            f"called by >= 2 callers or >= {w.get('min_cn_changed', 'NA')} copy-number-changed segment(s); "
            f"otherwise it is reported as {w.get('demote_to', 'Tier2')} with its points unchanged")
    demoted = [x for x in loci if str(x.get("qc_gate", "")).startswith("demoted")]
    kept = [x for x in loci if str(x.get("qc_gate", "")).startswith("kept")]
    src = qc.get("qc_group_source")
    S = [f"- library QC (docs/LIBRARY_QC.md): **{flag}** (group {qc.get('qc_group', 'NA')}"
         + (f", chosen from the {src}" if src else "") + f"; "
         f"{qc.get('qc_reason', 'NA')}); reads with a supplementary alignment {qc.get('frac_sa', 'NA')}, to "
         f"another chromosome {qc.get('frac_sa_interchrom', 'NA')}; SVIM-only BND/TRA per Gb "
         f"{qc.get('svim_only_bnd_per_gb', 'NA')} (z {qc.get('z_svim_only_bnd_per_gb', 'NA')}), SVIM-only "
         f"records per Gb {qc.get('svim_only_any_per_gb', 'NA')} (z {qc.get('z_svim_only_any_per_gb', 'NA')})"]
    if flag == "FLAG":
        S.append("  - **This library is an outlier for single-caller breakend calls; treat Tier-1 loci "
                 "supported by one caller only with caution.**")
        if mode and demoted:
            S.append(f"  - **Conservative mode DEMOTED {len(demoted)} Tier-1 locus/loci** ({rule}); "
                     f"{len(kept)} Tier-1 locus/loci kept. The demoted loci are listed under "
                     "\"Library QC: loci demoted by conservative mode\".")
        elif mode and not kept:
            S.append("  - Conservative mode is on: no Tier-1 locus to gate.")
        elif mode:
            S.append(f"  - Conservative mode is on and demoted no locus: all {len(kept)} Tier-1 loci "
                     "have multi-caller or copy-number support.")
        else:
            S.append("  - Conservative mode is OFF (library_qc.conservative_mode false): Tier-1 loci are not gated.")
    elif flag == "PASS":
        S.append("  - Conservative mode " + ("on; it applies only to FLAGged libraries, so it did not act here."
                                          if mode else "off."))
    else:
        S.append("  - The library could not be assessed (NA); conservative mode did not act.")
    if qc.get("qc_group_evidence"):
        S.append(f"  - QC group evidence: {qc['qc_group_evidence']}")
    X = []
    if demoted:
        X.append("\n## Library QC: loci demoted by conservative mode\n")
        X.append(f"FLAGged library, conservative mode on: {rule}.\n")
        X.append("| Rank | Locus | Class | Total | Tier before | Tier reported | Reason |")
        X.append("|---:|---|---|---:|---|---|---|")
        for x in demoted:
            X.append(f"| {x.get('rank', 'NA')} | {x['L']} | {x['row']['Cmplx_Class']} | {x['total']:.2f} | "
                     f"{x['tier_before_qc']} | {x['tier']} | {x['qc_gate'][len('demoted: '):]} |")
    return S, X


QC_FIELDS = ("qc_group", "qc_group_source", "qc_group_detected", "qc_group_evidence", "qc_flag", "qc_reason", "frac_sa", "frac_sa_interchrom", "svim_only_bnd_per_gb",
             "svim_only_any_per_gb", "z_svim_only_bnd_per_gb", "z_svim_only_any_per_gb", "coverage_est",
             "reads_sampled")


def top3(feats):
    nz = sorted((f for f in feats if f.points), key=lambda f: (-abs(f.points), sc.FEATURE_ORDER.index(f.name)))
    return "; ".join(f"{f.name} {f.points:+.2f}" for f in nz[:3]) or "none"


LIT_COLS = ("Literature_Match", "Literature_Events")


def cn_track_line(path):
    """One summary line on the copy-number track of the sample (cn/stats.json)."""
    if not path or not os.path.exists(path):
        return []
    with open(path) as fh:
        s = json.load(fh)
    return [f"- copy-number track: PoN stratum {s.get('stratum', 'NA')} ({s.get('stratum_source', 'NA')}; "
            f"{s.get('pon_genomes', 'NA')} genomes), sex {s.get('sex', 'NA')} (call {s.get('sex_call', 'NA')}; "
            f"chrX ratio {s.get('x_ratio', 'NA')}, chrY ratio {s.get('y_ratio', 'NA')}), "
            f"CN sigma {s.get('sigma', 'NA')}, masked fraction {s.get('masked_fraction', 'NA')}, "
            f"segments {s.get('segments', 'NA')}"]


def cn_only_report(path):
    """Report lines for copy-number-only candidates (rules/cn.smk, roadmap item 15):
    linked copy-number changes with no SV junction in the sample. They are not loci,
    get no points and no tier; listed for review (read depth alone)."""
    rows = read_tsv(path) if path and os.path.exists(path) else []
    summary = [f"- copy-number-only candidates (untiered, listed at the end): {len(rows)}"]
    if not rows:
        return summary, []
    S = ["\n## Copy-number-only candidates (not scored, not tiered)\n",
         "Linked copy-number changes (read depth against the panel-of-normals) with no SV junction "
         "in this sample, so no locus could be built. Read-depth evidence only; review in a genome "
         "browser before any follow-up (docs/CN_LINKAGE.md).\n",
         "| Candidate | Class | Span (bp) | Segments | SV records |", "|---|---|---:|---|---|"]
    for r in rows:
        S.append(f"| {r.get('candidate', 'NA')} | {r.get('cls', 'NA')} | {r.get('span', 'NA')} | "
                 f"{(r.get('segments') or '-').replace(';', '; ')} | {r.get('record_types') or '-'} |")
    return summary, S


def write_outputs(a, P, loci, cat_names, SX, with_literature=False, qc=None, dn=None):
    base = ["Rank", "Locus_ID", "Chr", "Start", "End", "Size", "Cmplx_Class", "SV_Types", "CxSV_Criteria",
            "Complexity_Tier", "N_Junctions", "N_Breakends", "Max_Interleaved", "Panel_Status", "Panel_Carriers",
            "Panel_Callable", "Panel_Individuals", "Catalogues_Containing", "Catalogue_Max_AF"]
    cats = [f"{n}_{s}" for n in cat_names for s in ("Junctions_Matched", "Max_AF")]
    cols = base + cats + (list(LIT_COLS) if with_literature else []) + \
        ["Genes_Affected", "Total_Score", "Tier", "Library_QC_Gate", "Chromothripsis_Points", "Top_Features"]
    cols += [f"{n}_{k}" for n in sc.FEATURE_ORDER for k in ("value", "points")]
    # appended last (roadmap item 16): readers select columns by name
    cols += ["Score_Tier", "Tier_Ceiling", "Depth_Noise_Gate", "CN_Derived"]
    with open(a.out_tsv, "w", newline="") as fh, open(a.out_features, "w", newline="") as ff:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        wf = csv.writer(ff, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        wf.writerow(["Locus_ID", "Rank", "feature", "group", "value", "points", "rule"])
        for rank, x in enumerate(loci, 1):
            x["rank"] = rank
            fm = {f.name: f for f in x["feats"]}
            out = {"Rank": rank, "Locus_ID": x["L"]}
            out.update({c: x["row"].get(c, "NA") for c in base[2:17]})
            out["Catalogues_Containing"] = x["cat"].get("Catalogues_Containing", "NA")
            out["Catalogue_Max_AF"] = x["cat"].get("Catalogue_Max_AF", "NA")
            out.update({c: x["cat"].get(c, "NA") for c in cats})
            out.update({c: x["lit"].get(c, "NA") for c in LIT_COLS})
            out["Genes_Affected"] = ",".join(f"{g}:{m}" for g, m in sorted(x["affected"].items())) or "none"
            out["Total_Score"] = f"{x['total']:.2f}"
            out["Tier"] = x["tier"]
            out["Library_QC_Gate"] = x.get("qc_gate", "not_applied")
            out["Chromothripsis_Points"] = f"{x['ct']:.2f}"
            out["Top_Features"] = top3(x["feats"])
            out["Score_Tier"] = x.get("score_tier", x["tier"])
            out["Tier_Ceiling"] = x.get("ceiling_note") or "not_applied"
            out["Depth_Noise_Gate"] = x.get("dn_gate", "not_applied")
            out["CN_Derived"] = "yes" if x.get("cn_derived") else "no"
            for n in sc.FEATURE_ORDER:
                out[f"{n}_value"] = fm[n].value
                out[f"{n}_points"] = f"{fm[n].points:.2f}"
            w.writerow([out.get(c, "NA") for c in cols])
            for n in sc.FEATURE_ORDER:
                f = fm[n]
                wf.writerow([x["L"], rank, f.name, f.group, f.value, f"{f.points:.2f}", f.rule])
    write_report(a, P, loci, SX, qc or {}, dn)
    write_quarantine(a)


QUARANTINE_COLS = ("Locus_ID", "Chr", "Start", "End", "Cmplx_Class", "Panel_Status", "action", "reason",
                   "nonref_contigs", "junctions", "nonref_junctions")


def write_quarantine(a):
    """scoring/quarantined_loci.tsv: one row per quarantined locus (action 'removed') and per scored
    locus that lost junctions (action 'junctions_dropped'). Header only when there are none."""
    if not getattr(a, "out_quarantine", None):
        return
    quarantined, dropped = getattr(a, "quarantine", ([], {}))
    with open(a.out_quarantine, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(QUARANTINE_COLS)
        for q in quarantined:
            w.writerow([q["Locus_ID"], q["Chr"], q["Start"], q["End"], q["Cmplx_Class"], q["Panel_Status"],
                        "removed", q["reason"], q["nonref_contigs"], q["junctions"], q["nonref_junctions"]])
        for L, bads in sorted(dropped.items()):
            row, n = getattr(a, "dropped_rows", {}).get(L, ({}, "NA"))
            c, se = L.rsplit(":", 1)
            s_, e_ = se.split("-")
            w.writerow([L, c, s_, e_, row.get("Cmplx_Class", "NA"), row.get("Panel_Status", "NA"), "junctions_dropped",
                        "junction(s) with a breakend on a non-reference contig dropped from the scoring pool; "
                        "locus scored on the others", ",".join(sorted(set().union(*bads))), n, len(bads)])


def panel_release_line(P):
    """Report line naming the panel release: id, whether it is a test release, and the
    sha256 of its release_manifest.tsv (which pins every file of the release)."""
    test = P.get("panel_release_test")
    t = "NA" if test is None else ("**yes**" if test else "no")
    return (f"- panel release: {P.get('panel_release_id', 'NA')} (test release: {t}; release_manifest.tsv "
            f"sha256 {P.get('panel_release_manifest_sha256', 'NA')}); matching tolerance "
            f"{P['panel_match']['tolerance']} bp, min junction fraction {P['panel_match']['min_junction_fraction']}")


def panel_exclusion_lines(P):
    """Report lines for config panel_exclude_individuals (scoring_params.json 'panel_exclusion');
    none when the option is empty, so a default report is unchanged."""
    X = P.get("panel_exclusion")
    if not X:
        return []
    L = [f"- **panel exclusion: {X['n_excluded']} panel individual(s) left out of panel matching "
         f"({', '.join(X['individuals'])}; config panel_exclude_individuals)**: their junction carriers do not "
         f"count and the panel denominators are {X['panel_individuals_used']} of "
         f"{X['panel_individuals_release']} individuals (Panel_Individuals, Panel_Callable)"]
    if X.get("cn_public_still_counted"):
        L.append(f"  - copy-number public labeling (fingerprinted cn_linkage) still counts "
                 f"{', '.join(X['cn_public_still_counted'])}; it leaves out only the sample's own individual_id "
                 f"({X.get('sample_individual_id', 'NA')})")
    else:
        L.append(f"  - copy-number public labeling leaves out the same individual (the sample's individual_id "
                 f"{X.get('sample_individual_id', 'NA')})")
    return L


def sample_qc_section(SX, dn, loci, P):
    """'Sample QC and sex check' lines of the score report (roadmap items 16c, 16e, 16f)."""
    S = ["\n## Sample QC and sex check\n"]
    S.append(f"- sex_call {SX['sex_call']}, x_ratio {sc.fnum(SX['x_ratio'], 4)}, y_ratio {sc.fnum(SX['y_ratio'], 4)} "
             f"(copy-number track, cn/stats.json); ploidy for copy number: {SX['sex']} ({SX['source']}); "
             f"sample-sheet sex: {SX['given'] or 'not given'}")
    if SX["ambiguous"]:
        S.append(f"  - **Sex-chromosome check: {SX['sex_call']} — {sc.AMBIGUOUS_SEX_FLAG}.**")
    if SX["discordant"]:
        S.append(f"  - **Sample-sheet sex {SX['given']} disagrees with the read-depth sex call {SX['sex_call']}: "
                 "check sample identity.**")
    if SX["sex_call"] == "NA":
        S.append("  - No copy-number sex call: chrX/chrY copy number uses the ploidy above.")
    dn = dn or {"state": "off", "text": "depth-noise gate not configured"}
    if dn["state"] == "high":
        cn = [x for x in loci if x.get("cn_derived")]
        dem = sum(1 for x in cn if str(x.get("dn_gate", "")).startswith("demoted"))
        kept = sum(1 for x in cn if str(x.get("dn_gate", "")).startswith("kept"))
        w = (P.get("depth_noise") or {}).get("conservative") or {}
        S.append(f"- **{dn['text']}.**")
        S.append(f"  - Conservative mode for copy-number-derived loci ({len(cn)} in this sample): a Tier-1 locus needs "
                 f"more than {w.get('min_multi_caller_fraction', 0.5)} of its junctions called by >= 2 callers, "
                 f"otherwise it is reported as {w.get('demote_to', 'Tier2')} (points unchanged): {dem} demoted, "
                 f"{kept} kept. Copy-number-only candidates are unreliable.")
    else:
        S.append(f"- {dn['text']}")
    capped = [x for x in loci if x.get("ceiling")]
    cfg = ceiling_config(P) or {}
    if cfg:
        S.append("- tier ceiling by panel status: " + ", ".join(f"{k} at most {sc.tier_label(v)}" for k, v in cfg.items())
                 + f"; {len(capped)} locus/loci capped")
    S.append("")
    return S


def write_report(a, P, loci, SX, qc=None, dn=None):
    sex_note = SX["note"] if isinstance(SX, dict) else str(SX)
    L = []
    L.append(f"# CxSV score report: {a.sample}\n")
    L.append("Explicit points system modelled on ACMG/ClinGen CNV scoring plus computed chromothripsis "
             "criteria 1, 2, 5, 7 and 8 (docs/SCORING.md). **Every threshold and weight is an operational, "
             "cohort-specific choice, not a validated cutoff.** This report is research output for review by "
             "qualified clinical scientists; it is not a diagnosis.\n")
    L.append(f"- loci scored: {len(loci)}; {sex_note}")
    if isinstance(SX, dict) and SX["ambiguous"]:
        L.append(f"- **sex-chromosome check ambiguous: {sc.AMBIGUOUS_SEX_FLAG}**")
    if dn and dn["state"] == "high":
        L.append(f"- **{dn['text']}**")
    L.append(panel_release_line(P))
    L.extend(panel_exclusion_lines(P))
    vers = resource_versions(P.get("scoring_resources", {}).get("manifest"))
    if vers:
        L.append("- resources: " + "; ".join(f"{f} ({s} {v}, sha256 {h})" for f, s, v, h, _ in vers
                                             if not f.endswith(".bak")))
    if a.catalogue_check and os.path.exists(a.catalogue_check):
        cats = read_tsv(a.catalogue_check)
        L.append("- external catalogues: " + ("; ".join(f"{r['catalogue']} {r['version']} ({r['status']})"
                                                        for r in cats) or "none configured"))
    tiers = defaultdict(int)
    for x in loci:
        tiers[x["tier"]] += 1
    qc_summary, qc_section = library_qc_report(qc or {}, P, loci)
    L.extend(qc_summary)
    cn_summary, cn_section = cn_only_report(getattr(a, "cn_only", None))
    L.extend(cn_track_line(getattr(a, "cn_stats", None)))
    L.extend(cn_summary)
    L.append("- tiers: " + ", ".join(f"{t['name']} {tiers[t['name']]}" for t in P["tiers"]) + "\n")
    qline = sc.quarantine_line(*getattr(a, "quarantine", ([], {})))
    L.append(f"- Quarantined (non-reference contig): {qline}\n")
    if isinstance(SX, dict):
        L.extend(sample_qc_section(SX, dn, loci, P))
        L.insert(len(L) - 1, f"- Quarantined (non-reference contig): {qline}")
    L.extend(qc_section)
    L.append("## Ranking\n")
    L.append("| Rank | Locus | Class | Panel | Genes | Total | Tier | Top contributions |")
    L.append("|---:|---|---|---|---|---:|---|---|")
    for x in loci:
        g = ",".join(sorted(x["affected"])) or "-"
        L.append(f"| {x['rank']} | {x['L']} | {x['row']['Cmplx_Class']} | {x['row']['Panel_Status']} "
                 f"({x['row']['Panel_Carriers']}/{x['row']['Panel_Individuals']}) | {g} | {x['total']:.2f} | "
                 f"{x['tier']}{' (capped)' if x.get('ceiling') else ''} | {top3(x['feats'])} |")
    for x in loci:
        r = x["row"]
        L.append(f"\n## {x['rank']}. {x['L']}: {r['Cmplx_Class']}, total {x['total']:.2f} ({x['tier']})\n")
        if x.get("ceiling"):
            L.append(f"- {x['ceiling_note']}")
        if x.get("qc_gate", "not_applied") != "not_applied":
            L.append(f"- library QC gate: {x['qc_gate']}")
        if x.get("dn_gate", "not_applied") != "not_applied":
            L.append(f"- depth-noise gate: {x['dn_gate']}")
        L.append(f"- junctions {r.get('N_Junctions', 'NA')} ({len(x['comp'])} composite records not counted), "
                 f"breakends {r.get('N_Breakends', 'NA')} ({r.get('Complexity_Tier', 'NA')}), "
                 f"types {r.get('SV_Types', 'NA')}, criteria {r.get('CxSV_Criteria', 'NA')}")
        L.append("- genes: " + (", ".join(f"{g} ({m})" for g, m in sorted(x["affected"].items())) or "none")
                 + f"; exons disrupted: {x['n_exons']}")
        if x.get("lit"):
            L.append(f"- literature (annotation, no points): {x['lit'].get('Literature_Match', 'NA')} "
                     f"{x['lit'].get('Literature_Events', '.')}")
        if x["segs"]:
            L.append("- copy number: " + "; ".join(f"{c}:{s:,}-{e:,} CN {cn:.2f}" + (" (changed)" if ch else "")
                                                   for c, s, e, cn, st, pl, ch in x["segs"]))
        L.append("")
        L.append("| Feature | Value | Points | Rule |")
        L.append("|---|---|---:|---|")
        for f in x["feats"]:
            L.append(f"| {f.name} | {str(f.value).replace('|', '/')} | {f.points:+.2f} | {f.rule} |")
        L.append(f"| **total** | | **{x['total']:+.2f}** | chromothripsis points {x['ct']:+.2f} |")
    if cn_section and dn and dn["state"] == "high":
        cn_section.insert(1, f"**{dn['text']}.** The candidates below are unreliable.\n")
    L.extend(cn_section)
    with open(a.out_report, "w") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
