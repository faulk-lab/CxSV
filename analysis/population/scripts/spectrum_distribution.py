#!/usr/bin/env python
"""Genomic distribution, enrichment and hotspots of HC CxSVs (spectrum track, step 2).

Denominators: per-genome = QC-pass selected libraries (lib.spectrum.selected_genomes);
frequencies = unrelated individuals with a QC-pass selected library.
Inputs:  hc-v1.1 calls + core junctions (selected libraries only), inventory
         libraries.tsv / individuals.tsv, release callability/<cohort>__<sample>
         .callable.bed.gz (selected libraries), resources segdup / repeats /
         genes / exons, hs1.fa.fai
Outputs (<out>/):
  callable_mask.bed.gz     bp callable in >= distribution.callable_min_fraction
                           of selected libraries (sweep over per-library beds;
                           sex-aware: chrX over female, chrY over male libraries)
  callable_summary.tsv     per chromosome: length, callable bp, fraction
  sites.parquet            population sites (panel_match rule: >= 75% of core
                           junctions matched within 500 bp, type-aware, both
                           directions) with carriers (QC-pass selected genomes)
                           and carriers / frequency among unrelated individuals
                           with a QC-pass selected library
  call_sites.parquet       selected call -> site_id
  bins.tsv                 1 Mb bins: calls, carriers, distinct sites, headline
                           sites, callable fraction, permutation expectation,
                           hotspot flag
  hotspots.tsv             hotspot bins (count > (1 - fwer) quantile of the
                           per-permutation maximum bin), context class, platform
                           consistency, callability, genes; merged regions in
                           hotspot_regions.tsv
  enrichment.tsv           feature x site_set x group x unit: observed,
                           permutation mean, fold, 95% permutation CI, empirical p.
                           site_set 'callable_matched' = sites with both core
                           ends in the mask (primary, callability-matched);
                           'all_sites' = every site vs the same mask null
  permutation_meta.tsv     placements with both ends callable, n permutations
Null: every site's core span is re-placed uniformly inside the callable mask
on its own chromosome, span length preserved (start callable; end callable by
rejection sampling, 25 rounds). Units: distinct sites, and carrier-weighted
(= calls in selected genomes). Seeds: spectrum.seed.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import annotate, popcfg  # noqa: E402
from analysis.population.lib import spectrum as sp  # noqa: E402

KEY = ["cohort", "sample_id", "locus_id"]
JC = ["chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen"]


# ------------------------------------------------------------------- mask
def build_mask(cfg, genomes, chrom_len, frac, out: Path):
    """Sex-aware callable mask: autosomes over all selected libraries, chrX
    over female libraries (male chrX is haploid and largely below the
    callability depth rule), chrY over male libraries (sex_call)."""
    rel = Path(cfg["paths"]["release_dir"]) / "callability"
    g = genomes.assign(path=[rel / f"{c}__{s}.callable.bed.gz" for c, s in zip(genomes["cohort"], genomes["sample_id"])])
    g = g[g["path"].map(lambda p: p.exists())]
    sets = {"autosomes": (g, [c for c in chrom_len if c not in ("chrX", "chrY")]),
            "chrX": (g[g["sex_call"] == "female"], ["chrX"]), "chrY": (g[g["sex_call"] == "male"], ["chrY"])}
    mask, meta = {}, {}
    for name, (gg, chroms) in sets.items():
        m, n, need = sp.coverage_fraction_mask(list(gg["path"]), {c: chrom_len[c] for c in chroms if c in chrom_len}, frac)
        mask.update(m)
        for c in chroms:
            meta[c] = (name, n, need)
    with gzip.open(out / "callable_mask.bed.gz", "wt") as fh:
        for c in chrom_len:
            for s, e in zip(*mask[c]):
                fh.write(f"{c}\t{s}\t{e}\n")
    summ = pd.DataFrame([{"chrom": c, "length": L, "callable_bp": int((mask[c][1] - mask[c][0]).sum()),
                          "library_set": meta[c][0], "libraries_used": meta[c][1], "min_libraries": meta[c][2]}
                         for c, L in chrom_len.items()])
    summ["callable_fraction"] = summ["callable_bp"] / summ["length"]
    summ.loc[len(summ)] = {"chrom": "ALL", "length": summ["length"].sum(), "callable_bp": summ["callable_bp"].sum(),
                           "library_set": "", "libraries_used": len(g), "min_libraries": None,
                           "callable_fraction": summ["callable_bp"].sum() / summ["length"].sum()}
    summ["libraries_missing_bed"] = len(genomes) - len(g)
    summ.to_csv(out / "callable_summary.tsv", sep="\t", index=False)
    return mask


def read_mask(path):
    m = pd.read_csv(path, sep="\t", header=None, names=["c", "s", "e"])
    return {c: (g["s"].to_numpy(np.int64), g["e"].to_numpy(np.int64)) for c, g in m.groupby("c")}


# ------------------------------------------------------------------- sites
def _cluster_chrom(args):
    chrom, recs = args
    a, leaders = sp.cluster_sites(recs)
    return chrom, a, leaders


def site_frequencies(sites, call_sites, unrel: set):
    """Carriers among the frequency individuals (unrelated, QC-pass selected library)."""
    cu = call_sites[call_sites["individual_id"].isin(unrel)].groupby("site")["individual_id"].nunique()
    sites["carriers_unrelated"] = cu.reindex(sites["site"]).fillna(0).astype(int).to_numpy()
    sites["n_frequency_individuals"] = len(unrel)
    sites["carrier_freq_unrelated"] = sites["carriers_unrelated"] / len(unrel)
    return sites


def build_sites(sel, cj, ind, workers):
    sel = sel.reset_index(drop=True).assign(uid=lambda d: np.arange(len(d)))
    jj = cj.merge(sel[KEY + ["uid"]], on=KEY)
    jd = {u: g[JC].to_dict("records") for u, g in jj.groupby("uid")}
    tasks = []
    for chrom, g in sel.sort_values(["Chr", "core_start", "core_end"]).groupby("Chr"):
        tasks.append((chrom, [{"uid": int(u), "junctions": jd.get(int(u), [])} for u in g["uid"]]))
    site_of, leader_uids = {}, []
    with cf.ProcessPoolExecutor(workers) as ex:
        for chrom, a, leaders in ex.map(_cluster_chrom, tasks):
            off = len(leader_uids)
            leader_uids += leaders
            site_of.update({u: off + s for u, s in a.items()})
    sel["site"] = sel["uid"].map(site_of)
    lead = sel.set_index("uid").loc[leader_uids].reset_index()
    sites = pd.DataFrame({"site": np.arange(len(leader_uids)), "Chr": lead["Chr"].to_numpy(),
                          "start": lead["core_start"].to_numpy(), "end": lead["core_end"].to_numpy(),
                          "span_bp": lead["core_span_bp"].to_numpy(), "Cmplx_Class": lead["Cmplx_Class"].to_numpy(),
                          "headline_class": lead["headline_class"].to_numpy(), "core_inter": lead["core_inter"].to_numpy(),
                          "core_genes": lead["core_genes"].fillna("").to_numpy()})
    sites["site_id"] = sites["Chr"] + ":" + sites["start"].astype(str) + "-" + sites["end"].astype(str) + "#" + sites["site"].astype(str)
    g = sel.groupby("site")
    sites["n_calls"] = g.size().reindex(sites["site"]).to_numpy()
    sites["carriers"] = g["individual_id"].nunique().reindex(sites["site"]).to_numpy()
    sites["modal_class"] = sel.groupby("site")["Cmplx_Class"].agg(lambda x: x.value_counts().index[0]).reindex(sites["site"]).to_numpy()
    for st in sp.PLATFORMS:
        sites[f"carriers_{st}"] = sel[sel["stratum"] == st].groupby("site")["individual_id"].nunique() \
            .reindex(sites["site"]).fillna(0).astype(int).to_numpy()
    return sites, sel[KEY + ["individual_id", "stratum", "site"]]


# ------------------------------------------------------------- annotation
def load_context(cfg):
    r = Path(cfg["paths"]["resources_dir"])
    sets = {
        "SD": annotate.IntervalSet.from_bed(r / "segdup.final.bed", name_col=99),
        "TR": annotate.IntervalSet.from_bed(r / "repeats.final.bed", {"Simple_repeat", "Low_complexity"}),
        "satellite": annotate.IntervalSet.from_bed(r / "repeats.final.bed", {"Satellite"}),
        "gene": annotate.IntervalSet.from_bed(r / "genes.final.bed"),
        "exon": annotate.IntervalSet.from_bed(r / "exons.filtered.bed"),
        "subtelomere": annotate.subtelomere_set(cfg["paths"]["reference_fai"], cfg["context"]["subtelomere_bp"]),
    }
    return {k: sp.interval_arrays(v) for k, v in sets.items()}


FEATURES = ("breakend_SD", "breakend_TR", "breakend_satellite", "subtelomeric", "span_gene", "span_exon")


def features(ctx, chrom, s, e, flank):
    e1 = np.maximum(e - 1, s)
    be = lambda k: sp.points_in(ctx[k], chrom, s, flank) | sp.points_in(ctx[k], chrom, e1, flank)
    return {"breakend_SD": be("SD"), "breakend_TR": be("TR"), "breakend_satellite": be("satellite"),
            "subtelomeric": be("subtelomere"),
            "span_gene": sp.spans_overlap(ctx["gene"], chrom, s, e1 + 1),
            "span_exon": sp.spans_overlap(ctx["exon"], chrom, s, e1 + 1)}


# ------------------------------------------------------------ permutation
def site_groups(sites):
    """(set, group) -> boolean mask. 'callable_matched' = both core ends in the mask."""
    hl = sites["headline_class"].to_numpy(bool)
    cm = sites["in_mask"].to_numpy(bool)
    out = {}
    for sn, sm in (("all_sites", np.ones(len(sites), bool)), ("callable_matched", cm)):
        for gn, gm in (("all", np.ones(len(sites), bool)), ("headline", hl), ("supplement", ~hl)):
            out[(sn, gn)] = sm & gm
    return out


def permute(sites, mask, ctx, chrom_len, bins, bin_bp, n_perm, seed, flank):
    groups = site_groups(sites)
    w = sites["carriers"].to_numpy(float)
    tot = {(f, g, u): np.zeros(n_perm) for f in FEATURES for g in groups for u in ("sites", "calls")}
    bin_counts = np.zeros((n_perm, len(bins)), dtype=np.int32)
    both_ok = 0
    rng = np.random.default_rng(seed)
    by_chrom = {c: np.where(sites["Chr"].to_numpy() == c)[0] for c in chrom_len}
    first = bins.reset_index().groupby("chrom")["index"].min().to_dict()
    nb = bins.groupby("chrom").size().to_dict()
    L_all = np.maximum(sites["span_bp"].to_numpy(), 1)
    for i in range(n_perm):
        for c, idx in by_chrom.items():
            if len(idx) == 0 or c not in mask or len(mask[c][0]) == 0:
                continue
            L = L_all[idx]
            s, ok = sp.place_in_mask(mask, c, L, chrom_len[c], rng)
            e = np.minimum(s + L, chrom_len[c])
            both_ok += int(ok.sum())
            f = features(ctx, c, s, e, flank)
            for fn, v in f.items():
                for gn, gm in groups.items():
                    m = v & gm[idx]
                    tot[(fn, gn, "sites")][i] += m.sum()
                    tot[(fn, gn, "calls")][i] += w[idx][m].sum()
            mid = (s + e) // 2
            b = first[c] + np.minimum(mid // bin_bp, nb[c] - 1)
            bin_counts[i] += np.bincount(b, minlength=len(bins)).astype(np.int32)
    return tot, bin_counts, both_ok


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--spectrum-config", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--reuse-mask", action="store_true")
    ap.add_argument("--reuse-sites", action="store_true")
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    scfg = sp.load_track_config(a.spectrum_config)
    dcfg = scfg["distribution"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    chrom_len = sp.read_fai(cfg["paths"]["reference_fai"])
    hc, cj = sp.read_hc(cfg)
    genomes = sp.selected_genomes(cfg)
    ind = pd.read_csv(Path(cfg["paths"]["out_dir"]) / "inventory" / "individuals.tsv", sep="\t")
    sel = hc[hc["selected"] & hc["Chr"].isin(chrom_len)].copy()
    print(f"selected calls on main contigs: {len(sel)} of {int(hc['selected'].sum())}", flush=True)

    mask = read_mask(out / "callable_mask.bed.gz") if a.reuse_mask and (out / "callable_mask.bed.gz").exists() \
        else build_mask(cfg, genomes, chrom_len, dcfg["callable_min_fraction"], out)
    print("mask done", flush=True)
    if a.reuse_sites and (out / "sites.parquet").exists():
        sites = pd.read_parquet(out / "sites.parquet"); call_sites = pd.read_parquet(out / "call_sites.parquet")
    else:
        sites, call_sites = build_sites(sel, cj, ind, a.workers)
        sites.to_parquet(out / "sites.parquet", index=False); call_sites.to_parquet(out / "call_sites.parquet", index=False)
    unrel = sp.frequency_individuals(cfg)
    sites = site_frequencies(sites, call_sites, unrel)
    print(f"sites {len(sites)} from {len(sel)} calls; per-genome n = {len(genomes)}; frequency n = {len(unrel)}", flush=True)

    flank = cfg["context"]["breakend_flank_bp"]
    ctx = load_context(cfg)
    bin_bp = dcfg["bin_bp"]
    bins = sp.make_bins(chrom_len, bin_bp)
    # observed site features and bins
    obs_f = {f: np.zeros(len(sites), bool) for f in FEATURES}
    for c, g in sites.groupby("Chr"):
        s = g["start"].to_numpy(np.int64); e = np.maximum(g["end"].to_numpy(np.int64), s + 1)
        for f, v in features(ctx, c, s, e, flank).items():
            obs_f[f][g.index.to_numpy()] = v
    for f in FEATURES:
        sites[f] = obs_f[f]
    sites["in_mask"] = [sp.interval_contains(mask, c, a, a + 1) and sp.interval_contains(mask, c, max(b - 1, a), max(b, a + 1))
                        for c, a, b in zip(sites["Chr"], sites["start"], sites["end"])]
    mid = ((sites["start"] + np.maximum(sites["end"], sites["start"] + 1)) // 2).to_numpy()
    sites["bin"] = sp.bin_index(sites["Chr"].to_numpy(), mid, bins, bin_bp)
    sites.to_parquet(out / "sites.parquet", index=False)

    # chromosomes with almost no callable sequence (chrY: < 0.1% in >= 90% of
    # male libraries) cannot host a callability-matched null: their sites are
    # kept in the observed bins but left out of the permutation and enrichment
    callable_frac = {c: (mask[c][1] - mask[c][0]).sum() / L for c, L in chrom_len.items()}
    eligible = {c for c, f in callable_frac.items() if f >= dcfg["min_chrom_callable_fraction"]}
    sites["null_eligible"] = sites["Chr"].isin(eligible)
    sites.to_parquet(out / "sites.parquet", index=False)
    full = sites
    sites = full[full["null_eligible"]].reset_index(drop=True)
    obs_f = {f: sites[f].to_numpy(bool) for f in FEATURES}
    tot, bin_counts, both_ok = permute(sites, mask, ctx, {c: chrom_len[c] for c in eligible}, bins, bin_bp,
                                       dcfg["n_permutations"], scfg["spectrum"]["seed"], flank)
    n_perm = dcfg["n_permutations"]
    pd.DataFrame([{"n_permutations": n_perm, "sites": len(sites), "sites_excluded_low_callability_chrom": int((~full["null_eligible"]).sum()),
                   "excluded_chromosomes": ",".join(sorted(set(chrom_len) - eligible)),
                   "placements_both_ends_callable_fraction": both_ok / (n_perm * len(sites)),
                   "observed_sites_both_ends_in_mask": float(sites["in_mask"].mean()),
                   "observed_calls_both_ends_in_mask": float((sites["in_mask"] * sites["carriers"]).sum() / sites["carriers"].sum())}]
                 ).to_csv(out / "permutation_meta.tsv", sep="\t", index=False)
    # enrichment
    groups = site_groups(sites)
    w = sites["carriers"].to_numpy(float)
    rows = []
    for f in FEATURES:
        for (sn, gn), gm in groups.items():
            for u in ("sites", "calls"):
                m = obs_f[f] & gm
                o = float(m.sum()) if u == "sites" else float(w[m].sum())
                denom = float(gm.sum()) if u == "sites" else float(w[gm].sum())
                perm = tot[(f, (sn, gn), u)]
                fold, lo, hi, pval = sp.fold_ci(o, perm)
                rows.append({"feature": f, "site_set": sn, "group": gn, "unit": u, "n": denom, "observed": o,
                             "observed_fraction": o / denom, "expected_mean": perm.mean(),
                             "expected_fraction": perm.mean() / denom,
                             "fold": fold, "ci_lo": lo, "ci_hi": hi, "p_empirical": pval})
    pd.DataFrame(rows).to_csv(out / "enrichment.tsv", sep="\t", index=False)

    # bins + hotspots
    sites = full
    cs = call_sites.merge(sites[["site", "bin"]], on="site")
    bins["sites"] = np.bincount(sites["bin"], minlength=len(bins))
    bins["headline_sites"] = np.bincount(sites.loc[sites["headline_class"], "bin"], minlength=len(bins))
    bins["null_eligible"] = bins["chrom"].isin(eligible)
    bins["calls"] = np.bincount(cs["bin"], minlength=len(bins))
    bins["carriers"] = cs.groupby("bin")["individual_id"].nunique().reindex(range(len(bins))).fillna(0).astype(int).to_numpy()
    cb = np.zeros(len(bins))
    for c, g in bins.groupby("chrom", sort=False):
        st, en = mask.get(c, (np.array([]), np.array([])))
        if len(st):
            cb[g.index.to_numpy()] = [np.clip(np.minimum(en, e) - np.maximum(st, s), 0, None).sum()
                                      for s, e in zip(g["start"], g["end"])]
    bins["callable_fraction"] = cb / (bins["end"] - bins["start"])
    bins["expected_sites"] = bin_counts.mean(0)
    thr = sp.hotspot_threshold(bin_counts.max(1), dcfg["hotspot_fwer"])
    bins["hotspot"] = bins["sites"] > thr
    bins["obs_exp"] = bins["sites"] / np.where(bins["expected_sites"] > 0, bins["expected_sites"], np.nan)
    bins["hotspot_threshold"] = thr
    bins.to_csv(out / "bins.tsv", sep="\t", index=False)

    ng = genomes.groupby("stratum").size()
    hs = []
    cut = dcfg["hotspot_context_fraction"]
    for b in bins.index[bins["hotspot"]]:
        s = sites[sites["bin"] == b]
        c = cs[cs["bin"] == b]
        rate = {st: c.loc[c["stratum"] == st, "individual_id"].nunique() / ng.get(st, np.nan) for st in sp.PLATFORMS}
        rv = np.array(list(rate.values()))
        ratio = rv.max() / rv.min() if rv.min() > 0 else np.inf
        sd, tr, sub = s["breakend_SD"].mean(), s["breakend_TR"].mean(), s["subtelomeric"].mean() >= 0.5
        ctxc = sp.classify_hotspot(sd, tr, sub, cut)
        callf = bins.at[b, "callable_fraction"]
        flags = []
        if callf < 0.5:
            flags.append("bin <50% callable")
        if ratio > 3:
            flags.append("platform carrier-rate ratio >3")
        genes = (s.assign(g=s["core_genes"].str.split(",")).explode("g").query("g != ''")
                 .groupby("g")["carriers"].sum().sort_values(ascending=False).head(8).index.tolist())
        hs.append({"bin": b, "chrom": bins.at[b, "chrom"], "start": bins.at[b, "start"], "end": bins.at[b, "end"],
                   "sites": int(bins.at[b, "sites"]), "expected_sites": bins.at[b, "expected_sites"],
                   "threshold": thr, "headline_sites": int(bins.at[b, "headline_sites"]),
                   "calls": int(bins.at[b, "calls"]), "carriers": int(bins.at[b, "carriers"]),
                   "sd_breakend_fraction": sd, "tr_breakend_fraction": tr, "subtelomeric_fraction": s["subtelomeric"].mean(),
                   "context_class": ctxc, "callable_fraction": callf,
                   **{f"carrier_rate_{st}": rate[st] for st in sp.PLATFORMS}, "platform_rate_ratio": ratio,
                   "assessment": "possible mapping artefact" if flags else "consistent across platforms, callable",
                   "flags": "; ".join(flags), "top_classes": ",".join(s["Cmplx_Class"].value_counts().head(3).index),
                   "genes": ",".join(genes)})
    hot = pd.DataFrame(hs)
    hot.to_csv(out / "hotspots.tsv", sep="\t", index=False)
    if len(hot):
        hot = hot.sort_values(["chrom", "start"])
        reg, cur = [], None
        for r in hot.itertuples():
            if cur and cur["chrom"] == r.chrom and cur["end"] == r.start:
                cur["end"] = r.end; cur["sites"] += r.sites; cur["bins"] += 1
                cur["classes"].add(r.context_class); cur["assess"].add(r.assessment)
            else:
                if cur:
                    reg.append(cur)
                cur = {"chrom": r.chrom, "start": r.start, "end": r.end, "sites": r.sites, "bins": 1,
                       "classes": {r.context_class}, "assess": {r.assessment}}
        reg.append(cur)
        rg = pd.DataFrame(reg)
        rg["context_classes"] = rg.pop("classes").map(lambda x: ",".join(sorted(x)))
        rg["assessments"] = rg.pop("assess").map(lambda x: ",".join(sorted(x)))
        rg.to_csv(out / "hotspot_regions.tsv", sep="\t", index=False)
    print(f"threshold {thr}; hotspot bins {int(bins['hotspot'].sum())}")
    print(pd.DataFrame(rows).query("unit == 'sites'")[["feature", "site_set", "group", "observed_fraction", "expected_fraction", "fold", "ci_lo", "ci_hi"]].to_string(index=False))


if __name__ == "__main__":
    main()
