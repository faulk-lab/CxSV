#!/usr/bin/env python
"""Site-level novelty of CxSV sites against public SV catalogues (frequency track, step 4).

For every site with >= 1 unrelated carrier, the representative (leader)
linked-core junctions are matched against each catalogue's shared-schema
junction-site table with the panel_match rule (workflow/lib/cxsv_matching
SiteIndex.query on point sites: svtype and contigs agree, both ends within
``tol_bp``, INS length ratio >= 0.5). A site is 'known' in a catalogue when
>= ``known_fraction`` of its junctions match, 'partial' when some match, and
'novel' when none do. A type-agnostic breakend-level match (both ends within
``tol_bp`` of any catalogue breakend) is reported alongside, because
catalogues write complex alleles as different record types.

This is SITE-LEVEL novelty. HGSVC3 (19) and HPRC r2 (50) individuals are in
our panel and CoLoRSdb includes HPRC samples, so the catalogues are not
independent of the panel, and the comparison is not a detection-efficiency
comparison (Part B, held).

Inputs  part_a/frequency/{sites,site_junctions,site_members}.parquet,
        external catalogue junction-site tables, inventory/individuals.tsv
Outputs part_a/frequency/novelty/: site_novelty.tsv (per site x catalogue),
        novelty_summary.tsv (catalogue x group/class x frequency bin)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "workflow" / "lib"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import cxsv_matching as cm  # noqa: E402
from analysis.population.lib import frequency as fq  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib.sites import BreakendIndex  # noqa: E402
from frequency_sites import _yaml  # noqa: E402

CAT_COLS = ["chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen"]


def load_catalogue(path, query, tol):
    """Catalogue rows whose pos1 lies within tol of a query pos1 (type-aware index)
    and all breakends (type-agnostic index)."""
    df = pd.read_csv(path, sep="\t", usecols=CAT_COLS, dtype={"chrom1": str, "chrom2": str, "svtype": str,
                                                              "svlen": str})
    be = BreakendIndex(df[["chrom1", "pos1", "chrom2", "pos2"]].to_dict("records"))
    keep = np.zeros(len(df), bool)
    for c, g in df.groupby("chrom1").indices.items():
        q = query.get(c)
        if q is None:
            continue
        p = df["pos1"].to_numpy()[g]
        i = np.searchsorted(q, p - tol)
        keep[g] = (i < len(q)) & (q[np.minimum(i, len(q) - 1)] <= p + tol)
    sub = df[keep]
    sites = [cm.point_site(r.svtype, r.chrom1, int(r.pos1), r.chrom2, int(r.pos2), cm.parse_svlen(r.svlen))
             for r in sub.itertuples()]
    return cm.SiteIndex(sites), be, len(df)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--track-config", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    nc = _yaml(a.track_config)["novelty"]
    tol, ratio, known = int(nc["tol_bp"]), float(nc["ins_len_ratio"]), float(nc["known_fraction"])
    out_dir = Path(cfg["paths"]["out_dir"])
    fdir = out_dir / "frequency"
    dest = fdir / "novelty"
    dest.mkdir(parents=True, exist_ok=True)
    sites = pd.read_parquet(fdir / "sites.parquet")
    sites = sites[sites["n_carriers"] > 0]
    jn = pd.read_parquet(fdir / "site_junctions.parquet")
    jn = jn[jn["site_id"].isin(set(sites["site_id"]))]
    jn["svlen"] = jn["svlen"].astype(int)
    js = jn.to_dict("records")
    query = {c: np.sort(g["pos1"].to_numpy()) for c, g in jn.groupby("chrom1")}

    # carriers that are catalogue individuals (panel overlap disclosure)
    ind = pd.read_csv(out_dir / "inventory" / "individuals.tsv", sep="\t")
    cat_inds = set(ind.loc[ind["in_hgsvc3"].astype(bool) | ind["in_hprc_r2"].astype(bool), "individual_id"])
    mem = pd.read_parquet(fdir / "site_members.parquet")
    carried_by_cat = set(mem.loc[mem["individual_id"].isin(cat_inds), "site_id"])

    per_site = []
    any_hit = np.zeros(len(js), bool)
    for name, rel in nc["catalogues"].items():
        path = str(Path(cfg["paths"]["external_catalogues"]) / rel)
        index, be, n_rows = load_catalogue(path, query, tol)
        hit = np.array([bool(index.query(j, tol, ratio)) for j in js])
        be_hit = np.array([be.near(j["chrom1"], int(j["pos1"]), tol) and be.near(j["chrom2"], int(j["pos2"]), tol)
                           for j in js])
        any_hit |= hit
        df = pd.DataFrame({"site_id": jn["site_id"].to_numpy(), "hit": hit, "be_hit": be_hit})
        g = df.groupby("site_id").agg(n_junctions=("hit", "size"), n_matched=("hit", "sum"),
                                      n_be_matched=("be_hit", "sum")).reset_index()
        g["catalogue"] = name
        g["catalogue_rows"] = n_rows
        per_site.append(g)
        print(f"{name}: {n_rows} rows; junction match {hit.mean():.3f}; breakend match {be_hit.mean():.3f}",
              flush=True)
    df = pd.DataFrame({"site_id": jn["site_id"].to_numpy(), "hit": any_hit})
    g = df.groupby("site_id").agg(n_junctions=("hit", "size"), n_matched=("hit", "sum")).reset_index()
    g["n_be_matched"] = np.nan
    g["catalogue"] = "any"
    g["catalogue_rows"] = np.nan
    per_site.append(g)
    ps = pd.concat(per_site, ignore_index=True)
    ps["match_fraction"] = ps["n_matched"] / ps["n_junctions"]
    ps["be_match_fraction"] = ps["n_be_matched"] / ps["n_junctions"]
    ps["status"] = [fq.novelty_status(f, known) for f in ps["match_fraction"]]
    ps["be_status"] = [fq.novelty_status(f, known) if not np.isnan(f) else "" for f in ps["be_match_fraction"]]
    meta = sites[["site_id", "cmplx_class", "headline", "freq_bin", "n_carriers", "mode"]].copy()
    meta["carried_by_catalogue_individual"] = meta["site_id"].isin(carried_by_cat)
    ps = ps.merge(meta, on="site_id", how="right")      # span-mode sites (no junctions) -> NaN rows
    no_j = ps["catalogue"].isna()
    print(f"{int(no_j.sum())} span-mode sites have no junctions and are not assessed", flush=True)
    ps = ps[~no_j]
    ps.to_csv(dest / "site_novelty.tsv", sep="\t", index=False)

    rows = []
    for cat, gc in ps.groupby("catalogue"):
        groups = [("group", "all", gc), ("group", "headline", gc[gc["headline"]]),
                  ("group", "supplement", gc[~gc["headline"]])] + [("class", k, v) for k, v in
                                                                      gc.groupby("cmplx_class")]
        for level, name, g in groups:
            for b, gb in [("all", g)] + list(g.groupby("freq_bin")):
                for carried in ("any", True, False):
                    gg = gb if carried == "any" else gb[gb["carried_by_catalogue_individual"] == carried]
                    if gg.empty:
                        continue
                    vc = gg["status"].value_counts()
                    bvc = gg["be_status"].value_counts()
                    rows.append({"catalogue": cat, "level": level, "name": name, "freq_bin": b,
                                 "carried_by_catalogue_individual": carried, "n_sites": len(gg),
                                 **{f"frac_{s}": vc.get(s, 0) / len(gg) for s in ("known", "partial", "novel")},
                                 **{f"be_frac_{s}": bvc.get(s, 0) / len(gg) for s in ("known", "partial", "novel")},
                                 "mean_match_fraction": float(gg["match_fraction"].mean())})
    summ = pd.DataFrame(rows)
    summ.to_csv(dest / "novelty_summary.tsv", sep="\t", index=False)
    show = summ[(summ["level"] == "group") & (summ["carried_by_catalogue_individual"] == "any")
                & (summ["name"] != "supplement")]
    print(show[["catalogue", "name", "freq_bin", "n_sites", "frac_known", "frac_partial", "frac_novel",
                "be_frac_known", "be_frac_novel"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
