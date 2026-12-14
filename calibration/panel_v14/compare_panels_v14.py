#!/usr/bin/env python3
"""Panel deltas, panel-v1.3 -> panel-v1.4 (docs/panel_v1.4/README.md section 6).

  compare_panels_v14.py --v13 REL13 --v14 REL14 --status docs/panel_v1.4/library_status.tsv \\
      --out OUTDIR

REL = a release directory (results/panel/release). Writes OUTDIR/panel_deltas.tsv + .md
(composition, catalog sizes, carriers per junction site, site gain/loss, allele-frequency
shifts and frequency-class changes of matched sites, panel CxSV loci, copy-number PoN
strata and segments, callability), site_carrier_bins.tsv, pon_strata.tsv and
af_shift_hist.tsv.

Junction sites are matched on their full key (chrom1, pos1, chrom2, pos2, svtype, svlen).
'Expected' carriers of a panel-v1.3 site = its carrier individuals that are still panel
members; a site whose expected carriers are none should disappear. Sites are re-clustered
in panel-v1.4 (build_panel_sites.py), so a site can also move (key changes) when a removed
library's junction had anchored its cluster.
Frequency classes of a site (site-level view of the patient matcher's privacy): singleton
(1 carrier individual), rare (2-4), common (>= 5); 'gone' = no site with the key.
"""
import argparse
import csv
import json
import os
from collections import Counter

import numpy as np
import pandas as pd

KEY = ["chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen"]


def fclass(n):
    return "gone" if n <= 0 else "singleton" if n == 1 else "rare (2-4)" if n <= 4 else "common (>=5)"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--v13", required=True); ap.add_argument("--v14", required=True)
    ap.add_argument("--status", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    st = pd.read_csv(a.status, sep="\t")
    member_ind = set(st.loc[st.status == "member", "individual_id"])
    rows = []

    def add(section, q, v13, v14, note=""):
        d = ""
        if isinstance(v13, (int, float, np.integer, np.floating)) and isinstance(v14, (int, float, np.integer, np.floating)):
            d = v14 - v13
            d = f"{d:+,}" if isinstance(d, (int, np.integer)) else f"{d:+.4f}"
        f = lambda x: f"{x:,}" if isinstance(x, (int, np.integer)) else (f"{x:.4f}" if isinstance(x, (float, np.floating)) else str(x))
        rows.append({"section": section, "quantity": q, "panel-v1.3": f(v13), "panel-v1.4": f(v14), "delta": d, "note": note})

    rel = {}
    for v, d in (("13", a.v13), ("14", a.v14)):
        rel[v] = json.load(open(f"{d}/release.json"))
    add("release", "release id", rel["13"]["release_id"], rel["14"]["release_id"])
    add("release", "calling fingerprint", rel["13"]["calling_fingerprint"]["sha256"][:12],
        rel["14"]["calling_fingerprint"]["sha256"][:12],
        "identical" if rel["13"]["calling_fingerprint"]["sha256"] == rel["14"]["calling_fingerprint"]["sha256"] else "DIFFERENT")

    # ---- composition ----------------------------------------------------------------
    ps = {v: pd.read_csv(f"{d}/panel_summary.tsv", sep="\t") for v, d in (("13", a.v13), ("14", a.v14))}
    for _, r in ps["13"].iterrows():
        r14 = ps["14"][(ps["14"].level == r.level) & (ps["14"].name == r["name"])]
        r14 = r14.iloc[0] if len(r14) else None
        lab = "all" if r.level == "total" else f"{r.level} {r['name']}"
        add("composition", f"libraries ({lab})", int(r.n_samples), int(r14.n_samples) if r14 is not None else 0)
        add("composition", f"individuals ({lab})", int(r.n_individuals), int(r14.n_individuals) if r14 is not None else 0)
        add("catalog", f"per-genome CxSV calls ({lab})", int(r.n_cxsv_calls), int(r14.n_cxsv_calls) if r14 is not None else 0)
    pi = {v: pd.read_csv(f"{d}/panel_individuals.tsv", sep="\t") for v, d in (("13", a.v13), ("14", a.v14))}
    for col in ("superpopulation", "sex"):
        c13, c14 = pi["13"][col].value_counts(), pi["14"][col].value_counts()
        for k in sorted(set(c13.index) | set(c14.index)):
            add("composition", f"individuals, {col} {k}", int(c13.get(k, 0)), int(c14.get(k, 0)))
    # libraries per individual from the release's callability samples table (one row per library)
    multi = {v: int((pd.read_csv(f"{d}/callability/samples.tsv", sep="\t")["individual_id"].value_counts() > 1).sum())
             for v, d in (("13", a.v13), ("14", a.v14))}
    add("composition", "individuals with > 1 library", multi["13"], multi["14"])
    calls = {}
    for v, d in (("13", a.v13), ("14", a.v14)):
        cc = pd.read_csv(f"{d}/panel_cxsv_calls.tsv", sep="\t", usecols=["Cohort", "Sample_ID"])
        calls[v] = cc.groupby(["Cohort", "Sample_ID"]).size()
    add("catalog", "median CxSV calls per genome", float(calls["13"].median()), float(calls["14"].median()))

    # ---- junction sites -----------------------------------------------------------------
    car = {}
    for v, d in (("13", a.v13), ("14", a.v14)):
        car[v] = pd.read_csv(f"{d}/panel_junction_carriers.tsv", sep="\t", usecols=KEY + ["n_carriers", "carriers"],
                             dtype={"svlen": str, "chrom1": str, "chrom2": str})
        af = pd.read_csv(f"{d}/panel_junction_sites.tsv", sep="\t", usecols=KEY + ["ac", "an", "af"],
                         dtype={"svlen": str, "chrom1": str, "chrom2": str})
        car[v] = car[v].merge(af, on=KEY, how="left", validate="one_to_one")
    n13, n14 = len(car["13"]), len(car["14"])
    add("junction sites", "junction sites", n13, n14)
    for v in ("13", "14"):
        car[v]["fclass"] = car[v]["n_carriers"].map(fclass)
    s1 = {v: float((car[v].n_carriers == 1).mean()) for v in car}
    add("junction sites", "share of sites seen in one individual", s1["13"], s1["14"])
    an = {v: int(car[v]["an"].max()) for v in car}
    add("junction sites", "allele number (an, autosomes)", an["13"], an["14"])
    bins = [1, 2, 3, 5, 10, 50, 100, 500, 10 ** 9]
    labels = ["1", "2", "3-4", "5-9", "10-49", "50-99", "100-499", ">=500"]
    hb = []
    for v in car:
        cnt = pd.cut(car[v].n_carriers, bins=bins, right=False, labels=labels).value_counts().reindex(labels)
        for lab, x in cnt.items():
            hb.append({"release": f"panel-v1.{v[1]}", "carrier_individuals": lab, "sites": int(x)})
    pd.DataFrame(hb).to_csv(f"{a.out}/site_carrier_bins.tsv", sep="\t", index=False)
    for lab in labels:
        x13 = next(h["sites"] for h in hb if h["release"] == "panel-v1.3" and h["carrier_individuals"] == lab)
        x14 = next(h["sites"] for h in hb if h["release"] == "panel-v1.4" and h["carrier_individuals"] == lab)
        add("junction sites", f"sites with {lab} carrier individuals", x13, x14)

    # expected carriers of v1.3 sites under the v1.4 membership
    exp = car["13"]["carriers"].astype(str).map(lambda s: sum(1 for x in s.split(",") if x in member_ind))
    car["13"]["n_expected"] = exp
    m = car["13"].merge(car["14"], on=KEY, how="outer", suffixes=("_13", "_14"), indicator=True)
    both = m[m["_merge"] == "both"]
    only13 = m[m["_merge"] == "left_only"]
    only14 = m[m["_merge"] == "right_only"]
    add("site matching", "sites with the same key in both", len(both), len(both))
    add("site matching", "v1.3 sites without a v1.4 site of the same key", len(only13), "",
        f"{int((only13.n_expected == 0).sum()):,} carried only by removed genomes (expected loss); "
        f"{int((only13.n_expected > 0).sum()):,} with remaining carriers (re-clustered / moved)")
    add("site matching", "v1.4 sites without a v1.3 site of the same key", "", len(only14),
        "new keys from re-clustering")
    lost_exp = int((car["13"].n_expected == 0).sum())
    add("site matching", "v1.3 sites whose carriers are all non-members", lost_exp, "")
    agree = int((both.n_carriers_14 == both.n_expected).sum())
    add("site matching", "matched sites: v1.4 carriers = v1.3 carriers among members", agree, "",
        f"of {len(both):,}; fewer {int((both.n_carriers_14 < both.n_expected).sum()):,}, more {int((both.n_carriers_14 > both.n_expected).sum()):,}")
    # frequency-class transitions (all v1.3 sites; a moved site counts as 'gone' under its old key)
    m13 = car["13"].merge(car["14"][KEY + ["n_carriers"]], on=KEY, how="left", suffixes=("", "_14"))
    m13["n_carriers_14"] = m13["n_carriers_14"].fillna(0).astype(int)
    tr = Counter(zip(m13["n_carriers"].map(fclass), m13["n_carriers_14"].map(fclass)))
    for (x, y), k in sorted(tr.items()):
        if x != y:
            add("frequency class", f"v1.3 {x} -> v1.4 {y}", int(k), "", "site-level; key-matched")
    add("frequency class", "v1.3 sites keeping their class", int(sum(k for (x, y), k in tr.items() if x == y)), "")
    # AF shifts on matched sites
    d_af = (both["af_14"] - both["af_13"]).astype(float)
    add("allele frequency", "matched sites: median AF v1.3 / v1.4", float(both.af_13.median()), float(both.af_14.median()))
    add("allele frequency", "matched sites: mean AF shift (v1.4 - v1.3)", 0.0, float(d_af.mean()))
    add("allele frequency", "matched sites: |AF shift| > 0.001", "", int((d_af.abs() > 0.001).sum()))
    add("allele frequency", "matched sites: |AF shift| > 0.01", "", int((d_af.abs() > 0.01).sum()))
    add("allele frequency", "matched sites: max |AF shift|", "", float(d_af.abs().max()))
    for thr in (0.01, 0.05):
        up = int(((both.af_13 < thr) & (both.af_14 >= thr)).sum()); dn = int(((both.af_13 >= thr) & (both.af_14 < thr)).sum())
        add("allele frequency", f"matched sites crossing AF {thr:g} (up / down)", "", f"{up:,} / {dn:,}")
    h = np.histogram(d_af, bins=[-1, -0.01, -0.001, -1e-9, 1e-9, 0.001, 0.01, 1])
    pd.DataFrame({"af_shift_from": h[1][:-1], "af_shift_to": h[1][1:], "sites": h[0]}).to_csv(
        f"{a.out}/af_shift_hist.tsv", sep="\t", index=False)

    # ---- panel CxSV loci ---------------------------------------------------------------
    lo = {v: pd.read_csv(f"{d}/panel_cxsv_loci.tsv", sep="\t") for v, d in (("13", a.v13), ("14", a.v14))}
    add("panel CxSV loci", "panel CxSV loci (merged intervals)", len(lo["13"]), len(lo["14"]))
    for thr in (1, 2, 10, 100):
        add("panel CxSV loci", f"loci with >= {thr} carrier individuals",
            int((lo["13"].N_Individuals >= thr).sum()), int((lo["14"].N_Individuals >= thr).sum()))
    add("panel CxSV loci", "median carrier individuals per locus", float(lo["13"].N_Individuals.median()),
        float(lo["14"].N_Individuals.median()))
    lm = lo["13"].merge(lo["14"], on=["Chr", "Start", "End"], how="inner", suffixes=("_13", "_14"))
    add("panel CxSV loci", "loci with identical interval in both", len(lm), len(lm),
        f"carrier count changed at {int((lm.N_Individuals_13 != lm.N_Individuals_14).sum()):,}; "
        f"median change {float((lm.N_Individuals_14 - lm.N_Individuals_13).median()):+.0f}")

    # ---- copy number ------------------------------------------------------------------------
    pm = {v: pd.read_csv(f"{d}/cn/pon/pon_members.tsv", sep="\t") for v, d in (("13", a.v13), ("14", a.v14))}
    prow = []
    for s in sorted(set(pm["13"].stratum) | set(pm["14"].stratum)):
        for v in pm:
            x = pm[v][pm[v].stratum == s]
            prow.append({"release": f"panel-v1.{v[1]}", "stratum": s, "libraries": len(x),
                         "in_pon": int((x.in_pon == "yes").sum()),
                         "chrX_ref_male": int(((x.in_sex_reference == "yes") & (x.sex == "male")).sum()),
                         "chrX_ref_female": int(((x.in_sex_reference == "yes") & (x.sex == "female")).sum()),
                         "sex_call_ambiguous": int((x.sex_call == "ambiguous").sum()),
                         "sexchrom_public_no": int((~x.sexchrom_public.astype(str).str.startswith("yes")).sum())})
    pp = pd.DataFrame(prow)
    pp.to_csv(f"{a.out}/pon_strata.tsv", sep="\t", index=False)
    for s in sorted(set(pp.stratum)):
        g = pp[pp.stratum == s].set_index("release")
        for col, lab in (("in_pon", "PoN members"), ("chrX_ref_male", "male sex reference"),
                         ("chrX_ref_female", "female sex reference"), ("sexchrom_public_no", "excluded from chrX/chrY public counting")):
            add("CN PoN", f"{s}: {lab}", int(g.loc["panel-v1.3", col]) if "panel-v1.3" in g.index else 0,
                int(g.loc["panel-v1.4", col]) if "panel-v1.4" in g.index else 0)
    add("CN PoN", "all strata: PoN members", int((pm["13"].in_pon == "yes").sum()), int((pm["14"].in_pon == "yes").sum()))
    seg = {v: pd.read_csv(f"{d}/cn/panel_cn_segments.tsv", sep="\t", usecols=["key", "chrom"]) for v, d in (("13", a.v13), ("14", a.v14))}
    add("CN segments", "panel CN segments", len(seg["13"]), len(seg["14"]))
    add("CN segments", "CN segments per library (mean)", len(seg["13"]) / len(pm["13"]), len(seg["14"]) / len(pm["14"]))
    k14 = set(pm["14"]["key"])
    add("CN segments", "CN segments of the v1.4 members", int(seg["13"].key.isin(k14).sum()), len(seg["14"]),
        "member libraries re-segmented against the v1.4 PoN")

    # ---- callability --------------------------------------------------------------------------
    cs = {}
    for v, d in (("13", a.v13), ("14", a.v14)):
        x = pd.read_csv(f"{d}/panel_callability_summary.tsv", sep="\t")
        cs[v] = x[x.level == "sites"].set_index("name")["value"]
    for k in cs["13"].index:
        add("callability", f"sites {k}", int(cs["13"][k]), int(cs["14"].get(k, 0)))
    nmask = {v: len(pd.read_csv(f"{d}/callability/samples.tsv", sep="\t")) for v, d in (("13", a.v13), ("14", a.v14))}
    add("callability", "per-sample callability masks", nmask["13"], nmask["14"])

    # ---- Sniffles2 population ----------------------------------------------------------------
    fs = {}
    for v, d in (("13", a.v13), ("14", a.v14)):
        x = pd.read_csv(f"{d}/panel_frequency_comparison_summary.tsv", sep="\t")
        fs[v] = dict(zip(x.statistic, x.value))
    for k in fs["13"]:
        try:
            num = lambda x: int(float(x)) if float(x).is_integer() else float(x)
            add("Sniffles2 population", k, num(fs["13"][k]), num(fs["14"][k]))
        except (ValueError, KeyError, TypeError):
            add("Sniffles2 population", k, fs["13"][k], fs["14"].get(k, ""))
    mf = {v: sum(1 for _ in open(f"{d}/release_manifest.tsv")) - 1 for v, d in (("13", a.v13), ("14", a.v14))}
    add("release", "files in release_manifest.tsv", mf["13"], mf["14"])

    out = pd.DataFrame(rows)
    out.to_csv(f"{a.out}/panel_deltas.tsv", sep="\t", index=False)
    with open(f"{a.out}/panel_deltas.md", "w") as fh:
        fh.write("| section | quantity | panel-v1.3 | panel-v1.4 | delta | note |\n|---|---|---:|---:|---:|---|\n")
        for r in rows:
            fh.write(f"| {r['section']} | {r['quantity']} | {r['panel-v1.3']} | {r['panel-v1.4']} | {r['delta']} | {r['note']} |\n")
    print(out.to_string(max_colwidth=60))


if __name__ == "__main__":
    main()
