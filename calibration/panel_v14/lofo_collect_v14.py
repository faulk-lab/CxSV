#!/usr/bin/env python3
"""panel-v1.4 healthy calibration vs panel-v1.3: per-genome Tier counts, strata and the
manuscript's healthy-specificity numbers, side by side (docs/panel_v1.4/README.md).

  lofo_collect_v14.py --v13 CAL13/persample --v14 CAL14/persample \\
      --v13-per-genome v13/deliverables/lofo_v13_per_genome.tsv \\
      --status docs/panel_v1.4/library_status.tsv \\
      --v14-pon-members REL14/cn/pon/pon_members.tsv --v14-samples SAMPLES14 \\
      --scoring config/scoring.yaml --out OUTDIR

Three columns for every number:
  v1.3 (all)      the 1,619 panel-v1.3 genomes scored against panel-v1.3 (the manuscript
                  draft 0.5 values; recomputed here from the same per-genome files);
  v1.3 (members)  the same panel-v1.3 scores, restricted to the 1,560 panel-v1.4 members
                  (separates the composition effect from the panel effect);
  v1.4            the 1,560 members scored against panel-v1.4, own family left out.
Tier is the reported `Tier` (after the population ceiling, library-QC conservative mode
and the depth-noise gate); Tier 1 = Tier1_high_priority.

Outputs (OUTDIR): lofo_v14_per_genome.tsv, lofo_v14_strata.tsv, lofo_v14_tier1_loci.tsv,
lofo_v14_tier1_changes.tsv (members: lost / gained Tier 1 by locus id),
status_transitions.tsv (Panel_Status of every member locus, v1.3 -> v1.4, all loci and
Tier 1 loci), calibration_v13_v14.tsv + .md (the side-by-side table).
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict

import yaml

csv.field_size_limit(10 ** 9)
T1, T2, T3, BEN = "Tier1_high_priority", "Tier2", "Tier3", "Benign_likely"
PLAT = {"ONT_LRSC_R10": "R10", "ONT_LRSC_R9": "R9", "ONT_1kGP_1019": "ONT_1kGP_1019", "PacBio_HiFi": "PacBio"}
PLAT_LABEL = {"ONT_1kGP_1019": "ONT 1kGP", "R10": "LRSC R10", "R9": "LRSC R9", "PacBio": "PacBio HiFi"}
CN_CLASSES = {"DUP-TRP_INV-DUP", "DUP-TRP/INV-DUP", "CN_nested_gain", "CN_linked_gain", "CN_linked_loss",
              "CN_linked_gain_loss"}
COV_BINS = [("<5x", 0, 5), ("5-10x", 5, 10), ("10-20x", 10, 20), ("20-30x", 20, 30), (">=30x", 30, 1e9)]


def read_tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def is_cn(r):
    return r["Cmplx_Class"] in CN_CLASSES or "CN_linked" in (r.get("CxSV_Criteria") or "")


def genome_summary(rows):
    t1 = [r for r in rows if r["Tier"] == T1]
    return {
        "loci": len(rows), "T1": len(t1), "T2": sum(r["Tier"] == T2 for r in rows),
        "T3": sum(r["Tier"] == T3 for r in rows), "benign": sum(r["Tier"] == BEN for r in rows),
        "T1_private": sum(r["Panel_Status"] == "private" for r in t1),
        "T1_shared": sum(r["Panel_Status"] == "shared_junctions" for r in t1),
        "T1_public": sum(r["Panel_Status"] == "public" for r in t1),
        "capped_public": sum((r.get("Tier_Ceiling") or "not_applied") not in ("not_applied", "") for r in rows),
        "chrXY_T1": sum(r["Chr"] in ("chrX", "chrY") for r in t1),
        "chrX_T1": sum(r["Chr"] == "chrX" for r in t1),
        "CN_T1": sum(is_cn(r) for r in t1),
        "CN_T1_classes": Counter(r["Cmplx_Class"] for r in t1 if is_cn(r)),
        "depth_gate": (rows[0].get("Depth_Noise_Gate", "NA") if rows else "NA"),
        "depth_gate_demoted": sum((r.get("Depth_Noise_Gate") or "").startswith("demoted") for r in rows),
        "libqc_demoted": sum((r.get("Library_QC_Gate") or "").startswith("demoted") for r in rows),
        "libqc_kept": sum((r.get("Library_QC_Gate") or "").startswith("kept") for r in rows),
        "dosage_sum": sum(float(r.get("gene_dosage_points") or 0) for r in t1),
        "dosage_nonzero": sum(abs(float(r.get("gene_dosage_points") or 0)) > 1e-9 for r in t1),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for k in ("--v13", "--v14", "--v13-per-genome", "--status", "--v14-pon-members", "--v14-samples",
              "--scoring", "--out"):
        ap.add_argument(k, required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)

    status = {(r["cohort"], r["sample_id"]): r for r in read_tsv(a.status)}
    members = {k for k, r in status.items() if r["status"] == "member"}
    g13 = {(r["cohort"], r["sample_id"]): r for r in read_tsv(a.v13_per_genome)}
    pon14 = {tuple(r["key"].split("/", 1)): r for r in read_tsv(a.v14_pon_members)}
    sig_max = (yaml.safe_load(open(a.scoring)).get("depth_noise") or {}).get("sigma_max") or {}

    per, t1rows, changes = [], [], []
    trans_all, trans_t1 = Counter(), Counter()
    tot = {"v13_all": Counter(), "v13_mem": Counter(), "v14": Counter()}
    cn_cls = {"v13_all": Counter(), "v13_mem": Counter(), "v14": Counter()}
    missing = []
    for key in sorted(status):
        c, s = key
        st = status[key]
        f13 = f"{a.v13}/{c}/{s}/scores_LOFO.tsv"
        r13 = read_tsv(f13)
        s13 = genome_summary(r13)
        g = g13[key]
        row = {"cohort": c, "sample_id": s, "individual_id": st["individual_id"],
               "platform": PLAT[st["stratum"]], "coverage_x": float(st["coverage_x"]),
               "member": key in members, "library_qc_flag": st["library_qc_flag"],
               "sex_call_v13": g["sex_call"], "depth_noise_high_v13": g.get("depth_noise_high", "NA"),
               **{f"{k}_v13": v for k, v in s13.items() if k != "CN_T1_classes"}}
        if int(g["T1_v13"]) != s13["T1"]:
            sys.exit(f"{c}/{s}: v1.3 recount {s13['T1']} != per-genome table {g['T1_v13']}")
        for k in ("loci", "T1", "T2", "T3", "benign", "T1_private", "T1_shared", "T1_public", "capped_public",
                  "chrXY_T1", "chrX_T1", "CN_T1", "libqc_demoted", "libqc_kept", "dosage_nonzero"):
            tot["v13_all"][k] += s13[k]
        tot["v13_all"]["dosage_sum"] += s13["dosage_sum"]
        cn_cls["v13_all"].update(s13["CN_T1_classes"])
        if key in members:
            for k in ("loci", "T1", "T2", "T3", "benign", "T1_private", "T1_shared", "T1_public",
                      "capped_public", "chrXY_T1", "chrX_T1", "CN_T1", "dosage_nonzero"):
                tot["v13_mem"][k] += s13[k]
            tot["v13_mem"]["dosage_sum"] += s13["dosage_sum"]
            cn_cls["v13_mem"].update(s13["CN_T1_classes"])
            f14 = f"{a.v14}/{c}/{s}/scores_LOFO.tsv"
            if not os.path.exists(f14):
                missing.append(key); per.append(row); continue
            r14 = read_tsv(f14)
            s14 = genome_summary(r14)
            for k in ("loci", "T1", "T2", "T3", "benign", "T1_private", "T1_shared", "T1_public",
                      "capped_public", "chrXY_T1", "chrX_T1", "CN_T1", "dosage_nonzero", "depth_gate_demoted",
                      "libqc_demoted"):
                tot["v14"][k] += s14[k]
            tot["v14"]["dosage_sum"] += s14["dosage_sum"]
            cn_cls["v14"].update(s14["CN_T1_classes"])
            pm = pon14.get(key, {})
            stats = json.load(open(f"{a.v14_samples}/{c}/{s}/cn/stats.json"))
            sigma = stats.get("sigma")
            smax = sig_max.get(st["stratum"])
            row.update({f"{k}_v14": v for k, v in s14.items() if k != "CN_T1_classes"})
            row.update({"sex_call_v14": pm.get("sex_call", "NA"), "cn_sigma_v14": sigma, "sigma_max": smax,
                        "depth_noise_high_v14": (sigma is not None and smax is not None and sigma > smax)})
            by13 = {r["Locus_ID"]: r for r in r13}
            by14 = {r["Locus_ID"]: r for r in r14}
            for lid, r in by14.items():
                o = by13.get(lid)
                trans_all[(o["Panel_Status"] if o else "absent", r["Panel_Status"])] += 1
                if r["Tier"] == T1 or (o and o["Tier"] == T1):
                    trans_t1[(o["Panel_Status"] if o else "absent", r["Panel_Status"])] += 1
            for lid, o in by13.items():
                if lid not in by14:
                    trans_all[(o["Panel_Status"], "absent")] += 1
                    if o["Tier"] == T1:
                        trans_t1[(o["Panel_Status"], "absent")] += 1
            for r in r14:
                if r["Tier"] == T1:
                    t1rows.append({"cohort": c, "sample_id": s, "platform": row["platform"],
                                   "sex_call": row["sex_call_v14"], **{k: r.get(k, "") for k in (
                                       "Locus_ID", "Size", "Cmplx_Class", "CxSV_Criteria", "Panel_Status",
                                       "Panel_Carriers", "Panel_Callable", "Panel_Individuals", "Total_Score",
                                       "Tier", "Score_Tier", "Depth_Noise_Gate", "Top_Features", "Genes_Affected")}})
            for lid in sorted({x for x, r in by13.items() if r["Tier"] == T1} ^ {x for x, r in by14.items() if r["Tier"] == T1}):
                o, n = by13.get(lid), by14.get(lid)
                ch = "gained" if n is not None and n["Tier"] == T1 else "lost"
                why = []
                if o is None or n is None:
                    why.append("locus id only in " + ("v1.4" if o is None else "v1.3") + " (CN locus re-segmented or re-linked)")
                else:
                    if o["Panel_Status"] != n["Panel_Status"]:
                        why.append(f"panel status {o['Panel_Status']} -> {n['Panel_Status']}")
                    if o.get("Panel_Carriers") != n.get("Panel_Carriers"):
                        why.append(f"carriers {o.get('Panel_Carriers')} -> {n.get('Panel_Carriers')}")
                    d = {k[:-7]: round(float(n[k] or 0) - float(o[k] or 0), 3) for k in n
                         if k.endswith("_points") and k in o and (n[k] or o[k])}
                    d = {k: v for k, v in d.items() if abs(v) >= 0.005}
                    if d:
                        why.append("points " + ", ".join(f"{k} {v:+.2f}" for k, v in sorted(d.items(), key=lambda x: -abs(x[1]))))
                    if (n.get("Depth_Noise_Gate") or "").startswith("demoted"):
                        why.append("depth-noise gate " + n["Depth_Noise_Gate"])
                    if (n.get("Tier_Ceiling") or "not_applied") not in ("not_applied", ""):
                        why.append("public cap")
                ref = n if n is not None else o
                changes.append({"cohort": c, "sample_id": s, "platform": row["platform"], "change": ch,
                                "locus": lid, "class": ref["Cmplx_Class"],
                                "score_v13": o["Total_Score"] if o else "NA", "tier_v13": o["Tier"] if o else "absent",
                                "score_v14": n["Total_Score"] if n else "NA", "tier_v14": n["Tier"] if n else "absent",
                                "status_v13": o["Panel_Status"] if o else "NA", "status_v14": n["Panel_Status"] if n else "NA",
                                "why": "; ".join(why)})
        per.append(row)

    v14 = [r for r in per if r["member"] and "T1_v14" in r]
    mem13 = [r for r in per if r["member"]]
    all13 = per

    def rate(rows, col):
        return round(sum(r[col] for r in rows) / len(rows), 4) if rows else None

    def strata_rows():
        out = []
        groups = [("all", lambda r, v: True)]
        groups += [(f"platform: {p}", (lambda p: lambda r, v: r["platform"] == p)(p))
                   for p in ("ONT_1kGP_1019", "R10", "R9", "PacBio")]
        groups += [(f"sex_call: {x}", (lambda x: lambda r, v: r[f"sex_call_{v}"] == x)(x))
                   for x in ("male", "female", "ambiguous")]
        groups += [(f"coverage: {n}", (lambda lo, hi: lambda r, v: lo <= r["coverage_x"] < hi)(lo, hi))
                   for n, lo, hi in COV_BINS]
        groups += [("library QC: PASS", lambda r, v: r["library_qc_flag"] != "True"),
                   ("library QC: FLAG", lambda r, v: r["library_qc_flag"] == "True"),
                   ("depth noise: high (D3)", lambda r, v: str(r.get(f"depth_noise_high_{v}")) == "True")]
        for name, f in groups:
            a13 = [r for r in all13 if f(r, "v13")]
            m13 = [r for r in mem13 if f(r, "v13")]
            n14 = [r for r in v14 if f(r, "v14")]
            out.append({"stratum": name,
                        "genomes_v13_all": len(a13), "T1_v13_all": sum(r["T1_v13"] for r in a13),
                        "T1_per_genome_v13_all": rate(a13, "T1_v13"),
                        "share_zero_T1_v13_all": round(sum(r["T1_v13"] == 0 for r in a13) / len(a13), 4) if a13 else None,
                        "genomes_v13_members": len(m13), "T1_per_genome_v13_members": rate(m13, "T1_v13"),
                        "genomes_v14": len(n14), "T1_v14": sum(r["T1_v14"] for r in n14),
                        "T1_per_genome_v14": rate(n14, "T1_v14"),
                        "share_zero_T1_v14": round(sum(r["T1_v14"] == 0 for r in n14) / len(n14), 4) if n14 else None,
                        "T2_per_genome_v13_all": rate(a13, "T2_v13"), "T2_per_genome_v14": rate(n14, "T2_v14")})
        return out

    strata = strata_rows()

    def write(name, rows):
        with open(f"{a.out}/{name}", "w", newline="") as fh:
            if not rows:
                return
            cols = list(dict.fromkeys(k for r in rows for k in r))
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
            w.writeheader(); w.writerows(rows)

    write("lofo_v14_per_genome.tsv", per)
    write("lofo_v14_strata.tsv", strata)
    write("lofo_v14_tier1_loci.tsv", t1rows)
    write("lofo_v14_tier1_changes.tsv", changes)
    write("status_transitions.tsv",
          [{"set": "all loci", "status_v13": k[0], "status_v14": k[1], "n": v} for k, v in sorted(trans_all.items())]
          + [{"set": "Tier 1 in either", "status_v13": k[0], "status_v14": k[1], "n": v} for k, v in sorted(trans_t1.items())])

    # ---- side-by-side calibration table ------------------------------------------------
    S = {r["stratum"]: r for r in strata}
    n = {"v13_all": len(all13), "v13_mem": len(mem13), "v14": len(v14)}

    def fmt(x, d=4):
        return "N/A" if x is None else (f"{x:.{d}f}" if isinstance(x, float) else f"{x:,}" if isinstance(x, int) else str(x))

    def three(f):
        return [f("v13_all"), f("v13_mem"), f("v14")]

    def scol(stratum, which):
        r = S[stratum]
        key = {"v13_all": "T1_per_genome_v13_all", "v13_mem": "T1_per_genome_v13_members", "v14": "T1_per_genome_v14"}[which]
        gkey = {"v13_all": "genomes_v13_all", "v13_mem": "genomes_v13_members", "v14": "genomes_v14"}[which]
        return f"{fmt(r[key])} (n={r[gkey]:,})" if r[gkey] else "N/A (n=0)"

    rows = []
    add = lambda q, vals, src: rows.append({"quantity": q, "v1.3 (1,619; manuscript 0.5)": vals[0],
                                            "v1.3 restricted to the 1,560 members": vals[1],
                                            "v1.4 (1,560)": vals[2], "source": src})
    SRC = "lofo_collect_v14.py over scores_LOFO.tsv"
    add("genomes scored", three(lambda w: f"{n[w]:,}"), SRC)
    add("healthy-genome loci", three(lambda w: f"{tot[w]['loci']:,}"), SRC)
    add("Benign_likely / Tier 3 / Tier 2 / Tier 1 loci",
        three(lambda w: " / ".join(f"{tot[w][k]:,}" for k in ("benign", "T3", "T2", "T1"))), SRC)
    add("Tier 1 loci per genome", three(lambda w: fmt(tot[w]["T1"] / n[w]) if n[w] else "N/A"), SRC)
    zero = {"v13_all": S["all"]["share_zero_T1_v13_all"],
            "v13_mem": round(sum(r["T1_v13"] == 0 for r in mem13) / len(mem13), 4),
            "v14": S["all"]["share_zero_T1_v14"] or 0.0}
    cnt0 = {"v13_all": sum(r["T1_v13"] == 0 for r in all13), "v13_mem": sum(r["T1_v13"] == 0 for r in mem13),
            "v14": sum(r["T1_v14"] == 0 for r in v14)}
    add("genomes with no Tier 1", three(lambda w: f"{cnt0[w]:,} ({100 * zero[w]:.1f}%)"), SRC)
    add("Tier 1 private / shared_junctions / public",
        three(lambda w: f"{tot[w]['T1_private']} / {tot[w]['T1_shared']} / {tot[w]['T1_public']}"), SRC)
    add("public loci with Tier 1 points capped at Tier 2", three(lambda w: str(tot[w]["capped_public"])), SRC)
    add("gene_dosage mean points per Tier 1 locus (non-zero)",
        three(lambda w: f"{tot[w]['dosage_sum'] / max(tot[w]['T1'], 1):+.2f} ({tot[w]['dosage_nonzero']}/{tot[w]['T1']})"), SRC + " gene_dosage_points")
    for p in ("ONT_1kGP_1019", "R10", "R9", "PacBio"):
        add(f"Tier 1 per genome, {PLAT_LABEL[p]}", three(lambda w: scol(f"platform: {p}", w)), SRC)
    plat = {w: [S[f"platform: {p}"][k] for p in ("ONT_1kGP_1019", "R10", "R9", "PacBio")]
            for w, k in (("v13_all", "T1_per_genome_v13_all"), ("v13_mem", "T1_per_genome_v13_members"),
                         ("v14", "T1_per_genome_v14"))}
    add("platform range", three(lambda w: f"{min(plat[w]):.3f}-{max(plat[w]):.3f}" if None not in plat[w] else "N/A"), SRC)
    for x in ("male", "female", "ambiguous"):
        add(f"Tier 1 per genome, sex call {x}", three(lambda w: scol(f"sex_call: {x}", w)), SRC + " (sex call: v1.3 / v1.4 cn stats)")
    for nm, _, _ in COV_BINS:
        add(f"Tier 1 per genome, coverage {nm}", three(lambda w: scol(f"coverage: {nm}", w)), SRC + " x registry coverage_x")
    add("Tier 1 per genome, library-QC PASS genomes", three(lambda w: scol("library QC: PASS", w)), SRC)
    add("Tier 1 per genome, library-QC FLAG genomes", three(lambda w: scol("library QC: FLAG", w)), SRC)
    add("conservative mode on flagged genomes: Tier 1 demoted / kept",
        [f"{tot['v13_all']['libqc_demoted']} / {tot['v13_all']['libqc_kept']}", "N/A (no flagged members)",
         f"N/A (no flagged members; {tot['v14']['libqc_demoted']} demoted)"], SRC + " Library_QC_Gate")
    add("chrX Tier 1 loci per genome (chrX+chrY)",
        three(lambda w: f"{tot[w]['chrX_T1'] / n[w]:.4f} ({tot[w]['chrXY_T1'] / n[w]:.4f})" if n[w] else "N/A"), SRC)
    add("copy-number-track Tier 1 loci (per genome)",
        three(lambda w: f"{tot[w]['CN_T1']} ({tot[w]['CN_T1'] / n[w]:.4f})" if n[w] else "N/A"), SRC + "; CN classes or CN_linked criteria")
    add("  by class", three(lambda w: ", ".join(f"{k} {v}" for k, v in cn_cls[w].most_common())), SRC)
    dn = {w: [r for r in (all13 if w == "v13_all" else mem13 if w == "v13_mem" else v14)
              if str(r.get("depth_noise_high_" + ("v14" if w == "v14" else "v13"))) == "True"] for w in n}
    add("depth-noise gate: libraries flagged (by platform)",
        three(lambda w: f"{len(dn[w])} (" + ", ".join(f"{PLAT_LABEL[k]} {v}" for k, v in Counter(r['platform'] for r in dn[w]).most_common()) + ")"),
        "v1.3: lofo_v13_per_genome depth_noise_high; v1.4: cn/stats.json sigma > scoring.yaml depth_noise.sigma_max")
    add("depth-noise gate: healthy loci demoted",
        [str(sum(r["depth_gate_demoted_v13"] for r in all13)), str(sum(r["depth_gate_demoted_v13"] for r in mem13)),
         str(tot["v14"]["depth_gate_demoted"])], SRC + " Depth_Noise_Gate")
    r10 = {w: [r for r in (all13 if w == "v13_all" else mem13 if w == "v13_mem" else v14) if r["platform"] == "R10"] for w in n}
    add("LRSC R10: Tier 2 per genome; genomes with any Tier 1",
        three(lambda w: (f"{sum(r['T2_' + ('v14' if w == 'v14' else 'v13')] for r in r10[w]) / len(r10[w]):.4f}; "
                         f"{100 * sum(r['T1_' + ('v14' if w == 'v14' else 'v13')] > 0 for r in r10[w]) / len(r10[w]):.1f}%")
                        if r10[w] else "N/A"),
        SRC + " (test-genome comparator)")
    write("calibration_v13_v14.tsv", rows)
    cols = list(rows[0])
    with open(f"{a.out}/calibration_v13_v14.md", "w") as fh:
        fh.write("| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n")
        for r in rows:
            fh.write("| " + " | ".join(str(r[c]) for c in cols) + " |\n")
    print(f"genomes v1.3 {len(all13)}, members {len(mem13)}, v1.4 scored {len(v14)} (missing {len(missing)})")
    print(f"T1/genome v1.3 {tot['v13_all']['T1'] / n['v13_all']:.4f}  members-on-v1.3 "
          f"{tot['v13_mem']['T1'] / n['v13_mem']:.4f}  v1.4 {tot['v14']['T1'] / max(n['v14'], 1):.4f}")
    print("changes:", Counter(x["change"] for x in changes))
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
