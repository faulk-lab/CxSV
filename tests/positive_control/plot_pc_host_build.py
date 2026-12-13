#!/usr/bin/env python3
"""Figures for a positive-control host build (tests/positive_control/build_pc_host.sh).

  <prefix>_read_model.png   host reads vs reads simulated with the trained badread model:
                            read length, alignment identity, per-read mean base quality
                            (train_read_model.py outputs: host_lengths.tsv.gz,
                            model_read_metrics.tsv.gz, check_read_metrics.tsv.gz)
  <prefix>_fit_summary.tsv  host read statistics and the check simulation (+ the previous host's
                            statistics with --old-model)
  <prefix>_splice_qc.tsv    spliced/host depth ratio per replace window and over all bins
                            (inside / edge / outside), as docs/POSITIVE_CONTROL.md reports it
                            (+ the previous build with --old-bins)
  <prefix>_splice_depth.png host and spliced depth in 2 kb bins across every replace window
                            +/- 25 kb (check_splice.py output splice_depth_bins.tsv), one
                            panel per event, with the local depth of simulation_plan.tsv

Usage:
  plot_pc_host_build.py --model SIM_MODEL --bins splice_depth_bins.tsv --plan simulation_plan.tsv \\
      --host HG00318 --out-prefix figures/pos_control_HG00318 \
      [--old-model OLD/sim_model --old-bins OLD/release/splice_depth_bins.tsv --old-host 3559]
"""
import argparse
import csv
import gzip
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                # noqa: E402

HOST_C, SIM_C, SPLICE_C, GREY = "#6b6b6b", "#1f77b4", "#d95f02", "#bdbdbd"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 6,
                     "ytick.labelsize": 6, "legend.fontsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left", "savefig.dpi": 300})


def read_tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def col(rows, key, cast=float):
    return np.array([cast(r[key]) for r in rows if r.get(key) not in (None, "")])


def letter(ax, s):
    ax.text(-0.16, 1.06, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


def read_model_figure(model, host, out):
    host_len = col(read_tsv(f"{model}/host_lengths.tsv.gz"), "length", int)
    hm, sm = read_tsv(f"{model}/model_read_metrics.tsv.gz"), read_tsv(f"{model}/check_read_metrics.tsv.gz")
    sim_len = col(sm, "length", int)
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), constrained_layout=True)
    # a: length
    bins = np.logspace(1, np.log10(max(host_len.max(), sim_len.max()) * 1.05), 60)
    for v, c, lab in ((host_len, HOST_C, f"{host} reads (n = {len(host_len):,})"),
                      (sim_len, SIM_C, f"simulated (n = {len(sim_len):,})")):
        axs[0].hist(v, bins=bins, weights=np.full(len(v), 1 / len(v)), histtype="step", lw=1.2, color=c, label=lab)
    axs[0].set_xscale("log")
    axs[0].set_xlabel("read length (bp)")
    axs[0].set_ylabel("fraction of reads (log-spaced bins)")
    axs[0].set_title("Read length")
    axs[0].set_ylim(0, axs[0].get_ylim()[1] * 1.4)
    axs[0].legend(frameon=False, loc="upper left")
    # b: identity
    hi, si = col(hm, "identity"), col(sm, "identity")
    b = np.linspace(85, 100, 61)
    for v, c in ((hi, HOST_C), (si, SIM_C)):
        axs[1].hist(np.clip(v, 85, 100), bins=b, density=True, histtype="step", lw=1.2, color=c)
    axs[1].set_ylabel("density")
    axs[1].set_xlabel("alignment identity (%, clipped at 85)")
    axs[1].set_title("Alignment identity")
    # c: mean Q
    hq, sq = col(hm, "mean_q"), col(sm, "mean_q")
    b = np.linspace(min(hq.min(), sq.min()), max(hq.max(), sq.max()), 61)
    for v, c in ((hq, HOST_C), (sq, SIM_C)):
        axs[2].hist(v, bins=b, density=True, histtype="step", lw=1.2, color=c)
    axs[2].set_xlabel("per-read mean base quality (Phred)")
    axs[2].set_ylabel("density")
    axs[2].set_title("Base quality")
    for ax, s in zip(axs, "abc"):
        letter(ax, s)
        ax.margins(x=0.02)
    fig.savefig(out)
    plt.close(fig)


def splice_depth_figure(bins_path, plan_path, out):
    rows = read_tsv(bins_path)
    plan = {r["event"]: r for r in read_tsv(plan_path)}
    by = defaultdict(list)
    for r in rows:
        by[(r["event"], r["chrom"])].append(r)
    # one panel per event: the window with the most bins (multi-window events show their first window)
    keys = {}
    for (ev, ch), rs in by.items():
        if ev not in keys or len(rs) > len(by[keys[ev]]):
            keys[ev] = (ev, ch)
    evs = sorted(keys)
    ncol = 4
    nrow = (len(evs) + ncol - 1) // ncol
    fig, axs = plt.subplots(nrow, ncol, figsize=(7.2, 1.55 * nrow), constrained_layout=True, squeeze=False)
    for ax, ev in zip(axs.flat, evs):
        rs = sorted(by[keys[ev]], key=lambda r: int(r["bin_start"]))
        x = np.array([(int(r["bin_start"]) + int(r["bin_end"])) / 2e6 for r in rs])
        h = np.array([float(r["host_depth"]) for r in rs])
        s = np.array([float(r["spliced_depth"]) for r in rs])
        ins = [xx for xx, r in zip(x, rs) if r["position"] != "outside"]
        if ins:
            ax.axvspan(min(ins), max(ins), color=GREY, alpha=0.35, lw=0)
        ax.plot(x, h, color=HOST_C, lw=0.8)
        ax.plot(x, s, color=SPLICE_C, lw=0.8)
        if ev in plan:
            ax.axhline(float(plan[ev]["local_depth"]), color="k", lw=0.5, ls=":")
        n_win = sum(1 for k in by if k[0] == ev)
        ax.set_title(f"{ev}  {keys[ev][1]}" + (f" (window 1/{n_win})" if n_win > 1 else ""))
        ax.ticklabel_format(axis="x", useOffset=False, style="plain")
        ax.set_ylim(0, max(h.max(), s.max()) * 1.1)
        ax.margins(x=0.01)
    for ax in axs.flat[len(evs):]:
        ax.axis("off")
    for ax in axs[:, 0]:
        ax.set_ylabel("depth (x)")
    for ax in axs[-1, :]:
        ax.set_xlabel("position (Mb)")
    axs[0, 0].plot([], [], color=HOST_C, label="host")
    axs[0, 0].plot([], [], color=SPLICE_C, label="spliced")
    axs[0, 0].plot([], [], color="k", ls=":", lw=0.5, label="local depth")
    axs[0, 0].fill_between([], [], color=GREY, alpha=0.35, label="replace window")
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=4, frameon=False)
    fig.savefig(out)
    plt.close(fig)


def kv(path):
    return dict(line.rstrip("\n").split("\t", 1) for line in open(path) if line.strip())


def fit_summary(model, host, out, old_model=None, old_host="previous host"):
    st, ck = kv(f"{model}/host_read_stats.tsv"), read_tsv(f"{model}/check_summary.tsv")
    old = kv(f"{old_model}/host_read_stats.tsv") if old_model else {}
    rows = [("length sample reads", st.get("reads"), None), ("mean read length (bp)", st["mean_len"], "mean_len"),
            ("read length SD (bp)", st["sd_len"], "sd_len"), ("read N50 (bp)", st.get("n50"), "n50"),
            ("read length p5/p25/p50/p75/p95 (bp)", st.get("len_p5_25_50_75_95"), None),
            ("identity reads (primary, MAPQ>=20, qcov>=0.9)", st["identity_reads"], "identity_reads"),
            ("identity mean (%)", st["identity_mean"], "identity_mean"), ("identity SD (%)", st["identity_sd"], "identity_sd"),
            ("identity p99.5 (%)", st["identity_p99.5"], None), ("badread identity max (cap 99.8)", st["identity_max_sim"], None),
            ("per-read mean base Q", None, "mean_read_q")]
    sim = {r["metric"]: r for r in ck}
    okeys = {"length sample reads": "reads", "mean read length (bp)": "mean_len", "read length SD (bp)": "sd_len",
             "read N50 (bp)": "n50", "read length p5/p25/p50/p75/p95 (bp)": "len_p5_25_50_75_95",
             "identity reads (primary, MAPQ>=20, qcov>=0.9)": "identity_reads", "identity mean (%)": "identity_mean",
             "identity SD (%)": "identity_sd", "identity p99.5 (%)": "identity_p99.5",
             "badread identity max (cap 99.8)": "identity_max_sim"}
    with open(out, "w") as fh:
        fh.write(f"metric\t{host}_host\t{host}_simulated_check\t{old_host}_host\n")
        for name, hv, sk in rows:
            if hv is None and sk:
                hv = sim[sk]["host"]
            sv = sim[sk]["simulated"] if sk in sim else ""
            fh.write(f"{name}\t{hv}\t{sv}\t{old.get(okeys.get(name, ''), '')}\n")


def ratio_summary(bins_path):
    rows = [r for r in read_tsv(bins_path) if float(r["host_depth"]) > 0]
    r = np.array([float(x["spliced_depth"]) / float(x["host_depth"]) for x in rows])
    pos = np.array([x["position"] for x in rows])
    out = {"bins": len(r), "median": np.median(r), "p5": np.percentile(r, 5), "p95": np.percentile(r, 95)}
    for p in ("inside", "edge", "outside"):
        out[f"{p}_bins"], out[f"{p}_median"] = int((pos == p).sum()), float(np.median(r[pos == p]))
    per = defaultdict(lambda: defaultdict(list))
    for x, v in zip(rows, r):
        per[(x["event"], x["chrom"])][x["position"]].append(v)
    return out, per


def _fmt(v):
    return str(v) if isinstance(v, int) else f"{v:.3f}"


def splice_qc(bins, out, host, old_bins=None, old_host="previous host"):
    tot, per = ratio_summary(bins)
    otot = ratio_summary(old_bins)[0] if old_bins else {}
    with open(out, "w") as fh:
        fh.write("scope\tmetric\t" + host + ("\t" + old_host if old_bins else "") + "\n")
        for k, v in tot.items():
            fh.write(f"all windows\t{k}\t{_fmt(v)}" + (f"\t{_fmt(otot[k])}" if old_bins else "") + "\n")
        for (ev, ch), d in sorted(per.items()):
            for p in ("inside", "edge", "outside"):
                if d[p]:
                    fh.write(f"{ev} {ch}\t{p}_median_ratio\t{np.median(d[p]):.3f}" + ("\t" if old_bins else "") + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model", required=True)
    ap.add_argument("--bins", required=True)
    ap.add_argument("--plan", required=True)
    ap.add_argument("--host", default="host")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--old-model", default=None)
    ap.add_argument("--old-bins", default=None)
    ap.add_argument("--old-host", default="previous host")
    a = ap.parse_args()
    fit_summary(a.model, a.host, f"{a.out_prefix}_fit_summary.tsv", a.old_model, a.old_host)
    splice_qc(a.bins, f"{a.out_prefix}_splice_qc.tsv", a.host, a.old_bins, a.old_host)
    read_model_figure(a.model, a.host, f"{a.out_prefix}_read_model.png")
    splice_depth_figure(a.bins, a.plan, f"{a.out_prefix}_splice_depth.png")


if __name__ == "__main__":
    main()
