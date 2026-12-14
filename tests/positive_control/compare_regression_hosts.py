#!/usr/bin/env python3
"""Ten-slice positive-control regression: compare a new run (score.events.tsv of
tests/lab/pos_control_regression.sh) with the published baseline table in
docs/POSITIVE_CONTROL.md, section "Latest 10-slice regression result (2026-10-29 ...)"
(host BOC_3559). The baseline is parsed from the markdown table, not retyped.

Usage: compare_regression_hosts.py POSITIVE_CONTROL.md NEW_score.events.tsv NEW_LABEL OUT_PREFIX
Writes OUT_PREFIX.tsv and OUT_PREFIX.md.
"""
import sys

import pandas as pd


def baseline(md_path):
    lines = open(md_path).read().splitlines()
    start = next(i for i, l in enumerate(lines) if l.startswith("## Latest 10-slice regression result"))
    hdr = next(i for i in range(start, len(lines)) if lines[i].startswith("| ID |"))
    cols = [c.strip() for c in lines[hdr].strip("|").split("|")]
    rows = []
    for l in lines[hdr + 2:]:
        if not l.startswith("|"):
            break
        rows.append([c.strip() for c in l.strip("|").split("|")])
    return pd.DataFrame(rows, columns=cols), lines[start]


def main():
    md, new_tsv, label, out = sys.argv[1:5]
    b, title = baseline(md)
    n = pd.read_csv(new_tsv, sep="\t", dtype=str).set_index("event")
    rows = []
    for _, r in b.iterrows():
        e = r["ID"]
        x = n.loc[e]
        tier = str(x["tier"])
        tier = {"Tier1_high_priority": "Tier1", ".": "not scored"}.get(tier, tier)
        st = f"{x['panel_status']} ({x['carriers']})" if x["panel_status"] != "." else "-"
        rows.append({"event": e, "gene": r["Gene"],
                     "junctions e/p/m BOC_3559": r["Junctions exact/partial/missed"],
                     f"junctions e/p/m {label}": f"{x['exact']}/{x['partial']}/{x['missed']}",
                     "class BOC_3559": r["Class now"], f"class {label}": x["classes"] if x["classes"] != "." else "not a CxSV",
                     "status BOC_3559": r["Panel status (carriers)"], f"status {label}": st,
                     "points BOC_3559": r["Score"], f"points {label}": x["score"] if x["score"] != "." else "-",
                     "tier BOC_3559": r["Tier"], f"tier {label}": tier,
                     "verdict BOC_3559": r["Verdict"], f"verdict {label}": x["verdict"]})
    t = pd.DataFrame(rows)
    t.to_csv(out + ".tsv", sep="\t", index=False)
    cols = list(t.columns)
    md_out = [f"Baseline: docs/POSITIVE_CONTROL.md, '{title.lstrip('# ')}'", "",
              "| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    md_out += ["| " + " | ".join(str(v) for v in r) + " |" for r in t.itertuples(index=False)]
    open(out + ".md", "w").write("\n".join(md_out) + "\n")
    print(t.to_string(index=False))


if __name__ == "__main__":
    main()
