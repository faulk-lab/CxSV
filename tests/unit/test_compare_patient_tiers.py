"""tests/lab/compare_patient_tiers.py: per-genome tier counts and tier changes between two
re-scorings of the same patient calls (e.g. panel-v1.3 vs panel-v1.4)."""
import os
import subprocess
import sys

import pytest

# the CI unit-test job installs only pytest/pyyaml/numpy; the lab env has pandas
pd = pytest.importorskip("pandas")

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "lab", "compare_patient_tiers.py")
COLS = ["Locus_ID", "Chr", "Start", "End", "Cmplx_Class", "Panel_Status", "Panel_Carriers", "Panel_Callable",
        "Panel_Individuals", "Genes_Affected", "Total_Score", "Score_Tier", "Tier", "Tier_Ceiling",
        "Depth_Noise_Gate", "Library_QC_Gate", "CN_Derived", "caller_agreement_value", "panel_privacy_points",
        "gene_dosage_points"]


def row(lid, status, carriers, n, score, tier, privacy, dosage=0.0):
    c, span = lid.split(":"); s, e = span.split("-")
    return [lid, c, int(s), int(e), "Complex_other", status, carriers, 1000, n, "G1:broken", score, tier, tier,
            "not_applied", "not_applied", "not_applied", "no", "1/1", privacy, dosage]


def write(d, sample, rows):
    os.makedirs(os.path.join(d, sample), exist_ok=True)
    pd.DataFrame(rows, columns=COLS).to_csv(os.path.join(d, sample, "cxsv_scores.tsv"), sep="\t", index=False)


def test_counts_changes_and_key_loci(tmp_path):
    v13, v14 = tmp_path / "v13", tmp_path / "v14"
    write(v13, "S1", [row("chr1:100-200", "shared_junctions", 0, 1582, 0.30, "Tier3", 0.0),
                      row("chr2:100-200", "private", 0, 1582, 1.66, "Tier1_high_priority", 0.26, 0.9),
                      row("chr3:100-200", "public", 5, 1582, -1.0, "Benign_likely", -1.0)])
    write(v14, "S1", [row("chr1:100-200", "private", 0, 1560, 0.57, "Tier2", 0.27),
                      row("chr2:100-200", "private", 0, 1560, 1.66, "Tier1_high_priority", 0.26, 0.9),
                      row("chr3:150-260", "public", 4, 1560, -1.0, "Benign_likely", -1.0)])
    out = tmp_path / "cmp"
    subprocess.run([sys.executable, SCRIPT, str(v13), str(v14), str(out), "--locus", "S1:chr2:100-200:KEY"],
                   check=True, capture_output=True)
    ct = pd.read_csv(f"{out}.tier_counts.tsv", sep="\t").set_index("sample")
    assert ct.loc["S1", "Tier1_v13"] == 1 and ct.loc["S1", "Tier1_v14"] == 1
    assert ct.loc["S1", "Tier3_v13"] == 1 and ct.loc["S1", "Tier2_v14"] == 1
    ch = pd.read_csv(f"{out}.tier_changes.tsv", sep="\t")
    t = ch[ch.locus_v13 == "chr1:100-200"].iloc[0]
    assert t.tier_change == "Tier3 -> Tier2"
    assert "shared_junctions" in t.reason and "panel_privacy" in t.reason
    # a locus whose id moved is paired with its overlapping successor, same tier
    m = ch[ch.locus_v13 == "chr3:100-200"].iloc[0]
    assert m.locus_v14 == "chr3:150-260" and m.tier_change.startswith("same tier")
    keys = pd.read_csv(f"{out}.key_loci.tsv", sep="\t")
    assert list(keys.version) == ["v1.3", "v1.4"] and set(keys.Tier) == {"Tier1_high_priority"}
    sm = pd.read_csv(f"{out}.locus_changes_summary.tsv", sep="\t").set_index("sample")
    assert sm.loc["S1", "panel_status_changed"] == 1 and sm.loc["S1", "tier_changed"] == 1
