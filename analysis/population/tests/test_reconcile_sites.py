"""reconcile_sites.py on synthetic member tables."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import reconcile_sites  # noqa: E402


def test_reconcile(tmp_path):
    (tmp_path / "frequency").mkdir()
    (tmp_path / "spectrum" / "distribution").mkdir(parents=True)
    calls = [("c", f"s{i}", f"L{i}") for i in range(6)]
    f = pd.DataFrame({"call_key": ["|".join(c) for c in calls], "site_id": ["A", "A", "B", "B", "C", "C"]})
    s = pd.DataFrame(calls, columns=reconcile_sites.KEY).assign(site_id=["x", "x", "y", "z", "w", "w"])
    f.to_parquet(tmp_path / "frequency" / "site_members.parquet")
    s.to_parquet(tmp_path / "spectrum" / "distribution" / "call_sites.parquet")
    reconcile_sites.main(["--part-a", str(tmp_path), "--out", str(tmp_path / "rec")])
    r = pd.read_csv(tmp_path / "rec" / "site_reconciliation.tsv", sep="\t", index_col=0)["value"]
    assert int(r["canonical_sites_identical_membership"]) == 2
    assert int(r["canonical_sites_split_in_spectrum"]) == 1
    assert int(r["calls_in_both"]) == 6
