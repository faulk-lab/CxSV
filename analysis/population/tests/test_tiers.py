"""assign_tiers rule (synthetic rows)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from build_catalog import assign_tiers  # noqa: E402

CFG = {"tiers": {"min_core_junctions": 2, "min_core_large": 1, "min_core_multicaller_fraction": 0.5,
                 "cn_supported_classes": ["CN_linked_gain"], "exclude_satellite_anchored": True},
       "classes": {"headline": ["DEL+INV", "CN_linked_gain"]}}


def row(**kw):
    r = {"Cmplx_Class": "DEL+INV", "core_size": 2, "core_large": 1, "core_multicaller": 2, "library_qc_flag": False,
         "core_be_sd": 0.0, "core_be_satellite": 0.0, "core_be_tr": 0.0}
    r.update(kw)
    return r


def test_tiers():
    df = pd.DataFrame([row(), row(core_size=1, core_multicaller=1), row(core_multicaller=0), row(library_qc_flag=True),
                       row(core_be_satellite=0.25), row(Cmplx_Class="CN_linked_gain", core_size=0, core_large=0, core_multicaller=0),
                       row(core_large=0)])
    t = assign_tiers(df, CFG)["tier"].tolist()
    assert t == ["hc", "qc_pass", "qc_pass", "raw", "hc_satellite_lowconf", "hc", "qc_pass"]


def test_satellite_kept_when_rule_off():
    cfg = {**CFG, "tiers": {**CFG["tiers"], "exclude_satellite_anchored": False}}
    assert assign_tiers(pd.DataFrame([row(core_be_satellite=1.0)]), cfg)["tier"].iat[0] == "hc"
