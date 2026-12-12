"""Unit tests for analysis/population/lib/ids.py (synthetic data only)."""
from analysis.population.lib import ids


def test_normalise_reuses_registry_rule():
    assert ids.normalise_individual_id("GM18501") == "NA18501"
    assert ids.normalise_individual_id("HG00096") == "HG00096"


def test_select_libraries_max_coverage_then_priority():
    libs = [
        {"library_id": "a", "individual_id": "X", "coverage_x": 30, "stratum": "ONT_1kGP_1019"},
        {"library_id": "b", "individual_id": "X", "coverage_x": 45, "stratum": "ONT_LRSC_R9"},
        {"library_id": "c", "individual_id": "Y", "coverage_x": 30, "stratum": "ONT_1kGP_1019"},
        {"library_id": "d", "individual_id": "Y", "coverage_x": 30, "stratum": "PacBio_HiFi"},
        {"library_id": "e", "individual_id": "Z", "coverage_x": None, "stratum": "ONT_LRSC_R10"},
    ]
    got = ids.select_libraries(libs, "max_coverage", ["PacBio_HiFi", "ONT_LRSC_R10", "ONT_LRSC_R9", "ONT_1kGP_1019"])
    assert got == {"X": "b", "Y": "d", "Z": "e"}


def test_unrelated_set_drops_children_and_extra_siblings():
    ped = [
        {"SampleID": "P1", "FatherID": "0", "MotherID": "0"},
        {"SampleID": "P2", "FatherID": "0", "MotherID": "0"},
        {"SampleID": "C1", "FatherID": "P1", "MotherID": "P2"},
        {"SampleID": "S1", "FatherID": "F", "MotherID": "M"},
        {"SampleID": "S2", "FatherID": "F", "MotherID": "M"},
        {"SampleID": "U", "FatherID": "0", "MotherID": "0"},
    ]
    keep, dropped = ids.unrelated_set({"P1", "P2", "C1", "S1", "S2", "U"}, ped)
    assert keep == {"P1", "P2", "S1", "U"}
    assert dropped == {"C1": "child_of_panel_parent", "S2": "full_sibling"}


def test_child_kept_when_parents_absent():
    ped = [{"SampleID": "C1", "FatherID": "P1", "MotherID": "P2"}]
    keep, dropped = ids.unrelated_set({"C1"}, ped)
    assert keep == {"C1"} and dropped == {}
