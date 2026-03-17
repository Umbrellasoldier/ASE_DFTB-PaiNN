import analysis.secondary_structure as secondary_structure


def test_assign_ss_classifies_regions():
    assert secondary_structure.assign_ss(-60.0, -45.0) == secondary_structure.SS_HELIX
    assert secondary_structure.assign_ss(-120.0, 140.0) == secondary_structure.SS_SHEET
    assert secondary_structure.assign_ss(-20.0, 20.0) == secondary_structure.SS_COIL
