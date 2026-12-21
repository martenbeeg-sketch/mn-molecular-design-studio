"""Setup summaries describe the current request without changing the saved values."""

from mn_molecular_design_studio.vina_ui import _docking_request


def test_compound_limit_is_a_cap_and_never_promises_a_result_count():
    params = {"compound_limit": 50, "num_modes": 4, "import_to_database": True}
    assert not _docking_request(0, params)
    assert _docking_request(103, params) == [
        "50 of 103 selected compounds", "Up to 4 poses per compound", "Import into Data Browser",
    ]
    assert _docking_request(1, params)[0] == "1 compound"
    assert _docking_request(103, {"compound_limit": 0, "replicates": 2}) == [
        "103 compounds", "2 replicates per compound",
    ]
    assert params == {"compound_limit": 50, "num_modes": 4, "import_to_database": True}
