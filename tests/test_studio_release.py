from mn_molecular_design_studio import release


def test_release_id_requires_pinned_source_and_complete_revision(tmp_path):
    source = tmp_path / "source"
    assert release._release_id(source) == ""
    marker = tmp_path / "REVISION"
    marker.write_text("invalid release\n")
    assert release._release_id(source) == ""
    marker.write_text("a" * 40 + "\n")
    assert release._release_id(source) == "a" * 40
    assert release._release_id(tmp_path / "preview") == ""


def test_api_health_and_workshop_session_match_the_running_studio():
    from mn_molecular_design_studio import api

    user = dict(id="1" * 32, username="fixture", display_name="Example",
                role="user", must_change_password=False, _cluster_project_ids=[])
    health = api.health()
    identity = api.who_am_i(user)
    assert health["status"] == "ok"
    assert len(health["code_revision"]) == 64
    for key, value in release.release_info().items():
        assert health[key] == identity[key] == value
    assert (health["studio_revision"] or health["code_revision"])[:12] in release.release_label()
