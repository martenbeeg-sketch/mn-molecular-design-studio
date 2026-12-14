from types import ModuleType

from mn_molecular_design_studio import module_refresh


def test_repeated_renders_only_refresh_changed_source(monkeypatch, tmp_path):
    module = ModuleType("test_component")
    path = tmp_path / "source.py"
    path.write_text("a = 1")
    module.__file__ = str(path)
    calls = []

    def reload(item):
        calls.append(item)
        return item

    monkeypatch.setattr(module_refresh.importlib, "reload", reload)
    for _ in range(10):
        assert module_refresh.reload_on_change(module) is module
    assert not calls
    path.write_text("a = 200")
    for _ in range(10):
        module_refresh.reload_on_change(module)
    assert calls == [module]
    path.unlink()
    assert module_refresh.reload_on_change(module) is module
    assert calls == [module]
