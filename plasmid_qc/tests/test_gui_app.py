import importlib


def test_gui_module_imports_without_requiring_pyside6_at_import_time():
    module = importlib.import_module("plasmid_qc.gui_app")

    assert hasattr(module, "main")
    assert "python -m pip install -r requirements-gui.txt" in module.missing_pyside6_message()


def test_require_pyside6_reports_actionable_install_message(monkeypatch):
    module = importlib.import_module("plasmid_qc.gui_app")
    monkeypatch.setattr(module, "PYSIDE6_IMPORT_ERROR", ImportError("No module named PySide6"))

    try:
        module.require_pyside6()
    except RuntimeError as exc:
        message = str(exc)
    else:
        raise AssertionError("require_pyside6 should fail when PySide6 import error is set")

    assert "PySide6 is required for the desktop GUI" in message
    assert "python -m pip install -r requirements-gui.txt" in message
