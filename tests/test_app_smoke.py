"""Smoke test for the Streamlit app. Skipped when streamlit is not installed (CI installs only pytest)."""
from pathlib import Path

import pytest

pytest.importorskip("streamlit")

from streamlit.testing.v1 import AppTest  # noqa: E402

APP = Path(__file__).resolve().parents[1] / "app.py"


def test_app_renders_without_an_exception():
    app = AppTest.from_file(str(APP), default_timeout=90)
    app.run()
    assert not app.exception
    assert [title.value for title in app.title] == ["Pathway Enrichment Studio"]
    assert app.radio[0].options == ["ORA", "Preranked GSEA"]
    assert any("bundled Reactome panel" in info.value for info in app.info)
