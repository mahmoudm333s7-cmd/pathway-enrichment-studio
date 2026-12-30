"""Tests for the serverless JSON API used by the hosted front end."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "api"))

import enrich  # noqa: E402


def _text(name):
    return (ROOT / "examples" / name).read_text(encoding="utf-8")


def test_api_runs_ora_on_the_bundled_panel():
    payload = {"method": "ora", "significant": _text("panel_significant_symbols.txt"),
               "background": _text("panel_background_symbols.txt"), "map_mode": "bundled"}
    out = enrich.analyse(payload)
    assert out["count"] == 10
    assert out["results"][0]["pathway"] == "Cellular response to hypoxia"
    assert out["mapping"]["overlap_fraction"] == 1.0
    assert out["mapping"]["groups"]["background"]["input_ids"] == 1204


def test_api_runs_gsea_on_the_bundled_panel():
    payload = {"method": "gsea", "ranked": _text("panel_ranked.tsv"), "map_mode": "bundled",
               "permutations": 200}
    out = enrich.analyse(payload)
    best = max(out["results"], key=lambda row: row["normalized_enrichment_score"])
    assert best["pathway"] == "Cellular response to hypoxia"


def test_api_refuses_a_namespace_mismatch():
    payload = {"method": "ora", "significant": _text("panel_significant_symbols.txt"),
               "background": _text("panel_background_symbols.txt"), "map_mode": "none"}
    with pytest.raises(ValueError, match="ensembl_gene"):
        enrich.analyse(payload)


def test_api_enforces_the_work_budget(monkeypatch):
    monkeypatch.setattr(enrich, "MAX_WORK", 1_000_000)
    payload = {"method": "gsea", "ranked": _text("panel_ranked.tsv"), "map_mode": "bundled",
               "permutations": 2000}
    with pytest.raises(enrich.BadRequest, match="limit is 1 million"):
        enrich.analyse(payload)


def test_api_rejects_empty_input():
    with pytest.raises(enrich.BadRequest, match="significant gene list is empty"):
        enrich.analyse({"method": "ora", "significant": "", "background": "TP53", "map_mode": "bundled"})
