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
    assert out["count"] == 12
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


def test_manifest_fingerprints_settings_and_inputs_without_raw_data():
    payload = {"method": "ora", "map_mode": "none", "min_size": 1,
               "significant": "TP53\nBRCA1\nEGFR", "background": "TP53\nBRCA1\nEGFR\nAKT1",
               "gmt": "A\tdesc\tTP53\tBRCA1\tEGFR\nB\tdesc\tAKT1"}
    first = enrich.analyse(payload)["analysis"]
    assert first == enrich.analyse(payload)["analysis"]
    assert "TP53" not in str(first)
    assert len(first["analysis_sha256"]) == 64
    assert "seed" not in first["settings"]
    changed = enrich.analyse({**payload, "min_size": 2})["analysis"]
    assert changed["analysis_sha256"] != first["analysis_sha256"]
    changed_input = enrich.analyse({**payload, "significant": "TP53"})["analysis"]
    assert changed_input["input_sha256"]["significant"] != first["input_sha256"]["significant"]


def test_api_ora_adjusts_for_zero_overlap_sets():
    out = enrich.analyse({"method": "ora", "map_mode": "none", "min_size": 1,
                          "significant": "TP53\nBRCA1\nEGFR",
                          "background": "TP53\nBRCA1\nEGFR\nAKT1\nKRAS\nPTEN\nMYC\nBRAF\nAPC\nRB1",
                          "gmt": "A\tdesc\tTP53\tBRCA1\tEGFR\nB\tdesc\tAKT1\tKRAS\tPTEN"})
    assert out["count"] == 2
    assert out["results"][0]["adjusted_p_value"] == pytest.approx(2 / 120)
    assert out["results"][1]["overlap"] == 0
