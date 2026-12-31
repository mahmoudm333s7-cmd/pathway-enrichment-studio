import json
from pathlib import Path
import pytest
from pathway_enrichment_studio.stats import hypergeom_sf, benjamini_hochberg
from pathway_enrichment_studio.ora import run_ora
from pathway_enrichment_studio.gsea import enrichment_score, run_gsea
from pathway_enrichment_studio.io import read_gmt, read_ranked_table
from pathway_enrichment_studio.report import write_outputs


def test_hypergeometric_tail_known_case():
    # P(X >= 2), N=10, K=4, n=3 = 1 - P(0) - P(1)
    expected = 1 - (20 / 120) - (60 / 120)
    assert hypergeom_sf(1, 10, 4, 3) == pytest.approx(expected)


def test_bh_is_monotone_in_sorted_p_values():
    p = [0.04, 0.001, 0.02]
    q = benjamini_hochberg(p)
    assert q == pytest.approx([0.04, 0.003, 0.03])


def test_ora_requires_explicit_valid_universe():
    with pytest.raises(ValueError, match="outside declared background"):
        run_ora({"g1", "outside"}, {"g1", "g2"}, {"P": {"g1", "g2"}}, min_size=1)


def test_ora_returns_overlap_and_adjusted_p_value():
    result = run_ora({"g1", "g2"}, {"g1", "g2", "g3", "g4"},
                     {"P": {"g1", "g2", "g3"}, "Q": {"g4"}}, min_size=1)
    assert result[0]["pathway"] == "P"
    assert result[0]["overlap"] == 2
    assert 0 <= result[0]["adjusted_p_value"] <= 1


def test_ora_includes_zero_overlap_sets_in_bh_family():
    background = {f"g{i}" for i in range(10)}
    results = run_ora({"g0", "g1", "g2"}, background,
                      {"A": {"g0", "g1", "g2"}, "B": {"g3", "g4", "g5"}}, min_size=1)
    assert len(results) == 2
    assert results[0]["p_value"] == pytest.approx(1 / 120)
    assert results[0]["adjusted_p_value"] == pytest.approx(2 / 120)
    assert results[1]["overlap"] == 0
    assert results[1]["p_value"] == pytest.approx(1)
    assert results[1]["adjusted_p_value"] == pytest.approx(1)


def test_gsea_score_sign_tracks_enrichment_direction():
    ranked = [(f"g{i}", 10-i) for i in range(10)]
    assert enrichment_score(ranked, {"g0", "g1", "g2"}) > 0
    assert enrichment_score(ranked, {"g7", "g8", "g9"}) < 0


def test_gsea_reproducible_with_seed():
    ranked = [(f"g{i}", 10-i) for i in range(20)]
    sets = {"top": {"g0", "g1", "g2", "g3", "g4"}, "bottom": {"g15", "g16", "g17", "g18", "g19"}}
    a = run_gsea(ranked, sets, permutations=50, seed=9, min_size=3)
    b = run_gsea(ranked, sets, permutations=50, seed=9, min_size=3)
    assert a == b
    assert all(row["permutation_type"] == "gene_set" for row in a)


def test_ranked_reader_rejects_duplicate_ids(tmp_path):
    path = tmp_path / "ranked.tsv"
    path.write_text("gene_id\tstat\ng1\t2\ng1\t1\n")
    with pytest.raises(ValueError, match="duplicate gene_id"):
        read_ranked_table(str(path))


def test_report_writes_json_tsv_html(tmp_path):
    paths = write_outputs([{"pathway": "P", "p_value": 0.01, "adjusted_p_value": 0.02}],
                          str(tmp_path / "demo"), {"organism": "test"})
    assert all(Path(p).exists() for p in paths.values())
    assert json.loads(Path(paths["json"]).read_text())["metadata"]["organism"] == "test"


def test_gsea_sorts_direct_api_input_and_rejects_nonfinite_scores():
    ranked = [("g3", 1.0), ("g1", 3.0), ("g2", 2.0)]
    sets = {"top": {"g1", "g2"}, "bottom": {"g3"}}
    result = run_gsea(ranked, sets, permutations=20, seed=3, min_size=1)
    assert result[0]["pathway"] == "top"
    with pytest.raises(ValueError, match="finite scores"):
        run_gsea([("g1", float("nan")), ("g2", 1.0)], {"P": {"g1"}}, min_size=1)
