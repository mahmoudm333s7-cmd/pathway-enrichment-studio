import json
from pathlib import Path

import pytest

from pathway_enrichment_studio.cli import main
from pathway_enrichment_studio.ids import (classify_identifier, detect_id_type, guard_namespaces,
                                           map_gene_sets, map_ids, map_ranked_rows, read_id_map)

ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "data" / "reactome_v99_human_panel.gmt"
MAP = ROOT / "data" / "id_map_symbol_to_ensembl.tsv"
SIGNIFICANT = ROOT / "examples" / "panel_significant_symbols.txt"
BACKGROUND = ROOT / "examples" / "panel_background_symbols.txt"
RANKED = ROOT / "examples" / "panel_ranked.tsv"


def test_identifier_namespaces_are_classified():
    assert classify_identifier("ENSG00000141510") == "ensembl_gene"
    assert classify_identifier("ENST00000269305") == "ensembl_transcript"
    assert classify_identifier("7157") == "entrez"
    assert classify_identifier("TP53") == "gene_symbol"
    assert classify_identifier("P04637") == "uniprot"
    report = detect_id_type(["TP53", "BRCA1", "EGFR"])
    assert report["type"] == "gene_symbol" and report["n"] == 3


def test_id_map_reads_provenance_and_one_to_many(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("# source: test set\n# version: 1.0\nfrom_id\tto_id\nA\tG1\nA\tG2\nB\tG1\n")
    table = read_id_map(str(path))
    assert table.provenance["source"] == "test set"
    assert table.provenance["version"] == "1.0"
    assert table.targets("A") == ["G1", "G2"]
    assert table.targets("G1", "sets-to-input") == ["A", "B"]


def test_map_ids_counts_one_to_many_and_collisions(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("from_id\tto_id\nA\tG1\nA\tG2\nB\tG1\nC\tG3\n")
    table = read_id_map(str(path))
    mapped, audit = map_ids(["A", "B", "C", "D"], table)
    assert mapped == ["G1", "G2", "G3"]
    assert audit["input_ids"] == 4
    assert audit["unmapped"] == 1
    assert audit["one_to_many"] == 1
    assert audit["collapsed_to_existing_target"] == 1
    assert audit["unmapped_examples"] == ["D"]


def test_map_ranked_rows_keeps_larger_absolute_score(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("from_id\tto_id\nA\tG1\nB\tG1\nC\tG2\n")
    table = read_id_map(str(path))
    rows, audit = map_ranked_rows([("A", 1.5), ("B", -4.0), ("C", 2.0)], table)
    assert dict(rows) == {"G1": -4.0, "G2": 2.0}
    assert audit["collapsed_to_existing_target"] == 1


def test_silent_zero_is_an_error_not_an_empty_result():
    # Symbols against Ensembl gene sets: the classic silent-zero mistake.
    with pytest.raises(ValueError, match="--id-map"):
        guard_namespaces(["TP53", "BRCA1"], {"P": {"ENSG00000141510", "ENSG00000012048"}},
                         mapping_applied=False)


def test_zero_overlap_inside_one_namespace_is_also_an_error():
    with pytest.raises(ValueError, match="no input identifier appears"):
        guard_namespaces(["ENSG99999999999"], {"P": {"ENSG00000141510"}}, mapping_applied=False)


def test_low_overlap_warns_but_proceeds():
    report = guard_namespaces(["ENSG00000141510", "ENSG00000012048", "ENSG00000157764"],
                              {"P": {"ENSG00000141510", "ENSG00000123456"}}, mapping_applied=False,
                              warn_fraction=0.5)
    assert report["overlap_with_gene_sets"] == 1
    assert report["warnings"]


def test_map_gene_sets_into_input_namespace(tmp_path):
    path = tmp_path / "map.tsv"
    path.write_text("from_id\tto_id\nTP53\tENSG00000141510\n")
    table = read_id_map(str(path))
    sets, audit = map_gene_sets({"P": {"ENSG00000141510", "ENSG99999999999"}}, table)
    assert sets["P"] == {"TP53"}
    assert audit["unmapped"] == 1


def test_cli_refuses_symbol_against_ensembl_without_a_map(tmp_path):
    out = tmp_path / "out"
    code = main(["ora", "--significant", str(SIGNIFICANT), "--background", str(BACKGROUND),
                 "--gmt", str(PANEL), "--organism", "Homo sapiens", "--id-type", "gene symbol",
                 "--out", str(out)])
    assert code == 2
    assert not (tmp_path / "out_report.json").exists()


def test_cli_runs_bundled_panel_through_the_mapping(tmp_path):
    out = str(tmp_path / "ora")
    code = main(["ora", "--significant", str(SIGNIFICANT), "--background", str(BACKGROUND),
                 "--gmt", str(PANEL), "--organism", "Homo sapiens", "--id-type", "gene symbol",
                 "--id-map", str(MAP), "--out", out])
    assert code == 0
    payload = json.loads(Path(out + "_report.json").read_text())
    mapping = payload["metadata"]["id_mapping"]
    assert mapping["overlap_fraction"] == 1.0
    assert mapping["background"]["input_ids"] == 1204
    assert payload["results"][0]["pathway"] == "Cellular response to hypoxia"
    assert Path(out + "_id_mapping.tsv").exists()


def test_cli_gsea_runs_bundled_panel_through_the_mapping(tmp_path):
    out = str(tmp_path / "gsea")
    code = main(["gsea", "--ranked", str(RANKED), "--gmt", str(PANEL), "--organism", "Homo sapiens",
                 "--id-type", "gene symbol", "--id-map", str(MAP), "--permutations", "100", "--seed", "7",
                 "--out", out])
    assert code == 0
    payload = json.loads(Path(out + "_report.json").read_text())
    scores = {row["pathway"]: row["normalized_enrichment_score"] for row in payload["results"]}
    assert max(scores, key=scores.get) == "Cellular response to hypoxia"
    assert payload["metadata"]["id_mapping"]["ranked"]["input_ids"] == 1204
