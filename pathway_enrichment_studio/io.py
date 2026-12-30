"""Strict, dependency-free readers for gene lists, ranked tables and GMT files."""
from __future__ import annotations
import csv
import math
from pathlib import Path


def read_gene_list(path: str) -> set[str]:
    genes = {line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines()
             if line.strip() and not line.lstrip().startswith("#")}
    if not genes:
        raise ValueError(f"{path}: gene list is empty")
    return genes


def read_gmt(path: str) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    with open(path, encoding="utf-8", newline="") as handle:
        for line_no, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{line_no}: GMT row needs name, description and at least one gene")
            name, _description, *genes = fields
            if not name:
                raise ValueError(f"{path}:{line_no}: pathway name is empty")
            if name in sets:
                raise ValueError(f"{path}:{line_no}: duplicate pathway name {name!r}")
            members = {g for g in genes if g}
            if not members:
                raise ValueError(f"{path}:{line_no}: pathway {name!r} has no genes")
            sets[name] = members
    if not sets:
        raise ValueError(f"{path}: no gene sets found")
    return sets


def read_ranked_table(path: str, score_column: str = "stat") -> list[tuple[str, float]]:
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "gene_id" not in reader.fieldnames or score_column not in reader.fieldnames:
            raise ValueError(f"{path}: expected tab-separated columns gene_id and {score_column}")
        rows = []
        seen = set()
        for line_no, row in enumerate(reader, 2):
            gene = (row.get("gene_id") or "").strip()
            if not gene:
                raise ValueError(f"{path}:{line_no}: gene_id is empty")
            if gene in seen:
                raise ValueError(f"{path}:{line_no}: duplicate gene_id {gene!r}; resolve duplicates before GSEA")
            seen.add(gene)
            try:
                score = float(row[score_column])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{path}:{line_no}: invalid score for {gene!r}") from exc
            if not math.isfinite(score):
                raise ValueError(f"{path}:{line_no}: score for {gene!r} is not finite")
            rows.append((gene, score))
    if len(rows) < 2:
        raise ValueError("ranked input must contain at least two genes")
    rows.sort(key=lambda item: (-item[1], item[0]))
    return rows
