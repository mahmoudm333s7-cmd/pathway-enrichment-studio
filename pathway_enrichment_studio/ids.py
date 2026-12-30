"""Identifier namespace detection, explicit mapping, and mapping audits.

The tool never guesses a mapping. If the input identifiers and the gene-set
identifiers look like different namespaces, or if nothing overlaps, the run
stops with an error instead of reporting an empty, silently wrong result.
"""
from __future__ import annotations

import re
from pathlib import Path

_PATTERNS = (
    ("ensembl_gene", re.compile(r"^ENS[A-Z]*G\d{11}(?:\.\d+)?$")),
    ("ensembl_transcript", re.compile(r"^ENS[A-Z]*T\d{11}(?:\.\d+)?$")),
    ("uniprot", re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")),
    ("entrez", re.compile(r"^[0-9]+$")),
    ("gene_symbol", re.compile(r"^[A-Za-z][A-Za-z0-9._@-]{0,24}$")),
)

DIRECTIONS = ("input-to-sets", "sets-to-input")


def classify_identifier(gene_id: str) -> str:
    """Return a namespace name for one identifier, or 'unknown'."""
    for name, pattern in _PATTERNS:
        if pattern.match(gene_id):
            return name
    return "unknown"


def detect_id_type(ids) -> dict:
    """Summarise the namespaces present in an iterable of identifiers."""
    counts: dict[str, int] = {}
    total = 0
    for gene_id in ids:
        total += 1
        name = classify_identifier(gene_id)
        counts[name] = counts.get(name, 0) + 1
    if not total:
        return {"type": "unknown", "n": 0, "fractions": {}}
    dominant = max(counts, key=lambda key: (counts[key], key != "unknown"))
    return {"type": dominant, "n": total,
            "fractions": {key: round(value / total, 4) for key, value in sorted(counts.items())}}


class MappingTable:
    """A many-to-many identifier map with recorded provenance."""

    def __init__(self, path: str, provenance: dict, forward: dict[str, list[str]],
                 reverse: dict[str, list[str]]):
        self.path = path
        self.provenance = provenance
        self.forward = forward
        self.reverse = reverse

    def targets(self, gene_id: str, direction: str = "input-to-sets") -> list[str]:
        table = self.forward if direction == "input-to-sets" else self.reverse
        return table.get(gene_id, [])


def read_id_map(path: str) -> MappingTable:
    """Read a TSV identifier map.

    The file has one ``from_id`` and one ``to_id`` column (header required,
    extra columns ignored) and may carry ``# key: value`` provenance lines.
    """
    provenance: dict[str, str] = {}
    forward: dict[str, list[str]] = {}
    reverse: dict[str, list[str]] = {}
    columns: dict[str, int] | None = None
    with open(path, encoding="utf-8", newline="") as handle:
        for line_no, line in enumerate(handle, 1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith("#"):
                key, _, value = line.lstrip("#").partition(":")
                if key.strip():
                    provenance[key.strip()] = value.strip()
                continue
            fields = line.split("\t")
            if columns is None:
                lowered = [field.strip().lower() for field in fields]
                if "from_id" not in lowered or "to_id" not in lowered:
                    raise ValueError(f"{path}:{line_no}: header must contain from_id and to_id columns")
                columns = {"from": lowered.index("from_id"), "to": lowered.index("to_id")}
                continue
            if len(fields) <= max(columns.values()):
                raise ValueError(f"{path}:{line_no}: row is shorter than the header")
            source = fields[columns["from"]].strip()
            target = fields[columns["to"]].strip()
            if not source or not target:
                raise ValueError(f"{path}:{line_no}: empty from_id or to_id")
            if target not in forward.setdefault(source, []):
                forward[source].append(target)
            if source not in reverse.setdefault(target, []):
                reverse[target].append(source)
    if columns is None or not forward:
        raise ValueError(f"{path}: no mapping rows found")
    return MappingTable(path, provenance, forward, reverse)


def map_ids(ids, table: MappingTable, direction: str = "input-to-sets") -> tuple[list[str], dict]:
    """Map a list of identifiers, returning mapped IDs and an audit block.

    One-to-many mappings keep every target. Two inputs that map to the same
    target collapse to one identifier and are counted.
    """
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {', '.join(DIRECTIONS)}")
    ids = list(ids)
    mapped: list[str] = []
    seen: set[str] = set()
    unmapped: list[str] = []
    one_to_many: dict[str, list[str]] = {}
    collapsed = 0
    for gene_id in ids:
        targets = table.targets(gene_id, direction)
        if not targets:
            unmapped.append(gene_id)
            continue
        if len(targets) > 1:
            one_to_many[gene_id] = list(targets)
        for target in targets:
            if target in seen:
                collapsed += 1
                continue
            seen.add(target)
            mapped.append(target)
    audit = {"direction": direction, "input_ids": len(ids),
             "mapped_ids": len(mapped), "unmapped": len(unmapped),
             "one_to_many": len(one_to_many), "collapsed_to_existing_target": collapsed,
             "unmapped_examples": sorted(unmapped)[:10],
             "one_to_many_examples": {key: value for key, value in list(sorted(one_to_many.items()))[:5]}}
    return mapped, audit


def map_ranked_rows(rows, table: MappingTable, direction: str = "input-to-sets"):
    """Map ranked (gene_id, score) rows, keeping the larger |score| on a collision."""
    kept: dict[str, float] = {}
    unmapped: list[str] = []
    one_to_many: dict[str, list[str]] = {}
    dropped: list[dict] = []
    for gene_id, score in rows:
        targets = table.targets(gene_id, direction)
        if not targets:
            unmapped.append(gene_id)
            continue
        if len(targets) > 1:
            one_to_many[gene_id] = list(targets)
        for target in targets:
            if target in kept and abs(kept[target]) >= abs(score):
                dropped.append({"gene_id": gene_id, "target": target, "score": score,
                                "kept_score": kept[target]})
                continue
            if target in kept:
                dropped.append({"gene_id": gene_id, "target": target, "score": kept[target],
                                "kept_score": score})
            kept[target] = score
    mapped_rows = list(kept.items())
    audit = {"direction": direction, "input_ids": len(rows), "mapped_ids": len(mapped_rows),
             "unmapped": len(unmapped), "one_to_many": len(one_to_many),
             "collapsed_to_existing_target": len(dropped),
             "unmapped_examples": sorted(unmapped)[:10],
             "one_to_many_examples": {key: value for key, value in list(sorted(one_to_many.items()))[:5]},
             "collision_rule": "largest |score| wins when two inputs map to one gene-set ID"}
    return mapped_rows, audit


def map_gene_sets(gene_sets: dict[str, set[str]], table: MappingTable) -> tuple[dict[str, set[str]], dict]:
    """Map gene-set members into the input namespace (sets-to-input direction)."""
    mapped_sets: dict[str, set[str]] = {}
    unmapped = 0
    one_to_many = 0
    total = 0
    for name, members in gene_sets.items():
        targets: set[str] = set()
        for member in members:
            total += 1
            hits = table.targets(member, "sets-to-input")
            if not hits:
                unmapped += 1
                continue
            if len(hits) > 1:
                one_to_many += 1
            targets.update(hits)
        mapped_sets[name] = targets
    audit = {"direction": "sets-to-input", "input_ids": total, "mapped_ids": total - unmapped,
             "unmapped": unmapped, "one_to_many": one_to_many,
             "collapsed_to_existing_target": 0,
             "note": "gene-set members were mapped into the input namespace"}
    return mapped_sets, audit


def overlap_fraction(ids, gene_sets: dict[str, set[str]]) -> tuple[int, float]:
    """How many of ``ids`` appear in at least one gene set."""
    universe: set[str] = set()
    for members in gene_sets.values():
        universe |= members
    hits = sum(1 for gene_id in ids if gene_id in universe)
    total = len(ids) if hasattr(ids, "__len__") else sum(1 for _ in ids)
    return hits, (hits / total if total else 0.0)


def guard_namespaces(input_ids, gene_sets: dict[str, set[str]], mapping_applied: bool,
                     warn_fraction: float = 0.05) -> dict:
    """Stop a run that would report zero enrichment because of a namespace mismatch."""
    set_universe: set[str] = set()
    for members in gene_sets.values():
        set_universe |= members
    input_ids = list(input_ids)
    input_report = detect_id_type(input_ids)
    set_report = detect_id_type(sorted(set_universe))
    hits, fraction = overlap_fraction(input_ids, gene_sets)
    if not mapping_applied and input_report["type"] != set_report["type"] \
            and "unknown" not in (input_report["type"], set_report["type"]):
        raise ValueError(
            f"input identifiers look like {input_report['type']} but the gene sets look like "
            f"{set_report['type']} ({input_report['n']} input IDs, {set_report['n']} gene-set IDs). "
            "Nothing was analysed. Supply --id-map with an explicit mapping, or prepare both sides "
            "in the same namespace."
        )
    if hits == 0:
        raise ValueError(
            "no input identifier appears in any gene set "
            f"({input_report['type']} input vs {set_report['type']} gene sets; "
            f"0/{input_report['n']} overlap). This is usually an identifier-namespace mismatch. "
            "Supply --id-map with an explicit mapping, or prepare both sides in the same namespace."
        )
    warnings = []
    if fraction < warn_fraction:
        warnings.append(f"only {hits}/{input_report['n']} input identifiers ({fraction:.1%}) appear in the gene sets")
    return {"input_id_type": input_report, "gene_set_id_type": set_report,
            "overlap_with_gene_sets": hits, "overlap_fraction": round(fraction, 4),
            "mapping_applied": mapping_applied, "warnings": warnings}
