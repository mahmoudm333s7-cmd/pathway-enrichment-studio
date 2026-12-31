"""Over-representation analysis with an explicit tested-gene universe."""
from __future__ import annotations
from .stats import benjamini_hochberg, hypergeom_sf


def run_ora(significant: set[str], background: set[str], gene_sets: dict[str, set[str]],
            min_size: int = 5, max_size: int = 500) -> list[dict]:
    if not background:
        raise ValueError("background/universe must not be empty")
    if not significant:
        raise ValueError("significant gene list must not be empty")
    if not significant <= background:
        outside = sorted(significant - background)
        raise ValueError(f"significant genes outside declared background ({len(outside)}): {', '.join(outside[:8])}")
    if min_size < 1 or max_size < min_size:
        raise ValueError("gene-set size limits must satisfy 1 <= min_size <= max_size")
    query = significant & background
    results = []
    for name, members in gene_sets.items():
        effective = members & background
        size = len(effective)
        if size < min_size or size > max_size:
            continue
        overlap = query & effective
        # Include every size-eligible set in the multiple-testing family.
        # A set with zero observed overlap has an upper-tail p-value of 1.
        p = hypergeom_sf(len(overlap) - 1, len(background), size, len(query)) if overlap else 1.0
        results.append({"pathway": name, "set_size": size, "overlap": len(overlap),
                        "query_size": len(query), "background_size": len(background),
                        "p_value": p, "genes": sorted(overlap),
                        "universe_coverage": size / len(background)})
    q = benjamini_hochberg([r["p_value"] for r in results])
    for row, value in zip(results, q):
        row["adjusted_p_value"] = value
    return sorted(results, key=lambda r: (r["adjusted_p_value"], r["p_value"], r["pathway"]))
