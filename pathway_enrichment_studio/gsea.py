"""Weighted running-sum GSEA using reproducible gene-set permutations.

This is a preranked, gene-set permutation implementation. It does not perform
phenotype-label permutations and therefore does not preserve gene-gene
correlation structure. Results must be interpreted with that limitation.
"""
from __future__ import annotations
import random
import math
from .stats import benjamini_hochberg


def _running_sum(ranked: list[tuple[str, float]], members: set[str], weight: float = 1.0):
    genes = [g for g, _ in ranked]
    hit_positions = [i for i, g in enumerate(genes) if g in members]
    nh, n = len(hit_positions), len(genes)
    if nh == 0 or nh == n:
        raise ValueError("GSEA gene set must overlap but not contain the entire ranked universe")
    hit_set = set(hit_positions)
    hit_weights = [abs(ranked[i][1]) ** weight for i in hit_positions]
    norm_hit = sum(hit_weights)
    if norm_hit == 0:
        hit_weights = [1.0] * nh
        norm_hit = float(nh)
    miss_step = 1.0 / (n - nh)
    weight_by_position = dict(zip(hit_positions, hit_weights))
    running = 0.0
    profile = []
    for i in range(n):
        if i in hit_set:
            running += weight_by_position[i] / norm_hit
        else:
            running -= miss_step
        profile.append(running)
    max_index = max(range(n), key=profile.__getitem__)
    min_index = min(range(n), key=profile.__getitem__)
    max_dev, min_dev = profile[max_index], profile[min_index]
    if abs(max_dev) >= abs(min_dev):
        return max_dev, max_index
    return min_dev, min_index


def enrichment_score(ranked: list[tuple[str, float]], members: set[str], weight: float = 1.0) -> float:
    """Return the signed weighted running-sum enrichment score."""
    return _running_sum(ranked, members, weight)[0]


def run_gsea(ranked: list[tuple[str, float]], gene_sets: dict[str, set[str]],
             permutations: int = 1000, seed: int = 1, weight: float = 1.0,
             min_size: int = 5, max_size: int = 500) -> list[dict]:
    if not isinstance(permutations, int) or permutations < 1:
        raise ValueError("permutations must be a positive integer")
    if not math.isfinite(weight) or weight < 0:
        raise ValueError("weight must be a finite non-negative number")
    if min_size < 1 or max_size < min_size:
        raise ValueError("gene-set size limits must satisfy 1 <= min_size <= max_size")
    universe = {g for g, _ in ranked}
    if len(universe) != len(ranked):
        raise ValueError("ranked genes must be unique")
    if any(not gene or not math.isfinite(score) for gene, score in ranked):
        raise ValueError("ranked genes must have non-empty IDs and finite scores")
    # Make the public API safe even when callers bypass the TSV reader.
    ranked = sorted(ranked, key=lambda item: (-item[1], item[0]))
    genes = [g for g, _ in ranked]
    results = []
    rng = random.Random(seed)
    for name, members in gene_sets.items():
        effective = members & universe
        size = len(effective)
        if size < min_size or size > max_size or size == len(universe):
            continue
        es, extremum_index = _running_sum(ranked, effective, weight)
        null = []
        for _ in range(permutations):
            sampled = set(rng.sample(genes, size))
            null.append(enrichment_score(ranked, sampled, weight))
        if es >= 0:
            tail = [v for v in null if v >= es]
            same_sign = [abs(v) for v in null if v > 0]
        else:
            tail = [v for v in null if v <= es]
            same_sign = [abs(v) for v in null if v < 0]
        p = (len(tail) + 1) / (permutations + 1)
        mean_null = sum(same_sign) / len(same_sign) if same_sign else None
        nes = es / mean_null if mean_null else None
        # Positive ES: hits at or before the positive running-sum maximum.
        # Negative ES: hits at or after the negative running-sum minimum.
        if es >= 0:
            leading = [gene for i, (gene, _score) in enumerate(ranked)
                       if i <= extremum_index and gene in effective]
        else:
            leading = [gene for i, (gene, _score) in enumerate(ranked)
                       if i >= extremum_index and gene in effective]
        results.append({"pathway": name, "set_size": size, "enrichment_score": es,
                        "normalized_enrichment_score": nes, "p_value": p,
                        "leading_edge_genes": leading, "universe_size": len(universe),
                        "permutations": permutations, "permutation_type": "gene_set"})
    q = benjamini_hochberg([r["p_value"] for r in results])
    for row, value in zip(results, q):
        row["adjusted_p_value"] = value
    return sorted(results, key=lambda r: (r["adjusted_p_value"], r["p_value"], r["pathway"]))
