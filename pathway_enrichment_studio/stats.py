"""Small statistical primitives with no external dependencies."""
from __future__ import annotations
import math


def _log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(x_minus_one: int, population: int, successes: int, draws: int) -> float:
    """P[X > x_minus_one] for X~Hypergeom(population, successes, draws)."""
    if population < 0 or successes < 0 or draws < 0 or successes > population or draws > population:
        raise ValueError("invalid hypergeometric parameters")
    lower = max(x_minus_one + 1, 0, draws - (population - successes))
    upper = min(successes, draws)
    if lower > upper:
        return 0.0
    log_den = _log_choose(population, draws)
    logs = [_log_choose(successes, k) + _log_choose(population - successes, draws - k) - log_den
            for k in range(lower, upper + 1)]
    peak = max(logs)
    value = math.exp(peak) * sum(math.exp(v - peak) for v in logs)
    return min(1.0, max(0.0, value))


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Return BH-adjusted p-values in original order, monotonically bounded."""
    n = len(p_values)
    if any(not math.isfinite(p) or p < 0 or p > 1 for p in p_values):
        raise ValueError("p-values must be finite and between 0 and 1")
    order = sorted(range(n), key=lambda i: p_values[i])
    adjusted = [1.0] * n
    running = 1.0
    for rank_index in range(n - 1, -1, -1):
        i = order[rank_index]
        rank = rank_index + 1
        running = min(running, p_values[i] * n / rank)
        adjusted[i] = min(1.0, running)
    return adjusted
