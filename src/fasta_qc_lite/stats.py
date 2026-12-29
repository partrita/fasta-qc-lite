"""Exact length-distribution statistics computed from a length histogram.

Keeping ``{length: count}`` instead of every length makes memory bounded by the number of
distinct sequence lengths, while every metric (median, p90, N50) stays exact.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class LengthSummary:
    sequences: int
    total_bp: int
    min_len: int | None
    median_len: float | None
    p90_len: int | None
    max_len: int | None
    mean_len: float | None
    n50: int | None


def kth_smallest(hist: dict[int, int], k: int) -> int:
    """Return the 1-indexed *k*-th smallest value in the multiset described by *hist*."""
    seen = 0
    for value in sorted(hist):
        count = hist[value]
        if count <= 0:
            continue
        seen += count
        if seen >= k:
            return value
    raise ValueError(f"k={k} is out of range for {sum(hist.values())} values")


def percentile(hist: dict[int, int], pct: int) -> int | None:
    """Nearest-rank percentile (``ceil(pct/100 * n)``-th smallest value)."""
    total = sum(c for c in hist.values() if c > 0)
    if total == 0:
        return None
    rank = (pct * total + 99) // 100
    rank = max(1, min(total, rank))
    return kth_smallest(hist, rank)


def summarize_lengths(hist: dict[int, int]) -> LengthSummary:
    """Compute min / median / p90 / max / mean / N50 from a length histogram."""
    sequences = sum(c for c in hist.values() if c > 0)
    if sequences == 0:
        return LengthSummary(0, 0, None, None, None, None, None, None)
    total_bp = sum(length * count for length, count in hist.items() if count > 0)
    keys = sorted(length for length, count in hist.items() if count > 0)
    min_len, max_len = keys[0], keys[-1]
    mean_len = total_bp / sequences
    if sequences % 2 == 1:
        median = float(kth_smallest(hist, (sequences + 1) // 2))
    else:
        low = kth_smallest(hist, sequences // 2)
        high = kth_smallest(hist, sequences // 2 + 1)
        median = (low + high) / 2.0
    p90 = percentile(hist, 90)
    n50 = None
    if total_bp > 0:
        cumulative = 0
        for length in reversed(keys):
            cumulative += length * hist[length]
            if cumulative * 2 >= total_bp:
                n50 = length
                break
    return LengthSummary(
        sequences=sequences,
        total_bp=total_bp,
        min_len=min_len,
        median_len=round(median, 1),
        p90_len=p90,
        max_len=max_len,
        mean_len=round(mean_len, 1),
        n50=n50,
    )


def merge_histograms(hists: list[dict[int, int]]) -> dict[int, int]:
    """Sum several ``{length: count}`` histograms into a new one."""
    merged: dict[int, int] = {}
    for hist in hists:
        for length, count in hist.items():
            merged[length] = merged.get(length, 0) + count
    return merged
