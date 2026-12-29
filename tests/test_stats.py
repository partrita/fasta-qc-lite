from __future__ import annotations

import pytest

from fasta_qc_lite.stats import kth_smallest, merge_histograms, percentile, summarize_lengths


def _hist(values: list[int]) -> dict[int, int]:
    hist: dict[int, int] = {}
    for value in values:
        hist[value] = hist.get(value, 0) + 1
    return hist


def test_kth_smallest():
    hist = _hist([5, 1, 3, 3, 9])
    assert kth_smallest(hist, 1) == 1
    assert kth_smallest(hist, 2) == 3
    assert kth_smallest(hist, 3) == 3
    assert kth_smallest(hist, 4) == 5
    assert kth_smallest(hist, 5) == 9


def test_kth_smallest_out_of_range():
    with pytest.raises(ValueError):
        kth_smallest(_hist([1, 2]), 3)


def test_percentile_nearest_rank():
    assert percentile(_hist(list(range(1, 11))), 90) == 9
    assert percentile(_hist(list(range(1, 101))), 90) == 90
    assert percentile(_hist(list(range(1, 12))), 90) == 10
    assert percentile(_hist([5]), 90) == 5
    assert percentile(_hist([1, 2]), 50) == 1
    assert percentile(_hist([1, 2]), 100) == 2
    assert percentile(_hist([]), 90) is None


def test_summarize_lengths_odd_median():
    summary = summarize_lengths(_hist([10, 20, 30]))
    assert summary.sequences == 3
    assert summary.total_bp == 60
    assert summary.min_len == 10
    assert summary.median_len == 20.0
    assert summary.p90_len == 30
    assert summary.max_len == 30
    assert summary.mean_len == 20.0
    assert summary.n50 == 30


def test_summarize_lengths_even_median_averages_middle_values():
    assert summarize_lengths(_hist([10, 20])).median_len == 15.0
    assert summarize_lengths(_hist([10, 10, 30, 30])).median_len == 20.0
    assert summarize_lengths(_hist([10, 11, 12, 13])).median_len == 11.5


def test_summarize_lengths_with_duplicates():
    summary = summarize_lengths(_hist([10, 10, 10, 50]))
    assert summary.sequences == 4
    assert summary.total_bp == 80
    assert summary.min_len == 10
    assert summary.max_len == 50
    assert summary.median_len == 10.0
    assert summary.p90_len == 50
    assert summary.mean_len == 20.0


@pytest.mark.parametrize(
    ("lengths", "expected_n50"),
    [
        ([100, 200, 300, 400], 300),
        ([10, 10, 10, 10], 10),
        ([5, 2, 2], 5),
        ([2, 2, 2], 2),
        ([4, 3, 3], 3),
        ([1500, 1200, 900, 600, 60], 1200),
        ([1], 1),
    ],
)
def test_n50_examples(lengths, expected_n50):
    assert summarize_lengths(_hist(lengths)).n50 == expected_n50


def test_n50_none_when_all_sequences_are_zero_length():
    summary = summarize_lengths(_hist([0, 0]))
    assert summary.sequences == 2
    assert summary.total_bp == 0
    assert summary.min_len == 0
    assert summary.max_len == 0
    assert summary.n50 is None
    assert summary.mean_len == 0.0


def test_summarize_lengths_empty_histogram():
    summary = summarize_lengths({})
    assert summary.sequences == 0
    assert summary.total_bp == 0
    assert summary.min_len is None
    assert summary.median_len is None
    assert summary.p90_len is None
    assert summary.max_len is None
    assert summary.mean_len is None
    assert summary.n50 is None


def test_summarize_lengths_ignores_zero_count_entries():
    summary = summarize_lengths({10: 1, 20: 0, 30: 1})
    assert summary.sequences == 2
    assert summary.max_len == 30
    assert summary.total_bp == 40


def test_merge_histograms():
    merged = merge_histograms([{10: 1, 20: 2}, {20: 1, 30: 3}])
    assert merged == {10: 1, 20: 3, 30: 3}
