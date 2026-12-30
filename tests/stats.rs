mod common;

use fasta_qc_lite::stats::{kth_smallest, merge_histograms, percentile, summarize_lengths, Hist};

fn hist(values: &[u64]) -> Hist {
    let mut h = Hist::new();
    for &v in values {
        *h.entry(v).or_insert(0) += 1;
    }
    h
}

#[test]
fn kth_smallest_basic() {
    let h = hist(&[5, 1, 3, 3, 9]);
    assert_eq!(kth_smallest(&h, 1), Ok(1));
    assert_eq!(kth_smallest(&h, 2), Ok(3));
    assert_eq!(kth_smallest(&h, 3), Ok(3));
    assert_eq!(kth_smallest(&h, 4), Ok(5));
    assert_eq!(kth_smallest(&h, 5), Ok(9));
}

#[test]
fn kth_smallest_out_of_range() {
    let h = hist(&[1, 2]);
    assert!(kth_smallest(&h, 3).is_err());
}

#[test]
fn percentile_nearest_rank() {
    assert_eq!(
        percentile(&hist(&(1..=10).collect::<Vec<_>>()), 90),
        Some(9)
    );
    assert_eq!(
        percentile(&hist(&(1..=100).collect::<Vec<_>>()), 90),
        Some(90)
    );
    assert_eq!(
        percentile(&hist(&(1..=11).collect::<Vec<_>>()), 90),
        Some(10)
    );
    assert_eq!(percentile(&hist(&[5]), 90), Some(5));
    assert_eq!(percentile(&hist(&[1, 2]), 50), Some(1));
    assert_eq!(percentile(&hist(&[1, 2]), 100), Some(2));
    assert_eq!(percentile(&Hist::new(), 90), None);
}

#[test]
fn summarize_odd_median() {
    let s = summarize_lengths(&hist(&[10, 20, 30]));
    assert_eq!(s.sequences, 3);
    assert_eq!(s.total_bp, 60);
    assert_eq!(s.min_len, Some(10));
    assert_eq!(s.median_len, Some(20.0));
    assert_eq!(s.p90_len, Some(30));
    assert_eq!(s.max_len, Some(30));
    assert_eq!(s.mean_len, Some(20.0));
    assert_eq!(s.n50, Some(30));
}

#[test]
fn summarize_even_median_averages_middle_values() {
    assert_eq!(summarize_lengths(&hist(&[10, 20])).median_len, Some(15.0));
    assert_eq!(
        summarize_lengths(&hist(&[10, 10, 30, 30])).median_len,
        Some(20.0)
    );
    assert_eq!(
        summarize_lengths(&hist(&[10, 11, 12, 13])).median_len,
        Some(11.5)
    );
}

#[test]
fn summarize_with_duplicates() {
    let s = summarize_lengths(&hist(&[10, 10, 10, 50]));
    assert_eq!(s.sequences, 4);
    assert_eq!(s.total_bp, 80);
    assert_eq!(s.min_len, Some(10));
    assert_eq!(s.max_len, Some(50));
    assert_eq!(s.median_len, Some(10.0));
    assert_eq!(s.p90_len, Some(50));
    assert_eq!(s.mean_len, Some(20.0));
}

#[test]
fn n50_examples() {
    let cases: [(&[u64], Option<u64>); 7] = [
        (&[100, 200, 300, 400], Some(300)),
        (&[10, 10, 10, 10], Some(10)),
        (&[5, 2, 2], Some(5)),
        (&[2, 2, 2], Some(2)),
        (&[4, 3, 3], Some(3)),
        (&[1500, 1200, 900, 600, 60], Some(1200)),
        (&[1], Some(1)),
    ];
    for (lengths, expected) in cases {
        assert_eq!(summarize_lengths(&hist(lengths)).n50, expected);
    }
}

#[test]
fn n50_none_when_all_zero_length() {
    let s = summarize_lengths(&hist(&[0, 0]));
    assert_eq!(s.sequences, 2);
    assert_eq!(s.total_bp, 0);
    assert_eq!(s.min_len, Some(0));
    assert_eq!(s.max_len, Some(0));
    assert_eq!(s.n50, None);
    assert_eq!(s.mean_len, Some(0.0));
}

#[test]
fn summarize_empty_histogram() {
    let s = summarize_lengths(&Hist::new());
    assert_eq!(s.sequences, 0);
    assert_eq!(s.total_bp, 0);
    assert_eq!(s.min_len, None);
    assert_eq!(s.median_len, None);
    assert_eq!(s.p90_len, None);
    assert_eq!(s.max_len, None);
    assert_eq!(s.mean_len, None);
    assert_eq!(s.n50, None);
}

#[test]
fn summarize_ignores_zero_count_entries() {
    let mut h = Hist::new();
    h.insert(10, 1);
    h.insert(20, 0);
    h.insert(30, 1);
    let s = summarize_lengths(&h);
    assert_eq!(s.sequences, 2);
    assert_eq!(s.max_len, Some(30));
    assert_eq!(s.total_bp, 40);
}

#[test]
fn merge_histograms_sums_counts() {
    let a = hist(&[10, 20, 20]);
    let b = hist(&[20, 30, 30, 30]);
    let m = merge_histograms([&a, &b]);
    assert_eq!(m.get(&10), Some(&1));
    assert_eq!(m.get(&20), Some(&3));
    assert_eq!(m.get(&30), Some(&3));
}

#[test]
fn round1_matches_python_rounding() {
    use fasta_qc_lite::stats::round1;
    assert_eq!(round1(115.555555), 115.6);
    assert_eq!(round1(47.5), 47.5);
    assert_eq!(round1(31.44), 31.4);
    assert_eq!(round1(22.222222), 22.2);
}
