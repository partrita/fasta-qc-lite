//! Exact length-distribution statistics computed from a length histogram.
//!
//! Keeping `{length: count}` instead of every length makes memory bounded by the number of
//! distinct sequence lengths, while every metric (median, p90, N50) stays exact.

use std::collections::BTreeMap;

pub type Hist = BTreeMap<u64, u64>;

#[derive(Debug, Clone, PartialEq)]
pub struct LengthSummary {
    pub sequences: u64,
    pub total_bp: u64,
    pub min_len: Option<u64>,
    pub median_len: Option<f64>,
    pub p90_len: Option<u64>,
    pub max_len: Option<u64>,
    pub mean_len: Option<f64>,
    pub n50: Option<u64>,
}

impl LengthSummary {
    pub fn empty() -> Self {
        LengthSummary {
            sequences: 0,
            total_bp: 0,
            min_len: None,
            median_len: None,
            p90_len: None,
            max_len: None,
            mean_len: None,
            n50: None,
        }
    }
}

/// Round to one decimal place (Python `round(x, 1)` equivalent for positive values).
pub fn round1(value: f64) -> f64 {
    format!("{:.1}", value).parse::<f64>().unwrap_or(value)
}

/// Round to `digits` decimal places.
pub fn round_digits(value: f64, digits: usize) -> f64 {
    let text = format!("{:.*}", digits, value);
    text.parse::<f64>().unwrap_or(value)
}

/// Return the 1-indexed *k*-th smallest value in the multiset described by *hist*.
pub fn kth_smallest(hist: &Hist, k: u64) -> Result<u64, String> {
    let mut seen: u64 = 0;
    for (&value, &count) in hist {
        if count == 0 {
            continue;
        }
        seen += count;
        if seen >= k {
            return Ok(value);
        }
    }
    let total: u64 = hist.values().filter(|&&c| c > 0).sum();
    Err(format!("k={} is out of range for {} values", k, total))
}

/// Nearest-rank percentile (`ceil(pct/100 * n)`-th smallest value).
pub fn percentile(hist: &Hist, pct: u64) -> Option<u64> {
    let total: u64 = hist.values().filter(|&&c| c > 0).sum();
    if total == 0 {
        return None;
    }
    let mut rank = (pct * total).div_ceil(100);
    rank = rank.max(1).min(total);
    kth_smallest(hist, rank).ok()
}

/// Compute min / median / p90 / max / mean / N50 from a length histogram.
pub fn summarize_lengths(hist: &Hist) -> LengthSummary {
    let sequences: u64 = hist.values().filter(|&&c| c > 0).sum();
    if sequences == 0 {
        return LengthSummary::empty();
    }
    let total_bp: u64 = hist
        .iter()
        .filter(|(_, &c)| c > 0)
        .map(|(&l, &c)| l * c)
        .sum();
    let keys: Vec<u64> = hist
        .iter()
        .filter(|(_, &c)| c > 0)
        .map(|(&l, _)| l)
        .collect();
    let min_len = *keys.first().unwrap();
    let max_len = *keys.last().unwrap();
    let mean_len = total_bp as f64 / sequences as f64;
    let median = if sequences % 2 == 1 {
        kth_smallest(hist, sequences.div_ceil(2)).unwrap_or(0) as f64
    } else {
        let low = kth_smallest(hist, sequences / 2).unwrap_or(0);
        let high = kth_smallest(hist, sequences / 2 + 1).unwrap_or(0);
        (low + high) as f64 / 2.0
    };
    let p90 = percentile(hist, 90);
    let mut n50 = None;
    if total_bp > 0 {
        let mut cumulative: u128 = 0;
        for &length in keys.iter().rev() {
            let count = hist.get(&length).copied().unwrap_or(0) as u128;
            cumulative += length as u128 * count;
            if cumulative * 2 >= total_bp as u128 {
                n50 = Some(length);
                break;
            }
        }
    }
    LengthSummary {
        sequences,
        total_bp,
        min_len: Some(min_len),
        median_len: Some(round1(median)),
        p90_len: p90,
        max_len: Some(max_len),
        mean_len: Some(round1(mean_len)),
        n50,
    }
}

/// Sum several `{length: count}` histograms into a new one.
pub fn merge_histograms<'a>(hists: impl IntoIterator<Item = &'a Hist>) -> Hist {
    let mut merged: Hist = BTreeMap::new();
    for hist in hists {
        for (&length, &count) in hist {
            *merged.entry(length).or_insert(0) += count;
        }
    }
    merged
}
