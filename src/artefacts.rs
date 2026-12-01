//! Artefact detection and correction for RR series (Lipponen and Tarvainen 2019), as systole
//! 0.3.5 implements them, plus deterministic artefact injection for the demos.
//!
//! Copyright 2019-2026 Micah Allen and the Embodied Computation Group, Aarhus University.
//! Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0).
//! This file is a port of `systole/detection.py::rr_artefacts` and
//! `systole/correction.py::{correct_missed_rr, correct_extra_rr, interpolate_rr, _correct_rr,
//! correct_rr}` (systole-core 0.3.5, repository commit 0930389), changed into Rust.
//!
//! Quirks kept from the original:
//! - the "next interval is also an outlier" rule never fires there (it tests `cond[i] is True`
//!   on a numpy bool), so it is left out here;
//! - `correct_rr` corrects missed intervals first, then extra ones, with no re-detection in
//!   between, then interpolates ectopic, short and long intervals in one pass.

pub const MISSED: u8 = 1;
pub const EXTRA: u8 = 2;
pub const ECTOPIC: u8 = 4;
pub const LONG: u8 = 8;
pub const SHORT: u8 = 16;

const C1: f64 = 0.13;
const C2: f64 = 0.17;
const ALPHA: f64 = 5.2;

fn sorted(w: &[f64]) -> Vec<f64> {
    let mut s = w.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    s
}

/// pandas `rolling(window, center=True, min_periods=1)` windows for an odd window.
fn window(x: &[f64], i: usize, w: usize) -> &[f64] {
    let h = w / 2;
    &x[i.saturating_sub(h)..(i + h + 1).min(x.len())]
}

/// pandas' linear-interpolated rolling quantile.
fn quantile(s: &[f64], q: f64) -> f64 {
    let n = s.len();
    if n == 1 {
        return s[0];
    }
    let f = q * (n - 1) as f64;
    let i = f as usize;
    if i as f64 == f {
        s[i]
    } else {
        s[i] + (s[i + 1] - s[i]) * (f - i as f64)
    }
}

fn rolling_q13(x: &[f64]) -> Vec<f64> {
    (0..x.len())
        .map(|i| {
            let s = sorted(window(x, i, 91));
            ALPHA * ((quantile(&s, 0.75) - quantile(&s, 0.25)) / 2.0)
        })
        .collect()
}

fn median_sorted(s: &[f64]) -> f64 {
    let n = s.len();
    if n % 2 == 1 { s[n / 2] } else { (s[n / 2 - 1] + s[n / 2]) / 2.0 }
}

/// One bitmask per interval: missed 1, extra 2, ectopic 4, long 8, short 16.
pub fn rr_artefacts(rr: &[f64]) -> Vec<u8> {
    let n = rr.len();
    if n < 3 {
        return vec![0; n];
    }
    // Subspace 1: successive differences, scaled by a rolling quartile-range threshold.
    let mut drr: Vec<f64> = (0..n).map(|i| if i == 0 { 0.0 } else { rr[i] - rr[i - 1] }).collect();
    drr[0] = drr[1..].iter().sum::<f64>() / (n - 1) as f64;
    let th1 = rolling_q13(&drr.iter().map(|v| v.abs()).collect::<Vec<_>>());
    let d: Vec<f64> = (0..n).map(|i| drr[i] / th1[i]).collect();
    let s11 = &d;
    // Differences from the rolling median.
    let med: Vec<f64> = (0..n).map(|i| median_sorted(&sorted(window(rr, i, 11)))).collect();
    let mut mrr: Vec<f64> = (0..n).map(|i| rr[i] - med[i]).collect();
    for v in mrr.iter_mut() {
        if *v < 0.0 {
            *v *= 2.0;
        }
    }
    let th2 = rolling_q13(&mrr.iter().map(|v| v.abs()).collect::<Vec<_>>());
    for i in 0..n {
        mrr[i] /= th2[i];
    }
    // Subspace 2.
    let mut s12 = vec![0.0; n];
    for i in 1..n - 1 {
        s12[i] = if d[i] < 0.0 { d[i - 1].min(d[i + 1]) } else { d[i - 1].max(d[i + 1]) };
    }
    // Subspace 3.
    let mut s22 = vec![0.0; n];
    for i in 0..n - 2 {
        s22[i] = if d[i] >= 0.0 { d[i + 1].min(d[i + 2]) } else { d[i + 1].max(d[i + 2]) };
    }
    let gmed = median_sorted(&sorted(rr));

    let mut out = vec![0u8; n];
    for i in 0..n {
        let c1 = s11[i] > 1.0 && s12[i] < (-C1 * s11[i] - C2);
        let c2 = s11[i] < -1.0 && s12[i] > (-C1 * s11[i] + C2);
        let ectopic = (c1 || c2) && i >= 2 && i + 2 < n;
        let mut long = (s11[i] > 1.0 && s22[i] < -1.0) || (mrr[i].abs() > 3.0 && rr[i] > gmed);
        let mut short = (s11[i] < -1.0 && s22[i] > 1.0) || (mrr[i].abs() > 3.0 && rr[i] <= gmed);
        if ectopic {
            short = false;
            long = false;
        }
        let missed = ((rr[i] / 2.0) - med[i]).abs() < th2[i] && long;
        if missed {
            long = false;
        }
        let next = if i + 1 < n { rr[i + 1] } else { 0.0 };
        let extra = (rr[i] + next - med[i]).abs() < th2[i] && short;
        if extra {
            short = false;
        }
        if i == 0 || i == n - 1 {
            short = false;
            long = false;
        }
        out[i] = (missed as u8) * MISSED + (extra as u8) * EXTRA + (ectopic as u8) * ECTOPIC + (long as u8) * LONG + (short as u8) * SHORT;
    }
    out
}

/// `np.interp(arange(n), kept, rr[kept])`: linear interpolation over the unflagged intervals.
fn interpolate(rr: &[f64], bad: &[bool]) -> Vec<f64> {
    let xp: Vec<usize> = (0..rr.len()).filter(|&i| !bad[i]).collect();
    if xp.is_empty() {
        return rr.to_vec();
    }
    let mut out = Vec::with_capacity(rr.len());
    let mut j = 0usize;
    for i in 0..rr.len() {
        if i <= xp[0] {
            out.push(rr[xp[0]]);
            continue;
        }
        if i >= *xp.last().unwrap() {
            out.push(rr[*xp.last().unwrap()]);
            continue;
        }
        while xp[j + 1] <= i {
            j += 1;
        }
        if xp[j] == i {
            out.push(rr[i]);
        } else {
            let (x0, x1) = (xp[j] as f64, xp[j + 1] as f64);
            let slope = (rr[xp[j + 1]] - rr[xp[j]]) / (x1 - x0);
            out.push(slope * (i as f64 - x0) + rr[xp[j]]);
        }
    }
    out
}

/// systole's `correct_rr`: the corrected series and the counts (missed, extra, ectopic, short,
/// long) as systole reports them.
pub fn correct_rr(rr: &[f64]) -> (Vec<f64>, [u32; 5]) {
    let flags = rr_artefacts(rr);
    // Rows: missed, extra, ectopic, short, long.
    let bits = [MISSED, EXTRA, ECTOPIC, SHORT, LONG];
    let mut art: Vec<Vec<bool>> = bits.iter().map(|b| flags.iter().map(|f| f & b != 0).collect()).collect();
    let mut clean = rr.to_vec();
    let mut counts = [0u32; 5];

    // Missed: halve the interval and insert a copy before it.
    let missed: Vec<usize> = (0..clean.len()).filter(|&i| art[0][i]).collect();
    counts[0] = missed.len() as u32;
    for (k, &i0) in missed.iter().enumerate() {
        let idx = i0 + k;
        clean[idx] /= 2.0;
        let v = clean[idx];
        clean.insert(idx, v);
        for row in art.iter_mut() {
            row.insert(idx, false);
        }
    }
    // Extra: move the interval into the next one and remove it.
    let extra: Vec<usize> = (0..clean.len()).filter(|&i| art[1][i]).collect();
    counts[1] = extra.len() as u32;
    for (k, &i0) in extra.iter().enumerate() {
        let idx = i0 - k;
        if idx + 1 < clean.len() {
            clean[idx + 1] += clean[idx];
        }
        clean.remove(idx);
        for row in art.iter_mut() {
            row.remove(idx);
        }
    }
    // Ectopic (and the interval before each), short and long: one interpolation pass.
    let ect: Vec<usize> = (0..clean.len()).filter(|&i| art[2][i]).collect();
    counts[2] = ect.len() as u32;
    for &i in &ect {
        if i > 0 {
            art[2][i - 1] = true;
            art[3][i - 1] = false;
            art[4][i - 1] = false;
        }
    }
    counts[3] = art[3].iter().filter(|v| **v).count() as u32;
    counts[4] = art[4].iter().filter(|v| **v).count() as u32;
    let bad: Vec<bool> = (0..clean.len()).map(|i| art[2][i] || art[3][i] || art[4][i]).collect();
    (interpolate(&clean, &bad), counts)
}

/// One missed, one extra and one ectopic beat, applied in that order to the evolving series
/// (each position refers to the series after the previous step): merge `missed` with the next
/// interval, split `extra` at 0.4/0.6, and scale `ectopic` by 0.75 and the next one by 1.25.
/// Positions that do not fit leave that step out.
pub fn inject(rr: &[f64], missed: usize, extra: usize, ectopic: usize) -> Vec<f64> {
    let mut x = rr.to_vec();
    if missed + 1 < x.len() {
        x[missed] += x[missed + 1];
        x.remove(missed + 1);
    }
    if extra < x.len() {
        let e = x[extra];
        x[extra] = e * 0.4;
        x.insert(extra + 1, e * 0.6);
    }
    if ectopic + 1 < x.len() {
        x[ectopic] *= 0.75;
        x[ectopic + 1] *= 1.25;
    }
    x
}

/// (50, 150, 250) for series of 260 intervals or more, otherwise (n/6, n/2, 5n/6).
pub fn default_inject_positions(n: usize) -> (usize, usize, usize) {
    if n >= 260 { (50, 150, 250) } else { (n / 6, n / 2, 5 * n / 6) }
}
