//! The RR power spectrum as systole 0.3.5 computes it: a not-a-knot cubic spline of the RR
//! series on its cumulative time axis, sampled at 5 Hz, then scipy's Welch estimate with a
//! 256 s periodic Hann window (or the whole series if shorter), 50% overlap, constant detrend,
//! density scaling and a one-sided spectrum.
//!
//! Copyright 2019-2026 Micah Allen and the Embodied Computation Group, Aarhus University
//! (systole, Apache-2.0). Port of `systole/hrv.py::psd` and `frequency_domain`.
use crate::{fft::fft, spline::not_a_knot};
use std::f64::consts::PI;

pub const FS: f64 = 5.0;
pub const BANDS: [(f64, f64); 3] = [(0.003, 0.04), (0.04, 0.15), (0.15, 0.4)];

/// The RR series resampled at 5 Hz: `interp1d(cumsum(rr), rr, "cubic")` at
/// `arange(t[0], t[-1], 200)`.
pub fn resample(rr: &[f64]) -> Vec<f64> {
    let mut t = Vec::with_capacity(rr.len());
    let mut acc = 0.0;
    for v in rr {
        acc += v;
        t.push(acc);
    }
    let step = 1000.0 / FS;
    let (t0, t1) = (t[0], t[t.len() - 1]);
    let n = ((t1 - t0) / step).ceil().max(0.0) as usize;
    let xs: Vec<f64> = (0..n).map(|i| t0 + i as f64 * step).collect();
    not_a_knot(&t, rr, &xs)
}

/// Welch power spectral density (scipy defaults plus nperseg = nfft = min(1280, N)).
pub fn welch(x: &[f64], fs: f64) -> (Vec<f64>, Vec<f64>) {
    let n = x.len();
    let nper = n.min(256 * fs as usize);
    if nper < 2 {
        return (Vec::new(), Vec::new());
    }
    let nover = nper / 2;
    let step = nper - nover;
    let nseg = (n - nover) / step;
    let win: Vec<f64> = (0..nper).map(|k| 0.5 - 0.5 * (2.0 * PI * k as f64 / nper as f64).cos()).collect();
    let scale = 1.0 / (fs * win.iter().map(|w| w * w).sum::<f64>());
    let nf = nper / 2 + 1;
    let mut acc = vec![0.0; nf];
    let (mut re, mut im) = (vec![0.0; nper], vec![0.0; nper]);
    for s in 0..nseg {
        let seg = &x[s * step..s * step + nper];
        let mean = seg.iter().sum::<f64>() / nper as f64;
        for k in 0..nper {
            re[k] = (seg[k] - mean) * win[k];
            im[k] = 0.0;
        }
        fft(&mut re, &mut im);
        for k in 0..nf {
            let mut p = (re[k] * re[k] + im[k] * im[k]) * scale;
            let nyq = nper % 2 == 0 && k == nf - 1;
            if k != 0 && !nyq {
                p *= 2.0;
            }
            acc[k] += p;
        }
    }
    let val = 1.0 / (nper as f64 * (1.0 / fs));
    let freq = (0..nf).map(|k| k as f64 * val).collect();
    (freq, acc.into_iter().map(|p| p / nseg as f64).collect())
}

/// Frequencies (Hz) and power (s^2/Hz, systole's ms^2/1e6) of an RR series in ms.
pub fn rr_psd(rr: &[f64]) -> (Vec<f64>, Vec<f64>) {
    if rr.len() < 3 {
        return (Vec::new(), Vec::new());
    }
    let (f, p) = welch(&resample(rr), FS);
    (f, p.into_iter().map(|v| v / 1_000_000.0).collect())
}

fn round6(x: f64) -> f64 {
    (x * 1e6).round_ties_even() / 1e6
}

/// `[vlf, lf, hf, lf_hf, vlf_peak, lf_peak, hf_peak]`: trapezoid power (ms^2) over the bins in
/// [lo, hi), and the frequency of the largest bin rounded to 6 decimals. NaN for an empty band.
pub fn bands(freq: &[f64], power: &[f64]) -> [f64; 7] {
    let mut out = [f64::NAN; 7];
    for (b, (lo, hi)) in BANDS.iter().enumerate() {
        let idx: Vec<usize> = (0..freq.len()).filter(|&i| freq[i] >= *lo && freq[i] < *hi).collect();
        if idx.is_empty() {
            continue;
        }
        let mut area = 0.0;
        for w in idx.windows(2) {
            area += (freq[w[1]] - freq[w[0]]) * (power[w[1]] + power[w[0]]) / 2.0;
        }
        out[b] = area * 1_000_000.0;
        let mut best = idx[0];
        for &i in &idx {
            if power[i] > power[best] {
                best = i;
            }
        }
        out[4 + b] = round6(freq[best]);
    }
    out[3] = out[1] / out[2];
    out
}
