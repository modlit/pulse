//! HRV metrics, as systole 0.3.5 computes them (without its rounding to 6 decimals).
//!
//! Copyright 2019-2026 Micah Allen and the Embodied Computation Group, Aarhus University
//! (systole, Apache-2.0). This file is a port of parts of `systole/hrv.py`.

/// Indices into the METRICS layout.
pub const N_BEATS: usize = 0;
pub const DURATION: usize = 1;
pub const MEAN_RR: usize = 2;
pub const SDNN: usize = 3;
pub const RMSSD: usize = 4;
pub const PNN50: usize = 5;
pub const SD1: usize = 6;
pub const SD2: usize = 7;
pub const VLF: usize = 8;
pub const LF: usize = 9;
pub const HF: usize = 10;
pub const LF_HF: usize = 11;
pub const VLF_PEAK: usize = 12;
pub const LF_PEAK: usize = 13;
pub const HF_PEAK: usize = 14;
pub const MEAN_HR: usize = 15;

/// Fewer intervals than this give NaN for everything but n and duration.
pub const MIN_INTERVALS: usize = 10;
/// LF, HF and LF/HF need at least this many seconds.
pub const MIN_FREQ_S: f64 = 120.0;

fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}

/// Population variance (ddof 0), as `np.std(x) ** 2`.
fn var0(x: &[f64]) -> f64 {
    let m = mean(x);
    x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / x.len() as f64
}

fn diff(x: &[f64]) -> Vec<f64> {
    x.windows(2).map(|w| w[1] - w[0]).collect()
}

/// `[mean_rr, sdnn, rmssd, pnn50, mean_hr, duration_s]`.
pub fn time_domain(rr: &[f64]) -> [f64; 6] {
    let n = rr.len() as f64;
    let m = mean(rr);
    let sdnn = (rr.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0)).sqrt();
    let d = diff(rr);
    let rmssd = mean(&d.iter().map(|v| v * v).collect::<Vec<_>>()).sqrt();
    let pnn50 = 100.0 * d.iter().filter(|v| v.abs() > 50.0).count() as f64 / d.len() as f64;
    let hr = mean(&rr.iter().map(|v| 60000.0 / v).collect::<Vec<_>>());
    [m, sdnn, rmssd, pnn50, hr, rr.iter().sum::<f64>() / 1000.0]
}

/// (SD1, SD2), both from population variances.
pub fn poincare(rr: &[f64]) -> (f64, f64) {
    let vd = var0(&diff(rr));
    ((vd * 0.5).sqrt(), (2.0 * var0(rr) - 0.5 * vd).sqrt())
}

/// The METRICS layout: `[n_beats, duration_s, mean_rr, sdnn, rmssd, pnn50, sd1, sd2, vlf, lf,
/// hf, lf_hf, vlf_peak, lf_peak, hf_peak, mean_hr]`. NaN where a value is not available.
pub fn metrics(rr: &[f64]) -> [f64; 16] {
    let mut out = [f64::NAN; 16];
    out[N_BEATS] = rr.len() as f64 + 1.0;
    out[DURATION] = rr.iter().sum::<f64>() / 1000.0;
    if rr.len() < MIN_INTERVALS {
        return out;
    }
    let t = time_domain(rr);
    out[MEAN_RR] = t[0];
    out[SDNN] = t[1];
    out[RMSSD] = t[2];
    out[PNN50] = t[3];
    out[MEAN_HR] = t[4];
    let (sd1, sd2) = poincare(rr);
    out[SD1] = sd1;
    out[SD2] = sd2;
    let (f, p) = crate::psd::rr_psd(rr);
    let b = crate::psd::bands(&f, &p);
    out[VLF] = b[0];
    out[VLF_PEAK] = b[4];
    if out[DURATION] >= MIN_FREQ_S {
        out[LF] = b[1];
        out[HF] = b[2];
        out[LF_HF] = b[3];
        out[LF_PEAK] = b[5];
        out[HF_PEAK] = b[6];
    }
    out
}
