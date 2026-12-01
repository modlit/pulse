//! R-peak detection: a port of sleepecg 0.6.0's `detect_heartbeats` (a modified Pan-Tompkins
//! detector; `heartbeats.py` and `_heartbeat_detection.c`), plus local-maximum refinement.
//!
//! BSD 3-Clause License
//!
//! Copyright (c) 2021, Florian Hofer, Clemens Brunner
//! All rights reserved.
//!
//! Redistribution and use in source and binary forms, with or without
//! modification, are permitted provided that the following conditions are met:
//!
//! 1. Redistributions of source code must retain the above copyright notice, this
//!    list of conditions and the following disclaimer.
//!
//! 2. Redistributions in binary form must reproduce the above copyright notice,
//!    this list of conditions and the following disclaimer in the documentation
//!    and/or other materials provided with the distribution.
//!
//! 3. Neither the name of the copyright holder nor the names of its
//!    contributors may be used to endorse or promote products derived from
//!    this software without specific prior written permission.
//!
//! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
//! AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
//! IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
//! DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
//! FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
//! DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
//! SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
//! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
//! OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//! OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//!
//! Changes from the original: written in Rust; the learning phase is clamped to the signal
//! length; the RR history grows as needed rather than being a fixed-size C array.
use crate::filter::{butter_bandpass_sos, sosfiltfilt};

/// Beat sample indices, as `sleepecg.detect_heartbeats(ecg, fs)` returns them.
pub fn detect(ecg: &[f64], fs: f64) -> Vec<u32> {
    if ecg.len() < 2 {
        return Vec::new();
    }
    // Skip a flat start, which would upset the thresholds.
    let first = if ecg[1] == ecg[0] {
        match ecg.iter().position(|v| *v != ecg[0]) {
            Some(i) => i,
            None => return Vec::new(),
        }
    } else {
        0
    };
    let sos = butter_bandpass_sos(5.0, 30.0, fs);
    let filtered = sosfiltfilt(&sos, &ecg[first..]);
    let n = filtered.len();
    // Five-point derivative: np.correlate(x, [-1, -2, 0, 2, 1], mode="same").
    let at = |i: isize| if i >= 0 && (i as usize) < n { filtered[i as usize] } else { 0.0 };
    let derivative: Vec<f64> = (0..n as isize)
        .map(|i| -at(i - 2) + -2.0 * at(i - 1) + 0.0 * at(i) + 2.0 * at(i + 1) + at(i + 2))
        .collect();
    let width = (0.15 * fs) as usize;
    if width == 0 || width > n {
        return Vec::new();
    }
    let integrated = squared_moving_integration(&derivative, width);
    thresholding(&filtered, &integrated, fs).into_iter().map(|i| (i + first) as u32).collect()
}

fn squared_moving_integration(input: &[f64], w: usize) -> Vec<f64> {
    let n = input.len();
    let mut out = vec![0.0; n];
    let mut buf = vec![0.0; w];
    let mut sum = 0.0;
    let half = (w + 1) / 2;
    for i in 0..half {
        let sq = input[i] * input[i];
        buf[i % w] = sq;
        sum += sq;
    }
    for i in half..n {
        out[i - half] = sum;
        sum -= buf[i % w];
        let sq = input[i] * input[i];
        buf[i % w] = sq;
        sum += sq;
    }
    for i in n..n + half {
        out[i - half] = sum;
        sum -= buf[i % w];
    }
    out
}

/// Line-by-line port of `_thresholding` in `_heartbeat_detection.c`.
fn thresholding(f: &[f64], g: &[f64], fs: f64) -> Vec<usize> {
    let len = g.len() as i64;
    let mut beats = Vec::new();
    let refractory = (0.2 * fs) as i64;
    let t_wave = (0.36 * fs) as i64;

    let learn = ((2.0 * fs) as usize).min(f.len());
    let (mut fmax, mut fsum, mut imax, mut isum) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for i in 0..learn {
        if f[i] > fmax {
            fmax = f[i];
        }
        if g[i] > imax {
            imax = g[i];
        }
        fsum += f[i];
        isum += g[i];
    }
    let mut spkf = fmax;
    let mut npkf = fsum / learn as f64;
    let mut spki = imax;
    let mut npki = isum / learn as f64;
    let mut th_i1 = npki + 0.25 * (spki - npki);
    let mut th_f1 = npkf + 0.25 * (spkf - npkf);

    let mut rr_hist: Vec<f64> = vec![0.0; (len / refractory.max(1)) as usize + 2];
    let mut num_peaks: i64 = 0;
    let mut rr_missed_limit = 0.0f64;
    let mut peakf = 0.0f64;
    let mut rr_low = 0.0f64;
    let mut rr_high = 0.0f64;
    let mut peaki = 0.0f64;
    let mut do_searchback = true;
    let mut peak_index: i64 = -refractory + 1;
    let mut prev_peak: i64 = -refractory + 1;
    let mut sb_start: i64 = prev_peak + refractory;

    let mut index: i64 = 1;
    while index < len - 1 {
        let mut signal = false;
        let mut noise = false;
        if (num_peaks > 1 && (index - prev_peak) as f64 > rr_missed_limit && do_searchback)
            || (num_peaks == 0 && index as f64 > fs)
            || (num_peaks == 1 && (index - prev_peak) as f64 > 1.5 * fs)
        {
            for i in 1..16 {
                let mut found = false;
                let div = (1i64 << i) as f64;
                let mut best = sb_start;
                let mut best_amp = -1.0f64;
                let mut sb = best;
                while sb < index {
                    peakf = f[sb as usize];
                    if peakf > f[(sb + 1) as usize] {
                        if peakf > f[(sb - 1) as usize] {
                            peaki = g[sb as usize];
                            if (th_f1 / div < peakf && peakf < th_f1 && th_i1 / div < peaki)
                                || (th_i1 / div < peaki && peaki < th_i1 && th_f1 / div < peakf)
                            {
                                if peakf > best_amp {
                                    best = sb;
                                    best_amp = f[sb as usize];
                                    found = true;
                                }
                            }
                        }
                        sb += 1;
                    }
                    sb += 1;
                }
                if found {
                    spki = 0.25 * peaki + 0.75 * spki;
                    spkf = 0.25 * peakf + 0.75 * spkf;
                    signal = true;
                    peak_index = best;
                    do_searchback = false;
                    break;
                }
            }
            if !signal {
                sb_start = index;
            }
        } else if f[index as usize] > f[(index + 1) as usize] {
            if f[index as usize] > f[(index - 1) as usize] {
                peakf = f[index as usize];
                peaki = g[index as usize];
                if peakf > th_f1 && peaki > th_i1 {
                    spkf = 0.125 * peakf + 0.875 * spkf;
                    spki = 0.125 * peaki + 0.875 * spki;
                    signal = true;
                    peak_index = index;
                } else {
                    noise = true;
                }
            }
            index += 1;
        }

        if signal && num_peaks > 0 {
            let rr = (peak_index - prev_peak) as f64;
            if rr < t_wave as f64 {
                let slope_max = |start: i64| {
                    let mut r = start;
                    let mut m = -1.0f64;
                    while r > 0 {
                        let here = f[r as usize];
                        let before = f[(r - 1) as usize];
                        if before > here {
                            break;
                        }
                        let s = here - before;
                        if s > m {
                            m = s;
                        }
                        r -= 1;
                    }
                    m
                };
                let this = slope_max(peak_index);
                let prev = slope_max(prev_peak);
                if this < prev / 2.0 {
                    signal = false;
                    noise = true;
                }
            }
        }

        if signal {
            num_peaks += 1;
            beats.push(peak_index as usize);
            th_i1 = npki + 0.25 * (spki - npki);
            th_f1 = npkf + 0.25 * (spkf - npkf);
            if num_peaks > 1 {
                let np = num_peaks as usize;
                if np >= rr_hist.len() {
                    rr_hist.resize(np + 1, 0.0);
                }
                rr_hist[np] = (peak_index - prev_peak) as f64;
                if num_peaks == 2 {
                    rr_low = 0.92 * rr_hist[np];
                    rr_high = 1.16 * rr_hist[np];
                }
                let (mut sum, mut count) = (0.0f64, 0.0f64);
                let mut irregular = false;
                let mut i = np;
                while i > 1 {
                    let r = rr_hist[i];
                    if rr_low < r && r < rr_high {
                        sum += r;
                        count += 1.0;
                        if count >= 8.0 {
                            break;
                        }
                    } else {
                        irregular = true;
                    }
                    i -= 1;
                }
                let avg = sum / count;
                rr_low = 0.92 * avg;
                rr_high = 1.16 * avg;
                rr_missed_limit = 1.66 * avg;
                if irregular {
                    th_f1 /= 2.0;
                    th_i1 /= 2.0;
                }
            }
            do_searchback = true;
            prev_peak = peak_index;
            sb_start = peak_index + refractory;
            index = peak_index + refractory;
        } else if noise {
            npki = 0.125 * peaki + 0.875 * npki;
            npkf = 0.125 * peakf + 0.875 * npkf;
            th_i1 = npki + 0.25 * (spki - npki);
            th_f1 = npkf + 0.25 * (spkf - npkf);
        }
        index += 1;
    }
    beats.sort_unstable();
    beats.dedup();
    beats
}

/// Moves each beat to the largest sample within `[b - half, b + half)`, clamped to the signal
/// (systole's `to_neighbour`, which crashes when that window runs off the start).
pub fn refine(ecg: &[f64], beats: &[u32], half: usize) -> Vec<u32> {
    beats.iter().map(|&b| snap(ecg, b as usize, half)).collect()
}

/// The refinement for one position, used when the user adds a beat.
pub fn snap(ecg: &[f64], t: usize, half: usize) -> u32 {
    if ecg.is_empty() {
        return 0;
    }
    let t = t.min(ecg.len() - 1);
    let lo = t.saturating_sub(half);
    let hi = (t + half).min(ecg.len()).max(lo + 1);
    let mut best = lo;
    for i in lo..hi {
        if ecg[i] > ecg[best] {
            best = i;
        }
    }
    best as u32
}
