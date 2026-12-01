//! pulse: heart rate variability from RR intervals or a single-lead ECG, following systole 0.3.5
//! for the metrics and artefacts and sleepecg 0.6.0 for R-peak detection.
pub mod artefacts;
pub mod detect;
pub mod fft;
pub mod filter;
pub mod hrv;
pub mod parse;
pub mod psd;
pub mod spline;

#[cfg(test)]
mod testdata;
#[cfg(test)]
mod tests;

use parse::Parsed;

/// Engine state for the page's worker. The engine is pure: beat lists go in, results come out,
/// and the edit history stays in JavaScript.
#[derive(Default)]
pub struct State {
    pub text: Vec<u8>,
    pub input: Vec<f64>,
    pub message: String,
    pub ecg: Vec<f64>,
    pub extra: Vec<f64>,
    pub fs: f64,
    pub raw_beats: Vec<f64>,
    pub metrics: [f64; 16],
    pub rr: Vec<f64>,
    pub flags: Vec<u8>,
    pub freq: Vec<f64>,
    pub power: Vec<f64>,
    pub beats_out: Vec<f64>,
    pub counts: [u32; 5],
}

/// Beat times (ms) to RR intervals (ms).
pub fn beats_to_rr(beats: &[f64]) -> Vec<f64> {
    beats.windows(2).map(|w| w[1] - w[0]).collect()
}

/// RR intervals to beat times, starting at `t0`.
pub fn rr_to_beats(rr: &[f64], t0: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(rr.len() + 1);
    let mut t = t0;
    out.push(t);
    for r in rr {
        t += r;
        out.push(t);
    }
    out
}

impl State {
    /// 1 for an RR file, 2 for an ECG, 0 for an error (message set). On success the message
    /// holds the parser's note, if any.
    pub fn load(&mut self, text: &str) -> i32 {
        self.ecg.clear();
        self.extra.clear();
        self.raw_beats.clear();
        self.fs = 0.0;
        self.message.clear();
        match parse::parse(text) {
            Err(e) => {
                self.message = e;
                0
            }
            Ok(Parsed::Rr { rr_ms, note }) => {
                self.raw_beats = rr_to_beats(&rr_ms, 0.0);
                self.message = note.unwrap_or_default();
                1
            }
            Ok(Parsed::Ecg { samples, fs, extra }) => {
                self.ecg = samples;
                self.extra = extra.unwrap_or_default();
                self.fs = fs.unwrap_or(0.0);
                2
            }
        }
    }

    /// Detects and refines R peaks on a loaded ECG; for an RR file, the beats are already known.
    pub fn detect(&mut self) -> usize {
        if !self.ecg.is_empty() && self.fs > 0.0 {
            let idx = detect::refine(&self.ecg, &detect::detect(&self.ecg, self.fs), (0.1 * self.fs) as usize);
            let step = 1000.0 / self.fs;
            self.raw_beats = idx.iter().map(|&i| i as f64 * step).collect();
        }
        self.raw_beats.len()
    }

    pub fn snap(&self, t_ms: f64) -> f64 {
        if self.ecg.is_empty() || self.fs <= 0.0 {
            return t_ms;
        }
        let i = (t_ms * self.fs / 1000.0).round().max(0.0) as usize;
        detect::snap(&self.ecg, i, (0.1 * self.fs) as usize) as f64 * (1000.0 / self.fs)
    }

    pub fn analyse(&mut self, beats: &[f64]) {
        self.rr = beats_to_rr(beats);
        self.metrics = hrv::metrics(&self.rr);
        self.flags = artefacts::rr_artefacts(&self.rr);
        let (f, p) = if self.rr.len() >= hrv::MIN_INTERVALS { psd::rr_psd(&self.rr) } else { (Vec::new(), Vec::new()) };
        self.freq = f;
        self.power = p;
    }

    pub fn auto_correct(&mut self, beats: &[f64]) -> usize {
        if beats.len() < 4 {
            self.beats_out = beats.to_vec();
            self.counts = [0; 5];
            return beats.len();
        }
        let (c, counts) = artefacts::correct_rr(&beats_to_rr(beats));
        self.counts = counts;
        self.beats_out = rr_to_beats(&c, beats[0]);
        self.beats_out.len()
    }

    pub fn inject(&mut self, beats: &[f64]) -> usize {
        let rr = beats_to_rr(beats);
        let (a, b, c) = artefacts::default_inject_positions(rr.len());
        self.beats_out = if beats.is_empty() { Vec::new() } else { rr_to_beats(&artefacts::inject(&rr, a, b, c), beats[0]) };
        self.beats_out.len()
    }
}

// ---- WebAssembly exports: a single static State, used from one worker thread. ----

static mut STATE: Option<State> = None;

#[allow(static_mut_refs)]
fn st() -> &'static mut State {
    unsafe { STATE.get_or_insert_with(State::default) }
}

#[no_mangle]
pub extern "C" fn text_buffer(len: u32) -> *mut u8 {
    let s = st();
    s.text = vec![0; len as usize];
    s.text.as_mut_ptr()
}

#[no_mangle]
pub extern "C" fn input_buffer(len: u32) -> *mut f64 {
    let s = st();
    s.input = vec![0.0; len as usize];
    s.input.as_mut_ptr()
}

/// Parses the UTF-8 file in the text buffer: 1 RR, 2 ECG, 0 error (see `message_ptr`).
#[no_mangle]
pub extern "C" fn load_text(len: u32) -> i32 {
    let s = st();
    let bytes = std::mem::take(&mut s.text);
    let text = String::from_utf8_lossy(&bytes[..(len as usize).min(bytes.len())]).into_owned();
    s.load(&text)
}

#[no_mangle]
pub extern "C" fn message_ptr() -> *const u8 { st().message.as_ptr() }
#[no_mangle]
pub extern "C" fn message_len() -> u32 { st().message.len() as u32 }
#[no_mangle]
pub extern "C" fn set_fs(fs: f64) { st().fs = fs }
#[no_mangle]
pub extern "C" fn get_fs() -> f64 { st().fs }
#[no_mangle]
pub extern "C" fn detect() -> u32 { st().detect() as u32 }
#[no_mangle]
pub extern "C" fn raw_beats() -> *const f64 { st().raw_beats.as_ptr() }
#[no_mangle]
pub extern "C" fn ecg_ptr() -> *const f64 { st().ecg.as_ptr() }
#[no_mangle]
pub extern "C" fn ecg_len() -> u32 { st().ecg.len() as u32 }
#[no_mangle]
pub extern "C" fn extra_ptr() -> *const f64 { st().extra.as_ptr() }
#[no_mangle]
pub extern "C" fn extra_len() -> u32 { st().extra.len() as u32 }
#[no_mangle]
pub extern "C" fn snap(t_ms: f64) -> f64 { st().snap(t_ms) }

/// Beat times (ms) from the input buffer in, METRICS out. The other getters refer to this
/// analysis.
#[no_mangle]
pub extern "C" fn analyse(n: u32) -> *const f64 {
    let s = st();
    let beats = s.input[..n as usize].to_vec();
    s.analyse(&beats);
    s.metrics.as_ptr()
}
#[no_mangle]
pub extern "C" fn rr_ptr() -> *const f64 { st().rr.as_ptr() }
#[no_mangle]
pub extern "C" fn rr_len() -> u32 { st().rr.len() as u32 }
#[no_mangle]
pub extern "C" fn flags_ptr() -> *const u8 { st().flags.as_ptr() }
#[no_mangle]
pub extern "C" fn psd_freq() -> *const f64 { st().freq.as_ptr() }
#[no_mangle]
pub extern "C" fn psd_power() -> *const f64 { st().power.as_ptr() }
#[no_mangle]
pub extern "C" fn psd_len() -> u32 { st().freq.len() as u32 }

/// systole's correction on the beats in the input buffer; corrected beats at `beats_out`.
#[no_mangle]
pub extern "C" fn auto_correct(n: u32) -> u32 {
    let s = st();
    let beats = s.input[..n as usize].to_vec();
    s.auto_correct(&beats) as u32
}
#[no_mangle]
pub extern "C" fn counts_ptr() -> *const u32 { st().counts.as_ptr() }

/// One missed, one extra and one ectopic beat added to the beats in the input buffer.
#[no_mangle]
pub extern "C" fn inject(n: u32) -> u32 {
    let s = st();
    let beats = s.input[..n as usize].to_vec();
    s.inject(&beats) as u32
}
#[no_mangle]
pub extern "C" fn beats_out() -> *const f64 { st().beats_out.as_ptr() }
