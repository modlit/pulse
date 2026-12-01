use crate::parse::{parse, Parsed};
use crate::testdata as td;

fn fx(name: &str) -> String {
    std::fs::read_to_string(format!("{}/src/fixtures/parse/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}
fn demo(name: &str) -> String {
    std::fs::read_to_string(format!("{}/data/demo/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}
fn rr_of(p: Result<Parsed, String>) -> (Vec<f64>, Option<String>) {
    match p {
        Ok(Parsed::Rr { rr_ms, note }) => (rr_ms, note),
        Ok(Parsed::Ecg { .. }) => panic!("expected RR, got ECG"),
        Err(e) => panic!("expected RR, got error {e}"),
    }
}
fn close(a: f64, b: f64, rel: f64) -> bool {
    (a.is_nan() && b.is_nan()) || (a - b).abs() <= rel * a.abs().max(b.abs()).max(1e-300)
}

// ---------------------------------------------------------------- Task 2: parsers
#[test]
fn parses_every_format() {
    for (name, n, first, last) in [
        ("polar_h10.txt", 16, 812.0, 799.0),
        ("polar_sensor_logger.csv", 12, 812.0, 840.0),
        ("elite_hrv.txt", 14, 812.0, 818.0),
        ("kubios_rr_ms.txt", 15, 812.0, 806.0),
        ("kubios_rr_s.txt", 15, 812.0, 806.0),
        ("plain_one_per_line.txt", 10, 812.0, 810.0),
        ("comma_list.txt", 13, 812.0, 833.0),
        ("systole_indexed.csv", 11, 812.0, 826.0),
    ] {
        let (rr, _) = rr_of(parse(&fx(name)));
        assert_eq!(rr.len(), n, "{name}");
        assert!(close(rr[0], first, 1e-12) && close(rr[n - 1], last, 1e-12), "{name}: {} {}", rr[0], rr[n - 1]);
    }
    let (_, note) = rr_of(parse(&fx("elite_hrv.txt")));
    assert!(note.unwrap().contains("2 rows"));
    match parse(&fx("ecg_time_column.csv")) {
        Ok(Parsed::Ecg { samples, fs, extra }) => {
            assert_eq!(samples.len(), 400);
            assert!((fs.unwrap() - 200.0).abs() < 1e-6);
            assert!(extra.is_none());
            assert_eq!(samples[0], -0.05);
        }
        _ => panic!("ecg_time_column"),
    }
    match parse(&fx("ecg_no_time.csv")) {
        Ok(Parsed::Ecg { samples, fs, .. }) => {
            assert_eq!(samples.len(), 500);
            assert!(fs.is_none());
        }
        _ => panic!("ecg_no_time"),
    }
}

#[test]
fn seconds_converted() {
    let (s, note) = rr_of(parse(&fx("kubios_rr_s.txt")));
    let (m, note_m) = rr_of(parse(&fx("kubios_rr_ms.txt")));
    assert_eq!(s.len(), m.len());
    for (a, b) in s.iter().zip(&m) {
        assert!((a - b).abs() < 1e-9, "{a} {b}");
    }
    assert!(note.unwrap().contains("seconds"));
    assert!(note_m.is_none());
}

#[test]
fn systole_rr_txt() {
    let (rr, _) = rr_of(parse(&demo("rr.txt")));
    assert_eq!(rr, td::RR_TXT);
}

#[test]
fn demo_ecg() {
    match parse(&demo("f1o01.csv")) {
        Ok(Parsed::Ecg { samples, fs, extra }) => {
            assert_eq!(samples.len(), 75_000);
            assert_eq!(fs, Some(250.0));
            assert_eq!(extra.unwrap().len(), 75_000);
        }
        _ => panic!("f1o01.csv"),
    }
}

#[test]
fn refusals() {
    for (name, msg) in [
        ("bpm_only.csv", "looks like heart rate in bpm, not RR intervals"),
        ("empty.txt", "no numeric column found"),
        ("junk.csv", "no numeric column found"),
    ] {
        match parse(&fx(name)) {
            Err(e) => assert!(e.contains(msg), "{name}: {e}"),
            Ok(_) => panic!("{name} should be refused"),
        }
    }
    match parse("800\n810\n790\n") {
        Err(e) => assert!(e.contains("fewer than 10 intervals"), "{e}"),
        Ok(_) => panic!("short file should be refused"),
    }
}

// ---------------------------------------------------------------- Task 3: time domain and Poincare
use crate::hrv;

const CASES: &[(&str, &[f64], &[f64])] = &[
    ("RR_TXT", td::RR_TXT, td::RR_TXT_METRICS),
    ("F1Y01", td::F1Y01, td::F1Y01_METRICS),
    ("F1O01", td::F1O01, td::F1O01_METRICS),
    ("NSR_CLEAN", td::NSR_CLEAN, td::NSR_CLEAN_METRICS),
    ("NSR_V", td::NSR_V, td::NSR_V_METRICS),
    ("RR_TXT_CORR", td::RR_TXT_CORR, td::RR_TXT_CORR_METRICS),
    ("F1Y01_CORR", td::F1Y01_CORR, td::F1Y01_CORR_METRICS),
    ("F1O01_CORR", td::F1O01_CORR, td::F1O01_CORR_METRICS),
    ("NSR_CLEAN_CORR", td::NSR_CLEAN_CORR, td::NSR_CLEAN_CORR_METRICS),
    ("NSR_V_CORR", td::NSR_V_CORR, td::NSR_V_CORR_METRICS),
    ("F1Y01_INJ", td::F1Y01_INJ, td::F1Y01_INJ_METRICS),
    ("F1O01_INJ", td::F1O01_INJ, td::F1O01_INJ_METRICS),
    ("F1Y01_INJ_CORR", td::F1Y01_INJ_CORR, td::F1Y01_INJ_CORR_METRICS),
    ("F1O01_INJ_CORR", td::F1O01_INJ_CORR, td::F1O01_INJ_CORR_METRICS),
];

#[test]
fn time_domain_matches_systole() {
    for (name, rr, m) in CASES {
        let t = hrv::time_domain(rr);
        // [mean_rr, sdnn, rmssd, pnn50, mean_hr, duration_s] vs METRICS [2, 3, 4, 5, 15, 1]
        for (k, idx) in [2usize, 3, 4, 5, 15, 1].iter().enumerate() {
            assert!(close(t[k], m[*idx], 1e-6), "{name} field {idx}: {} vs {}", t[k], m[*idx]);
        }
    }
}

#[test]
fn poincare_matches_systole() {
    for (name, rr, m) in CASES {
        let (sd1, sd2) = hrv::poincare(rr);
        assert!(close(sd1, m[6], 1e-6) && close(sd2, m[7], 1e-6), "{name}: {sd1} {sd2}");
    }
}

#[test]
fn short_series() {
    let m = hrv::metrics(&[800.0; 9]);
    assert_eq!(m[0], 10.0);
    assert!(close(m[1], 7.2, 1e-12));
    assert!(m[2..].iter().all(|v| v.is_nan()));
    let rr: Vec<f64> = (0..100).map(|i| 800.0 + 20.0 * ((i as f64) * 0.9).sin()).collect();
    let m = hrv::metrics(&rr);
    assert!(m[2..8].iter().all(|v| v.is_finite()) && m[15].is_finite());
    assert!(m[9].is_nan() && m[10].is_nan() && m[11].is_nan());
}

// ---------------------------------------------------------------- Task 4: spline, FFT, Welch
use crate::{fft, psd, spline};

#[test]
fn spline_matches_scipy() {
    for (name, rr, want) in [("RR_TXT", td::RR_TXT, td::RR_TXT_SPLINE), ("F1Y01", td::F1Y01, td::F1Y01_SPLINE), ("F1O01", td::F1O01, td::F1O01_SPLINE)] {
        let got = psd::resample(rr);
        assert_eq!(got.len(), want.len(), "{name}");
        for (i, (a, b)) in got.iter().zip(want).enumerate() {
            assert!(close(*a, *b, 1e-9), "{name}[{i}]: {a} vs {b}");
        }
    }
    // A cubic is reproduced exactly by a not-a-knot spline.
    let x = [0.0, 1.0, 2.5, 3.0, 4.5, 6.0];
    let f = |t: f64| 1.0 + t - 0.5 * t * t + 0.1 * t * t * t;
    let y: Vec<f64> = x.iter().map(|&t| f(t)).collect();
    let xs = [0.3, 1.7, 2.9, 5.5];
    for (a, &t) in spline::not_a_knot(&x, &y, &xs).iter().zip(&xs) {
        assert!((a - f(t)).abs() < 1e-12, "{a} {}", f(t));
    }
}

#[test]
fn fft_matches_dft() {
    for n in [1usize, 2, 5, 64, 1280, 1081] {
        let x: Vec<f64> = (0..n).map(|i| ((i * 7919) % 113) as f64 / 17.0 - 3.0).collect();
        let (mut re, mut im) = (x.clone(), vec![0.0; n]);
        fft::fft(&mut re, &mut im);
        let mut scale = 0.0f64;
        let mut want = Vec::new();
        for k in 0..n {
            let (mut a, mut b) = (0.0, 0.0);
            for (j, v) in x.iter().enumerate() {
                let th = -2.0 * std::f64::consts::PI * ((k * j) % n) as f64 / n as f64;
                a += v * th.cos();
                b += v * th.sin();
            }
            scale = scale.max(a.hypot(b));
            want.push((a, b));
        }
        for k in 0..n {
            assert!((re[k] - want[k].0).abs() <= 1e-9 * scale && (im[k] - want[k].1).abs() <= 1e-9 * scale, "n={n} k={k}");
        }
    }
}

#[test]
fn psd_matches_systole() {
    for (name, rr, f, p) in [
        ("RR_TXT", td::RR_TXT, td::RR_TXT_PSD_FREQ, td::RR_TXT_PSD_POWER),
        ("F1Y01", td::F1Y01, td::F1Y01_PSD_FREQ, td::F1Y01_PSD_POWER),
        ("F1O01", td::F1O01, td::F1O01_PSD_FREQ, td::F1O01_PSD_POWER),
    ] {
        let (gf, gp) = psd::rr_psd(rr);
        assert_eq!(gf.len(), f.len(), "{name}");
        assert_eq!(gf, f, "{name} freq");
        let top = p.iter().cloned().fold(0.0, f64::max);
        for i in 0..p.len() {
            assert!((gp[i] - p[i]).abs() <= 1e-8 * top, "{name} bin {i}: {} vs {}", gp[i], p[i]);
        }
    }
}

#[test]
fn bands_match_systole() {
    for (name, rr, m) in CASES {
        let g = hrv::metrics(rr);
        for i in [8usize, 9, 10, 11] {
            assert!(close(g[i], m[i], 1e-6), "{name} [{i}]: {} vs {}", g[i], m[i]);
        }
        for i in [12usize, 13, 14] {
            assert_eq!(g[i], m[i], "{name} peak [{i}]");
        }
    }
}

#[test]
fn recompute_is_fast() {
    let t = std::time::Instant::now();
    let mut s = 0.0;
    for _ in 0..1000 {
        s += hrv::metrics(td::F1Y01)[10];
    }
    assert!(s.is_finite());
    assert!(t.elapsed().as_secs_f64() < 1.0, "{:?}", t.elapsed());
}

// ---------------------------------------------------------------- Task 5: artefacts
use crate::artefacts;

const ART: &[(&str, &[f64], &[u8], &[f64], &[u32])] = &[
    ("RR_TXT", td::RR_TXT, td::RR_TXT_FLAGS, td::RR_TXT_CORR, td::RR_TXT_CORR_COUNTS),
    ("F1Y01", td::F1Y01, td::F1Y01_FLAGS, td::F1Y01_CORR, td::F1Y01_CORR_COUNTS),
    ("F1O01", td::F1O01, td::F1O01_FLAGS, td::F1O01_CORR, td::F1O01_CORR_COUNTS),
    ("NSR_CLEAN", td::NSR_CLEAN, td::NSR_CLEAN_FLAGS, td::NSR_CLEAN_CORR, td::NSR_CLEAN_CORR_COUNTS),
    ("NSR_V", td::NSR_V, td::NSR_V_FLAGS, td::NSR_V_CORR, td::NSR_V_CORR_COUNTS),
    ("F1Y01_INJ", td::F1Y01_INJ, td::F1Y01_INJ_FLAGS, td::F1Y01_INJ_CORR, td::F1Y01_INJ_CORR_COUNTS),
    ("F1O01_INJ", td::F1O01_INJ, td::F1O01_INJ_FLAGS, td::F1O01_INJ_CORR, td::F1O01_INJ_CORR_COUNTS),
];

#[test]
fn flags_match_systole() {
    for (name, rr, flags, _, _) in ART {
        assert_eq!(artefacts::rr_artefacts(rr), flags.to_vec(), "{name}");
    }
}

#[test]
fn correction_matches_systole() {
    for (name, rr, _, corr, counts) in ART {
        let (c, n) = artefacts::correct_rr(rr);
        assert_eq!(n.to_vec(), counts.to_vec(), "{name} counts");
        assert_eq!(c.len(), corr.len(), "{name} length");
        for (i, (a, b)) in c.iter().zip(corr.iter()).enumerate() {
            assert!((a - b).abs() <= 1e-9 * b.abs(), "{name}[{i}]: {a} vs {b}");
        }
    }
}

#[test]
fn inject_matches_spike() {
    for (rr, want) in [(td::F1Y01, td::F1Y01_INJ), (td::F1O01, td::F1O01_INJ)] {
        let (a, b, c) = artefacts::default_inject_positions(rr.len());
        assert_eq!((a, b, c), (50, 150, 250));
        assert_eq!(artefacts::inject(rr, a, b, c), want.to_vec());
    }
    assert_eq!(artefacts::default_inject_positions(245), (40, 122, 204));
}

fn r2(x: f64) -> f64 {
    (x * 100.0).round() / 100.0
}

#[test]
fn story_numbers() {
    let story = |rr: &[f64]| {
        let (a, b, c) = artefacts::default_inject_positions(rr.len());
        let inj = artefacts::inject(rr, a, b, c);
        let corr = artefacts::correct_rr(&inj).0;
        (hrv::metrics(rr), hrv::metrics(&inj), hrv::metrics(&corr))
    };
    let (raw, inj, corr) = story(td::F1O01);
    assert_eq!((r2(raw[4]), r2(inj[4]), r2(corr[4])), (15.57, 98.42, 14.33));
    let (raw, inj, corr) = story(td::F1Y01);
    assert_eq!((r2(raw[4]), r2(inj[4]), r2(corr[4])), (96.11, 131.47, 79.21));
    assert_eq!((raw[14], inj[14], corr[14]), (0.316406, 0.3125, 0.164062));
    let clean = artefacts::correct_rr(td::F1Y01).0;
    assert_eq!(clean.len(), 356);
    assert_eq!(r2(hrv::metrics(&clean)[4]), 77.39);
}

// ---------------------------------------------------------------- Task 6: detector
use crate::{detect, filter};

fn demo_ecg_samples(name: &str) -> Vec<f64> {
    match parse(&demo(name)) {
        Ok(Parsed::Ecg { samples, .. }) => samples,
        _ => panic!("{name}"),
    }
}

#[test]
fn sos_matches_scipy() {
    for (fs, want) in [(128.0, td::SOS_128), (250.0, td::SOS_250), (360.0, td::SOS_360), (500.0, td::SOS_500), (1000.0, td::SOS_1000)] {
        let got = filter::butter_bandpass_sos(5.0, 30.0, fs);
        for s in 0..2 {
            for k in 0..6 {
                assert!((got[s][k] - want[s][k]).abs() < 1e-12, "fs {fs} [{s}][{k}]: {} vs {}", got[s][k], want[s][k]);
            }
        }
    }
}

#[test]
fn filtfilt_matches_scipy() {
    let x = demo_ecg_samples("f1o01.csv");
    let y = filter::sosfiltfilt(&filter::butter_bandpass_sos(5.0, 30.0, 250.0), &x[..5000]);
    assert_eq!(y.len(), 5000);
    for (i, (a, b)) in y.iter().zip(td::FILTFILT_F1O01_5000).enumerate() {
        assert!((a - b).abs() < 1e-9, "[{i}] {a} vs {b}");
    }
}

#[test]
fn detect_matches_sleepecg() {
    for (name, want, n) in [("f1y01.csv", td::F1Y01_DETECT, 355), ("f1o01.csv", td::F1O01_DETECT, 289)] {
        let got = detect::detect(&demo_ecg_samples(name), 250.0);
        assert_eq!(got.len(), n, "{name}");
        assert_eq!(got, want.to_vec(), "{name}");
    }
}

#[test]
fn detect_vs_annotations() {
    for (name, ann) in [("f1y01.csv", td::F1Y01_ANN_BEATS), ("f1o01.csv", td::F1O01_ANN_BEATS)] {
        let det = detect::detect(&demo_ecg_samples(name), 250.0);
        let near = |a: u32, set: &[u32]| set.iter().any(|&b| (a as i64 - b as i64).abs() <= 12);
        assert!(ann.iter().all(|&a| near(a, &det)), "{name} sensitivity");
        assert!(det.iter().all(|&d| near(d, ann)), "{name} PPV");
    }
}

#[test]
fn refine_start_of_window() {
    let fs = 250.0;
    let x: Vec<f64> = (0..2500)
        .map(|i| {
            let k = ((i as f64 - 3.0) / (0.8 * fs)).round();
            let c = 3.0 + k * 0.8 * fs;
            (-((i as f64 - c) / 3.0).powi(2)).exp()
        })
        .collect();
    let beats = [5u32, 205, 405];
    let r = detect::refine(&x, &beats, (0.1 * fs) as usize);
    assert_eq!(r, vec![3, 203, 403]);
    // A beat 2 samples from the end must not panic either.
    assert_eq!(detect::refine(&x, &[2498], 25).len(), 1);
    let ecg = demo_ecg_samples("f1y01.csv");
    let r = detect::refine(&ecg, &detect::detect(&ecg, fs), 25);
    assert_eq!(r, td::F1Y01_REFINED.to_vec());
    assert_eq!(detect::snap(&x, 7, 25), 3);
}

#[test]
fn detected_rmssd() {
    for (name, want, spike) in [("f1o01.csv", td::F1O01_REFINED_RMSSD, 15.70), ("f1y01.csv", td::F1Y01_REFINED_RMSSD, 96.39)] {
        let ecg = demo_ecg_samples(name);
        let r = detect::refine(&ecg, &detect::detect(&ecg, 250.0), 25);
        let rr: Vec<f64> = r.windows(2).map(|w| (w[1] - w[0]) as f64 / 250.0 * 1000.0).collect();
        let got = hrv::time_domain(&rr)[2];
        assert!((got - want).abs() < 1e-9, "{name}: {got} vs {want}");
        assert!((got - spike).abs() < 0.1, "{name}: {got} vs spike {spike}");
    }
}

#[test]
fn detect_is_fast() {
    let ecg = demo_ecg_samples("f1y01.csv");
    let t = std::time::Instant::now();
    let n = detect::detect(&ecg, 250.0).len();
    assert_eq!(n, 355);
    assert!(t.elapsed().as_secs_f64() < 0.02, "{:?}", t.elapsed());
}

// ---------------------------------------------------------------- Task 7: exports
static EXPORTS: std::sync::Mutex<()> = std::sync::Mutex::new(());

fn load(text: &str) -> i32 {
    let p = crate::text_buffer(text.len() as u32);
    unsafe { std::ptr::copy_nonoverlapping(text.as_ptr(), p, text.len()) };
    crate::load_text(text.len() as u32)
}
fn put(beats: &[f64]) {
    let p = crate::input_buffer(beats.len() as u32);
    unsafe { std::ptr::copy_nonoverlapping(beats.as_ptr(), p, beats.len()) };
}
fn read(p: *const f64, n: usize) -> Vec<f64> {
    unsafe { std::slice::from_raw_parts(p, n) }.to_vec()
}

#[test]
fn exports_round_trip() {
    let _g = EXPORTS.lock().unwrap();
    assert_eq!(load(&demo("f1o01.csv")), 2);
    assert_eq!(crate::get_fs(), 250.0);
    assert_eq!(crate::ecg_len(), 75_000);
    assert_eq!(crate::extra_len(), 75_000);
    let n = crate::detect() as usize;
    assert_eq!(n, 289);
    let beats = read(crate::raw_beats(), n);
    let want: Vec<f64> = td::F1O01_REFINED.iter().map(|&i| i as f64 * 4.0).collect();
    assert_eq!(beats, want);
    put(&beats);
    let m = read(crate::analyse(n as u32), 16);
    assert!((m[4] - td::F1O01_REFINED_RMSSD).abs() < 1e-9);
    assert_eq!(crate::rr_len() as usize, n - 1);
    assert!(crate::psd_len() > 0);
    // RR file path.
    assert_eq!(load(&demo("rr.txt")), 1);
    let n = crate::detect() as usize;
    assert_eq!(n, 246);
    let b = read(crate::raw_beats(), n);
    put(&b);
    let m = read(crate::analyse(n as u32), 16);
    for i in 0..16 {
        assert!(close(m[i], td::RR_TXT_METRICS[i], 1e-6), "[{i}] {} {}", m[i], td::RR_TXT_METRICS[i]);
    }
    let flags = unsafe { std::slice::from_raw_parts(crate::flags_ptr(), n - 1) }.to_vec();
    assert_eq!(flags, td::RR_TXT_FLAGS.to_vec());
    // Auto-correction and injection on beats.
    put(&b);
    let k = crate::auto_correct(n as u32) as usize;
    let cb = read(crate::beats_out(), k);
    let crr: Vec<f64> = cb.windows(2).map(|w| w[1] - w[0]).collect();
    for (a, w) in crr.iter().zip(td::RR_TXT_CORR) {
        assert!((a - w).abs() < 1e-9);
    }
    let counts = unsafe { std::slice::from_raw_parts(crate::counts_ptr(), 5) }.to_vec();
    assert_eq!(counts, td::RR_TXT_CORR_COUNTS.to_vec());
    // Errors carry a message.
    assert_eq!(load("1\n2\n"), 0);
    let msg = unsafe { std::str::from_utf8(std::slice::from_raw_parts(crate::message_ptr(), crate::message_len() as usize)) }.unwrap();
    assert!(msg.contains("fewer than 10"), "{msg}");
    // Snap to the R peak.
    assert_eq!(load(&demo("f1o01.csv")), 2);
    let t = td::F1O01_REFINED[10] as f64 * 4.0;
    assert_eq!(crate::snap(t + 40.0), t);
}

#[test]
fn edits_equal_fresh() {
    let _g = EXPORTS.lock().unwrap();
    let mut seed = 0x9e3779b97f4a7c15u64;
    let mut rnd = |m: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % m as u64) as usize
    };
    let base: Vec<f64> = {
        let mut t = 0.0;
        let mut v = vec![0.0];
        for r in td::F1Y01 {
            t += r;
            v.push(t);
        }
        v
    };
    let mut history = vec![base.clone()];
    let mut cur = base;
    for step in 0..50 {
        if step % 7 == 6 && history.len() > 1 {
            history.pop();
            cur = history.last().unwrap().clone();
        } else if rnd(2) == 0 && cur.len() > 20 {
            let i = 1 + rnd(cur.len() - 2);
            cur.remove(i);
            history.push(cur.clone());
        } else {
            let i = rnd(cur.len() - 1);
            let t = (cur[i] + cur[i + 1]) / 2.0 + 37.0;
            cur.insert(i + 1, t);
            history.push(cur.clone());
        }
        put(&cur);
        let got = read(crate::analyse(cur.len() as u32), 16);
        let rr: Vec<f64> = cur.windows(2).map(|w| w[1] - w[0]).collect();
        let fresh = hrv::metrics(&rr);
        for i in 0..16 {
            assert!(got[i].to_bits() == fresh[i].to_bits(), "step {step} [{i}]: {} vs {}", got[i], fresh[i]);
        }
    }
}

/// THIRD-PARTY-NOTICES ships with this code (and as NOTICE.txt next to pulse.wasm on the site), so it must carry the licence texts the
/// binary needs: BSD-3-Clause clause 2 (sleepecg's notice, conditions and disclaimer) and the
/// Apache-2.0 text (section 4(a), for systole).
#[test]
fn notice_carries_full_licence_texts() {
    let squash = |s: &str| s.split_whitespace().collect::<Vec<_>>().join(" ");
    let notice = squash(include_str!("../THIRD-PARTY-NOTICES"));
    let detect = include_str!("detect.rs");
    let bsd: String = detect
        .lines()
        .filter_map(|l| l.strip_prefix("//!"))
        .skip_while(|l| !l.contains("BSD 3-Clause License"))
        .take_while(|l| !l.contains("Changes from the original"))
        .collect::<Vec<_>>()
        .join("\n");
    assert!(bsd.contains("DAMAGE."), "BSD header not found in detect.rs");
    assert!(notice.contains(&squash(&bsd)), "NOTICE.txt lacks sleepecg's full BSD-3-Clause text");
    for part in [
        "TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION",
        "2. Grant of Copyright License.",
        "4. Redistribution.",
        "7. Disclaimer of Warranty.",
        "8. Limitation of Liability.",
        "END OF TERMS AND CONDITIONS",
    ] {
        assert!(notice.contains(part), "NOTICE.txt lacks the Apache-2.0 text ({part})");
    }
}
