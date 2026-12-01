//! RR-interval and ECG file parsers.
//!
//! Accepts one RR value per line, comma lists, and delimited tables with or without a header
//! (Polar, Elite HRV, Kubios-style exports, systole's indexed CSV), plus single-lead ECG tables.
//! `#` lines are comments; `# fs=N` sets the ECG sampling rate.

pub enum Parsed {
    Rr { rr_ms: Vec<f64>, note: Option<String> },
    Ecg { samples: Vec<f64>, fs: Option<f64>, extra: Option<Vec<f64>> },
}

pub const NO_COLUMN: &str = "no numeric column found";
pub const BPM: &str = "looks like heart rate in bpm, not RR intervals";
pub const TOO_FEW: &str = "fewer than 10 intervals";

fn num(s: &str) -> Option<f64> {
    let s = s.trim().trim_matches('"');
    if s.is_empty() {
        return None;
    }
    s.parse::<f64>().ok()
}

pub fn median(v: &[f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = s.len();
    if n % 2 == 1 { s[n / 2] } else { 0.5 * (s[n / 2 - 1] + s[n / 2]) }
}

/// The value after `fs=` (or `fs:`) in a comment line.
fn fs_hint(line: &str) -> Option<f64> {
    let l = line.to_ascii_lowercase();
    let i = l.find("fs")?;
    let rest = l[i + 2..].trim_start().strip_prefix(['=', ':'])?.trim_start();
    let end = rest.find(|c: char| !(c.is_ascii_digit() || c == '.')).unwrap_or(rest.len());
    rest[..end].parse::<f64>().ok().filter(|v| *v > 0.0)
}

fn split<'a>(line: &'a str, delim: Option<char>) -> Vec<&'a str> {
    match delim {
        Some(d) => line.split(d).map(|f| f.trim()).collect(),
        None => line.split_whitespace().collect(),
    }
}

pub fn parse(text: &str) -> Result<Parsed, String> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut fs = None;
    let mut lines: Vec<&str> = Vec::new();
    for raw in text.lines() {
        let l = raw.trim();
        if l.starts_with('#') {
            if let Some(v) = fs_hint(l) {
                fs = Some(v);
            }
        } else {
            lines.push(l);
        }
    }
    while lines.last().is_some_and(|l| l.is_empty()) {
        lines.pop();
    }
    while lines.first().is_some_and(|l| l.is_empty()) {
        lines.remove(0);
    }
    if lines.is_empty() {
        return Err(NO_COLUMN.into());
    }
    let first = lines[0];
    let delim = [',', ';', '\t'].into_iter().find(|d| first.contains(*d));
    let head = split(first, delim);
    let is_header = head.iter().any(|f| !f.is_empty() && num(f).is_none());
    let names: Vec<String> = if is_header { head.iter().map(|f| f.trim_matches('"').to_ascii_lowercase()).collect() } else { Vec::new() };
    let body = if is_header { &lines[1..] } else { &lines[..] };

    // A single row of many values (a comma list) is one column.
    if !is_header && body.len() == 1 {
        let vals: Vec<&str> = split(body[0], delim).into_iter().filter(|f| !f.is_empty()).collect();
        if vals.len() > 1 {
            let col: Vec<Option<f64>> = vals.iter().map(|f| num(f)).collect();
            return rr_from(&col, false);
        }
    }

    let rows: Vec<Vec<&str>> = body.iter().map(|l| if l.is_empty() { Vec::new() } else { split(l, delim) }).collect();
    let ncol = names.len().max(rows.iter().map(|r| r.len()).max().unwrap_or(0));
    let column = |j: usize| -> Vec<Option<f64>> { rows.iter().map(|r| r.get(j).and_then(|f| num(f))).collect() };
    let numeric = |c: &[Option<f64>]| c.iter().filter(|v| v.is_some_and(|x| x.is_finite())).count() * 2 >= c.len().max(1) && c.iter().any(|v| v.is_some());
    let find = |pred: &dyn Fn(&str) -> bool| (0..names.len()).find(|&j| pred(&names[j]) && numeric(&column(j)));

    let ecg_col = find(&|n| n.contains("ecg"));
    let rr_col = find(&|n| n.contains("rr") || n.contains("ibi") || n.contains("interval") || n == "nn");
    let time_col = find(&|n| n.starts_with("time") || n == "t" || n.starts_with("t_") || n.starts_with("t ("));
    let bpm_col = find(&|n| n.contains("bpm") || n == "hr" || n.starts_with("hr ") || n.starts_with("hr_") || n.contains("heart rate"));
    let resp_col = find(&|n| n.contains("resp"));

    let fs_from_time = |fs: Option<f64>| -> Option<f64> {
        if fs.is_some() {
            return fs;
        }
        let j = time_col?;
        let t: Vec<f64> = column(j).into_iter().flatten().collect();
        let dt: Vec<f64> = t.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 0.0).collect();
        let m = median(&dt);
        if !(m > 0.0) {
            return None;
        }
        let in_ms = names[j].contains("ms") || m > 0.5;
        Some(if in_ms { 1000.0 / m } else { 1.0 / m })
    };

    if let Some(j) = ecg_col {
        return ecg_from(&column(j), resp_col.map(column), fs_from_time(fs));
    }
    if let Some(j) = rr_col {
        return rr_from(&column(j), true);
    }
    if bpm_col.is_some() {
        return Err(BPM.into());
    }
    let pick = (0..ncol).rev().find(|&j| Some(j) != time_col && numeric(&column(j)));
    let Some(j) = pick else { return Err(NO_COLUMN.into()) };
    let col = column(j);
    let vals: Vec<f64> = col.iter().flatten().copied().filter(|v| v.is_finite()).collect();
    let med = median(&vals);
    // Long, sub-10 columns are an ECG unless every value is a plausible RR interval in seconds.
    let rr_seconds_like = vals.iter().filter(|v| (0.2..=3.0).contains(*v)).count() as f64 >= 0.99 * vals.len() as f64;
    if vals.len() > 2000 && med.abs() < 10.0 && !rr_seconds_like {
        return ecg_from(&col, None, fs_from_time(fs));
    }
    if (30.0..=220.0).contains(&med) {
        return Err(BPM.into());
    }
    rr_from(&col, false)
}

fn ecg_from(col: &[Option<f64>], extra: Option<Vec<Option<f64>>>, fs: Option<f64>) -> Result<Parsed, String> {
    let keep: Vec<usize> = (0..col.len()).filter(|&i| col[i].is_some_and(|v| v.is_finite())).collect();
    if keep.len() < 2 {
        return Err(NO_COLUMN.into());
    }
    let samples = keep.iter().map(|&i| col[i].unwrap()).collect();
    let extra = extra.map(|e| keep.iter().map(|&i| e.get(i).copied().flatten().unwrap_or(f64::NAN)).collect());
    Ok(Parsed::Ecg { samples, fs, extra })
}

fn rr_from(col: &[Option<f64>], _named: bool) -> Result<Parsed, String> {
    let mut rr: Vec<f64> = Vec::with_capacity(col.len());
    let mut dropped = 0usize;
    for v in col {
        match v {
            Some(x) if x.is_finite() && *x > 0.0 => rr.push(*x),
            _ => dropped += 1,
        }
    }
    if rr.is_empty() {
        return Err(NO_COLUMN.into());
    }
    let mut notes = Vec::new();
    let med = median(&rr);
    if med < 10.0 {
        rr.iter_mut().for_each(|x| *x *= 1000.0);
        notes.push(format!("values look like seconds (median {med:.3}), converted to ms"));
    }
    if dropped > 0 {
        notes.push(format!("{dropped} rows dropped (blank or not a number)"));
    }
    if rr.len() < 10 {
        return Err(format!("{TOO_FEW} ({} found)", rr.len()));
    }
    Ok(Parsed::Rr { rr_ms: rr, note: if notes.is_empty() { None } else { Some(notes.join("; ")) } })
}
