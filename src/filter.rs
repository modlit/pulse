//! Order-2 Butterworth band-pass in second-order sections and zero-phase filtering, matching
//! `scipy.signal.butter(2, (lo, hi), "bandpass", output="sos", fs=fs)` and
//! `scipy.signal.sosfiltfilt` (odd padding, `sosfilt_zi` initial conditions).
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug)]
struct C(f64, f64);
impl C {
    fn add(self, o: C) -> C { C(self.0 + o.0, self.1 + o.1) }
    fn sub(self, o: C) -> C { C(self.0 - o.0, self.1 - o.1) }
    fn mul(self, o: C) -> C { C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) }
    fn div(self, o: C) -> C {
        let d = o.0 * o.0 + o.1 * o.1;
        C((self.0 * o.0 + self.1 * o.1) / d, (self.1 * o.0 - self.0 * o.1) / d)
    }
    fn scale(self, s: f64) -> C { C(self.0 * s, self.1 * s) }
    fn abs(self) -> f64 { self.0.hypot(self.1) }
    fn sqrt(self) -> C {
        // Principal square root, as numpy computes it.
        let r = self.abs();
        if r == 0.0 {
            return C(0.0, 0.0);
        }
        let re = ((r + self.0.abs()) / 2.0).sqrt();
        if self.0 >= 0.0 {
            C(re, self.1 / (2.0 * re))
        } else {
            C(self.1.abs() / (2.0 * re), if self.1 < 0.0 { -re } else { re })
        }
    }
}

/// Second-order sections `[b0, b1, b2, a0, a1, a2]` of an order-2 Butterworth band-pass.
pub fn butter_bandpass_sos(lo: f64, hi: f64, fs: f64) -> [[f64; 6]; 2] {
    // Pre-warp the normalised edges (scipy uses fs = 2 internally).
    let w = [2.0 * lo / fs, 2.0 * hi / fs].map(|v| 4.0 * (PI * v / 2.0).tan());
    let bw = w[1] - w[0];
    let wo = (w[0] * w[1]).sqrt();
    // Analogue order-2 prototype poles: -exp(i pi m / 4), m = -1, 1.
    let proto = [-1.0f64, 1.0].map(|m| {
        let a = PI * m / 4.0;
        C(-a.cos(), -a.sin())
    });
    let plp = proto.map(|p| p.scale(bw / 2.0));
    let wo2 = C(wo * wo, 0.0);
    let mut pbp = Vec::new();
    for p in plp {
        pbp.push(p.add(p.mul(p).sub(wo2).sqrt()));
    }
    for p in plp {
        pbp.push(p.sub(p.mul(p).sub(wo2).sqrt()));
    }
    // Bilinear transform with fs = 2.
    let fs2 = C(4.0, 0.0);
    let pz: Vec<C> = pbp.iter().map(|&p| fs2.add(p).div(fs2.sub(p))).collect();
    let mut den = C(1.0, 0.0);
    for &p in &pbp {
        den = den.mul(fs2.sub(p));
    }
    let k = bw * bw * C(16.0, 0.0).div(den).0;
    // zpk2sos, 'nearest' pairing: the pole pair nearest the unit circle goes last, with the
    // zeros (from {1, 1, -1, -1}) nearest to it.
    let mut ups: Vec<C> = pz.into_iter().filter(|p| p.1 > 0.0).collect();
    assert_eq!(ups.len(), 2);
    let worst = if (1.0 - ups[0].abs()).abs() <= (1.0 - ups[1].abs()).abs() { 0 } else { 1 };
    let p_last = ups.remove(worst);
    let p_first = ups[0];
    let near = if (C(1.0, 0.0).sub(p_last)).abs() <= (C(-1.0, 0.0).sub(p_last)).abs() { 1.0 } else { -1.0 };
    let sec = |p: C, z: f64| -> [f64; 6] { [1.0, -(z + z), z * z, 1.0, -(p.0 + p.0), p.0 * p.0 + p.1 * p.1] };
    let mut first = sec(p_first, -near);
    let last = sec(p_last, near);
    for v in first.iter_mut().take(3) {
        *v *= k;
    }
    [first, last]
}

fn sosfilt(sos: &[[f64; 6]], x: &[f64], zi: &mut [[f64; 2]]) -> Vec<f64> {
    let mut y = Vec::with_capacity(x.len());
    for &xv in x {
        let mut cur = xv;
        for (s, z) in sos.iter().zip(zi.iter_mut()) {
            let new = s[0] * cur + z[0];
            z[0] = s[1] * cur - s[4] * new + z[1];
            z[1] = s[2] * cur - s[5] * new;
            cur = new;
        }
        y.push(cur);
    }
    y
}

fn sosfilt_zi(sos: &[[f64; 6]]) -> Vec<[f64; 2]> {
    let mut scale = 1.0;
    sos.iter()
        .map(|s| {
            let (b, a) = (&s[..3], &s[3..]);
            let (sb, sa) = (b[0] + b[1] + b[2], a[0] + a[1] + a[2]);
            let yinf = sb / sa;
            let v: Vec<f64> = (0..3).map(|i| b[i] - yinf * a[i]).collect();
            let zi = [scale * (v[2] + v[1]), scale * v[2]];
            scale *= sb / sa;
            zi
        })
        .collect()
}

/// Zero-phase filtering with odd padding of 3 * (2 * sections + 1) samples (fewer for very
/// short signals).
pub fn sosfiltfilt(sos: &[[f64; 6]], x: &[f64]) -> Vec<f64> {
    let n = x.len();
    if n < 2 {
        return x.to_vec();
    }
    let zeros_b = sos.iter().filter(|s| s[2] == 0.0).count();
    let zeros_a = sos.iter().filter(|s| s[5] == 0.0).count();
    let ntaps = 2 * sos.len() + 1 - zeros_b.min(zeros_a);
    let pad = (3 * ntaps).min(n - 1);
    let mut ext = Vec::with_capacity(n + 2 * pad);
    for i in (1..=pad).rev() {
        ext.push(2.0 * x[0] - x[i]);
    }
    ext.extend_from_slice(x);
    for i in 1..=pad {
        ext.push(2.0 * x[n - 1] - x[n - 1 - i]);
    }
    let zi = sosfilt_zi(sos);
    let mut z: Vec<[f64; 2]> = zi.iter().map(|v| [v[0] * ext[0], v[1] * ext[0]]).collect();
    let mut y = sosfilt(sos, &ext, &mut z);
    let y0 = *y.last().unwrap();
    y.reverse();
    let mut z: Vec<[f64; 2]> = zi.iter().map(|v| [v[0] * y0, v[1] * y0]).collect();
    let mut y = sosfilt(sos, &y, &mut z);
    y.reverse();
    y[pad..pad + n].to_vec()
}
