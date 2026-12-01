//! In-place complex FFT with no dependencies: iterative radix-2 for powers of two, Bluestein's
//! chirp-z for every other length.
use std::f64::consts::PI;

pub fn fft(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    assert_eq!(im.len(), n);
    if n <= 1 {
        return;
    }
    if n.is_power_of_two() {
        radix2(re, im, false);
    } else {
        bluestein(re, im);
    }
}

fn radix2(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j |= bit;
        if i < j {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        let ang = sign * 2.0 * PI / len as f64;
        for k in 0..half {
            let (wr, wi) = ((ang * k as f64).cos(), (ang * k as f64).sin());
            let mut s = k;
            while s < n {
                let (a, b) = (s, s + half);
                let tr = re[b] * wr - im[b] * wi;
                let ti = re[b] * wi + im[b] * wr;
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
                s += len;
            }
        }
        len <<= 1;
    }
}

fn bluestein(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    let m = (2 * n - 1).next_power_of_two();
    // chirp w_k = exp(-i pi k^2 / n), with k^2 reduced mod 2n for accuracy.
    let (cr, ci): (Vec<f64>, Vec<f64>) = (0..n)
        .map(|k| {
            let a = PI * ((k * k) % (2 * n)) as f64 / n as f64;
            (a.cos(), -a.sin())
        })
        .unzip();
    let (mut ar, mut ai) = (vec![0.0; m], vec![0.0; m]);
    for k in 0..n {
        ar[k] = re[k] * cr[k] - im[k] * ci[k];
        ai[k] = re[k] * ci[k] + im[k] * cr[k];
    }
    let (mut br, mut bi) = (vec![0.0; m], vec![0.0; m]);
    br[0] = cr[0];
    bi[0] = -ci[0];
    for k in 1..n {
        br[k] = cr[k];
        bi[k] = -ci[k];
        br[m - k] = cr[k];
        bi[m - k] = -ci[k];
    }
    radix2(&mut ar, &mut ai, false);
    radix2(&mut br, &mut bi, false);
    for k in 0..m {
        let (x, y) = (ar[k] * br[k] - ai[k] * bi[k], ar[k] * bi[k] + ai[k] * br[k]);
        ar[k] = x;
        ai[k] = y;
    }
    radix2(&mut ar, &mut ai, true);
    let inv = 1.0 / m as f64;
    for k in 0..n {
        let (x, y) = (ar[k] * inv, ai[k] * inv);
        re[k] = x * cr[k] - y * ci[k];
        im[k] = x * ci[k] + y * cr[k];
    }
}
