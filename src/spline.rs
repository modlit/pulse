//! Not-a-knot cubic spline interpolation, the spline `scipy.interpolate.interp1d(kind="cubic")`
//! builds (via `make_interp_spline(k=3)`), solved here in second-derivative form.

/// Interpolates `(x, y)` (x strictly increasing) at `xs`. Points outside `[x0, xn]` are
/// extrapolated from the end pieces. Needs n >= 3; n == 3 gives the interpolating parabola,
/// as scipy does.
pub fn not_a_knot(x: &[f64], y: &[f64], xs: &[f64]) -> Vec<f64> {
    let n = x.len();
    assert!(n >= 3 && y.len() == n, "spline needs at least 3 points");
    let h: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let s: Vec<f64> = (0..n - 1).map(|i| (y[i + 1] - y[i]) / h[i]).collect();
    let mut m = vec![0.0; n];
    if n == 3 {
        // Parabola through three points: constant second derivative.
        let c = 2.0 * (s[1] - s[0]) / (h[0] + h[1]);
        m = vec![c; 3];
    } else {
        // Unknowns M1..M(n-2) after eliminating M0 and M(n-1) with the not-a-knot conditions
        //   h1 M0 - (h0 + h1) M1 + h0 M2 = 0  and the mirror at the end.
        let k = n - 2;
        let (mut a, mut b, mut c, mut r) = (vec![0.0; k], vec![0.0; k], vec![0.0; k], vec![0.0; k]);
        for j in 0..k {
            let i = j + 1;
            a[j] = h[i - 1];
            b[j] = 2.0 * (h[i - 1] + h[i]);
            c[j] = h[i];
            r[j] = 6.0 * (s[i] - s[i - 1]);
        }
        let (h0, h1) = (h[0], h[1]);
        b[0] += h0 * (h0 + h1) / h1;
        c[0] -= h0 * h0 / h1;
        let (hp, hl) = (h[n - 3], h[n - 2]);
        b[k - 1] += hl * (hp + hl) / hp;
        a[k - 1] -= hl * hl / hp;
        if k == 1 {
            return cubic4(x, y, xs);
        }
        // Thomas algorithm.
        for j in 1..k {
            let w = a[j] / b[j - 1];
            b[j] -= w * c[j - 1];
            r[j] -= w * r[j - 1];
        }
        let mut sol = vec![0.0; k];
        sol[k - 1] = r[k - 1] / b[k - 1];
        for j in (0..k - 1).rev() {
            sol[j] = (r[j] - c[j] * sol[j + 1]) / b[j];
        }
        m[1..=k].copy_from_slice(&sol);
        m[0] = ((h0 + h1) * m[1] - h0 * m[2]) / h1;
        m[n - 1] = ((hp + hl) * m[n - 2] - hl * m[n - 3]) / hp;
    }
    let mut out = Vec::with_capacity(xs.len());
    let mut i = 0usize;
    for &t in xs {
        // Interval with x[i] <= t < x[i+1], clamped to the end pieces; xs is usually sorted.
        if i >= n - 1 || t < x[i] {
            i = x.partition_point(|v| *v <= t).saturating_sub(1);
        }
        while i + 2 < n && t >= x[i + 1] {
            i += 1;
        }
        let i = i.min(n - 2);
        let hi = h[i];
        let (u, v) = (x[i + 1] - t, t - x[i]);
        out.push(m[i] * u * u * u / (6.0 * hi) + m[i + 1] * v * v * v / (6.0 * hi) + (y[i] / hi - m[i] * hi / 6.0) * u + (y[i + 1] / hi - m[i + 1] * hi / 6.0) * v);
    }
    out
}

/// Four points: the not-a-knot spline is the single interpolating cubic (Newton form).
fn cubic4(x: &[f64], y: &[f64], xs: &[f64]) -> Vec<f64> {
    let d1: Vec<f64> = (0..3).map(|i| (y[i + 1] - y[i]) / (x[i + 1] - x[i])).collect();
    let d2: Vec<f64> = (0..2).map(|i| (d1[i + 1] - d1[i]) / (x[i + 2] - x[i])).collect();
    let d3 = (d2[1] - d2[0]) / (x[3] - x[0]);
    xs.iter().map(|&t| y[0] + (t - x[0]) * (d1[0] + (t - x[1]) * (d2[0] + (t - x[2]) * d3))).collect()
}
