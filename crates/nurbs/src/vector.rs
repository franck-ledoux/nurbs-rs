//! Points and vectors in space, and in homogeneous coordinates.

pub(crate) type V3 = [f64; 3];
/// A weighted point, `[w x, w y, w z, w]`.
pub(crate) type V4 = [f64; 4];

pub(crate) fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub(crate) fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(crate) fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub(crate) fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

pub(crate) fn unit(a: V3) -> Option<V3> {
    let n = norm(a);
    (n > 1e-300).then(|| scale(a, 1.0 / n))
}

pub(crate) fn weigh(p: V3, w: f64) -> V4 {
    [p[0] * w, p[1] * w, p[2] * w, w]
}

pub(crate) fn unweigh(p: V4) -> V3 {
    [p[0] / p[3], p[1] / p[3], p[2] / p[3]]
}

pub(crate) fn mix4(a: V4, b: V4, t: f64) -> V4 {
    [0, 1, 2, 3].map(|k| (1.0 - t) * a[k] + t * b[k])
}

/// The binomial coefficient, small enough to be exact in a double.
pub(crate) fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let k = k.min(n - k);
    let mut out = 1.0;
    for i in 0..k {
        out = out * (n - i) as f64 / (i + 1) as f64;
    }
    out
}
