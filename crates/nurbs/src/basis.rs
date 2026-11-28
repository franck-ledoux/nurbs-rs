//! The B-spline basis: which span a parameter is in, the functions that do
//! not vanish there, and their derivatives (Piegl and Tiller, A2.1–A2.3).
//!
//! Throughout, `n` is the index of the last control point — one less than
//! how many there are — and `p` the degree, as in the book.

/// The span `u` is in: the `i` with `knots[i] <= u < knots[i + 1]`, among
/// the ones that are not empty, with the end of the domain counted in the
/// last span.
pub fn find_span(n: usize, p: usize, u: f64, knots: &[f64]) -> usize {
    if u >= knots[n + 1] {
        // The last span that is not empty.
        let mut i = n;
        while i > p && knots[i] >= knots[n + 1] {
            i -= 1;
        }
        return i;
    }
    if u <= knots[p] {
        let mut i = p;
        while i < n && knots[i + 1] <= knots[p] {
            i += 1;
        }
        return i;
    }
    let (mut low, mut high) = (p, n + 1);
    let mut mid = (low + high) / 2;
    while u < knots[mid] || u >= knots[mid + 1] {
        if u < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
    }
    mid
}

/// The `p + 1` basis functions that do not vanish at `u` in span `i`:
/// `N[i - p] … N[i]`.
pub fn basis_funs(i: usize, u: f64, p: usize, knots: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; p + 1];
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    out[0] = 1.0;
    for j in 1..=p {
        left[j] = u - knots[i + 1 - j];
        right[j] = knots[i + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            let temp = out[r] / (right[r + 1] + left[j - r]);
            out[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        out[j] = saved;
    }
    out
}

/// The same functions and their derivatives up to order `d`: `out[k][j]` is
/// the `k`-th derivative of `N[i - p + j]` at `u`. Derivatives past the
/// degree are nought.
pub fn ders_basis_funs(i: usize, u: f64, p: usize, d: usize, knots: &[f64]) -> Vec<Vec<f64>> {
    let mut ndu = vec![vec![0.0; p + 1]; p + 1];
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    ndu[0][0] = 1.0;
    for j in 1..=p {
        left[j] = u - knots[i + 1 - j];
        right[j] = knots[i + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            // The lower triangle holds the knot differences.
            ndu[j][r] = right[r + 1] + left[j - r];
            let temp = ndu[r][j - 1] / ndu[j][r];
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }
    let mut out = vec![vec![0.0; p + 1]; d + 1];
    for j in 0..=p {
        out[0][j] = ndu[j][p];
    }
    let top = d.min(p);
    let mut a = vec![vec![0.0; p + 1]; 2];
    for r in 0..=p {
        let (mut s1, mut s2) = (0usize, 1usize);
        a[0][0] = 1.0;
        for k in 1..=top {
            let mut dk = 0.0;
            let rk = r as isize - k as isize;
            let pk = p - k;
            if r >= k {
                a[s2][0] = a[s1][0] / ndu[pk + 1][rk as usize];
                dk = a[s2][0] * ndu[rk as usize][pk];
            }
            let j1 = if rk >= -1 { 1 } else { (-rk) as usize };
            let j2 = if r as isize - 1 <= pk as isize {
                k - 1
            } else {
                p - r
            };
            for j in j1..=j2 {
                let at = (rk + j as isize) as usize;
                a[s2][j] = (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][at];
                dk += a[s2][j] * ndu[at][pk];
            }
            if r <= pk {
                a[s2][k] = -a[s1][k - 1] / ndu[pk + 1][r];
                dk += a[s2][k] * ndu[r][pk];
            }
            out[k][r] = dk;
            std::mem::swap(&mut s1, &mut s2);
        }
    }
    let mut factor = p as f64;
    for (k, row) in out.iter_mut().enumerate().skip(1).take(top) {
        for x in row.iter_mut() {
            *x *= factor;
        }
        factor *= (p - k) as f64;
    }
    out
}

/// Every basis function at `u`, not only the ones that do not vanish:
/// `n + 1` values, which add up to one.
pub fn all_basis(n: usize, p: usize, u: f64, knots: &[f64]) -> Vec<f64> {
    let span = find_span(n, p, u, knots);
    let local = basis_funs(span, u, p, knots);
    let mut out = vec![0.0; n + 1];
    for (j, x) in local.into_iter().enumerate() {
        out[span - p + j] = x;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_basis_is_a_partition_of_unity_and_its_derivatives_match_differences() {
        let knots = [0.0, 0.0, 0.0, 0.0, 0.3, 0.5, 0.5, 0.8, 1.0, 1.0, 1.0, 1.0];
        let (n, p) = (7, 3);
        for k in 0..=100 {
            let u = k as f64 / 100.0;
            let all = all_basis(n, p, u, &knots);
            let sum: f64 = all.iter().sum();
            assert!((sum - 1.0).abs() < 1e-14, "{u}: {sum}");
            assert!(all.iter().all(|x| *x >= -1e-15));
        }
        // Derivatives against central differences, inside spans.
        for u in [0.1, 0.42, 0.65, 0.9] {
            let i = find_span(n, p, u, &knots);
            let d = ders_basis_funs(i, u, p, 2, &knots);
            let h = 1e-5;
            let (up, down) = (
                basis_funs(i, u + h, p, &knots),
                basis_funs(i, u - h, p, &knots),
            );
            for j in 0..=p {
                let first = (up[j] - down[j]) / (2.0 * h);
                let second = (up[j] - 2.0 * d[0][j] + down[j]) / (h * h);
                assert!((d[1][j] - first).abs() < 1e-6, "{u} {j}");
                assert!((d[2][j] - second).abs() < 1e-3, "{u} {j}");
            }
        }
        assert_eq!(find_span(n, p, 1.0, &knots), 7);
        assert_eq!(find_span(n, p, 0.5, &knots), 6);
    }
}
