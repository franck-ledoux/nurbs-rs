//! A rational tensor-product B-spline surface.

use crate::basis::{basis_funs, ders_basis_fixed, ders_basis_funs, find_span, MAX_DEGREE};
use crate::curve::from_weighted;
use crate::vector::{binomial, cross, scale, sub, unit, unweigh, weigh, V3, V4};
use crate::{Curve, NurbsError};

/// A non-uniform rational B-spline surface: a degree and a knot vector in
/// each of `u` and `v`, and a grid of control points with their weights,
/// `points[i][j]` for the `i`-th along `u` and the `j`-th along `v`.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    degree: [usize; 2],
    knots: [Vec<f64>; 2],
    points: Vec<Vec<V3>>,
    weights: Vec<Vec<f64>>,
}

impl Surface {
    /// A surface, checked the way a [`Curve`] is in each direction.
    pub fn new(
        degree: [usize; 2],
        knots: [Vec<f64>; 2],
        points: Vec<Vec<V3>>,
        weights: Vec<Vec<f64>>,
    ) -> Result<Surface, NurbsError> {
        let rows = points.len();
        let cols = points.first().map_or(0, Vec::len);
        if rows == 0 || points.iter().any(|r| r.len() != cols) || weights.len() != rows {
            return Err(NurbsError::KnotCount {
                expected: rows,
                found: weights.len(),
            });
        }
        if weights.iter().any(|r| r.len() != cols) {
            return Err(NurbsError::KnotCount {
                expected: cols,
                found: weights.first().map_or(0, Vec::len),
            });
        }
        // Each direction is a curve's worth of checks: one column and one
        // row, as curves, say whether the degree and knots are right.
        Curve::new(
            degree[0],
            knots[0].clone(),
            points.iter().map(|r| r[0]).collect(),
            weights.iter().map(|r| r[0]).collect(),
        )?;
        Curve::new(
            degree[1],
            knots[1].clone(),
            points[0].clone(),
            weights[0].clone(),
        )?;
        for (i, row) in weights.iter().enumerate() {
            for (j, w) in row.iter().enumerate() {
                if !(w.is_finite() && *w > 0.0) {
                    return Err(NurbsError::Weight(i * cols + j));
                }
            }
        }
        for (i, row) in points.iter().enumerate() {
            for (j, p) in row.iter().enumerate() {
                if !p.iter().all(|x| x.is_finite()) {
                    return Err(NurbsError::Point(i * cols + j));
                }
            }
        }
        Ok(Surface {
            degree,
            knots,
            points,
            weights,
        })
    }

    pub fn degree(&self) -> [usize; 2] {
        self.degree
    }

    pub fn knots(&self) -> [&[f64]; 2] {
        [&self.knots[0], &self.knots[1]]
    }

    pub fn points(&self) -> &[Vec<V3>] {
        &self.points
    }

    pub fn weights(&self) -> &[Vec<f64>] {
        &self.weights
    }

    /// The same surface with control point `(i, j)` moved.
    pub fn with_point(&self, i: usize, j: usize, at: V3) -> Result<Surface, NurbsError> {
        let mut points = self.points.clone();
        *points
            .get_mut(i)
            .and_then(|r| r.get_mut(j))
            .ok_or(NurbsError::Point(i))? = at;
        Surface::new(
            self.degree,
            self.knots.clone(),
            points,
            self.weights.clone(),
        )
    }

    /// The same surface with weight `(i, j)` changed.
    pub fn with_weight(&self, i: usize, j: usize, w: f64) -> Result<Surface, NurbsError> {
        let mut weights = self.weights.clone();
        *weights
            .get_mut(i)
            .and_then(|r| r.get_mut(j))
            .ok_or(NurbsError::Weight(i))? = w;
        Surface::new(
            self.degree,
            self.knots.clone(),
            self.points.clone(),
            weights,
        )
    }

    /// The same surface with other knots along `u` (`direction` 0) or `v`
    /// (1), as many as before.
    pub fn with_knots(&self, direction: usize, knots: Vec<f64>) -> Result<Surface, NurbsError> {
        let mut all = self.knots.clone();
        all[direction.min(1)] = knots;
        Surface::new(self.degree, all, self.points.clone(), self.weights.clone())
    }

    pub(crate) fn counts(&self) -> [usize; 2] {
        [self.points.len(), self.points[0].len()]
    }

    /// Where `u` and `v` run.
    pub fn domain(&self) -> [(f64, f64); 2] {
        let [nu, nv] = self.counts();
        [
            (self.knots[0][self.degree[0]], self.knots[0][nu]),
            (self.knots[1][self.degree[1]], self.knots[1][nv]),
        ]
    }

    fn clamp(&self, u: f64, v: f64) -> (f64, f64) {
        let [(a, b), (c, d)] = self.domain();
        (u.max(a).min(b), v.max(c).min(d))
    }

    /// The point at `(u, v)`, clamped to the domain.
    pub fn eval(&self, u: f64, v: f64) -> V3 {
        let (u, v) = self.clamp(u, v);
        let [p, q] = self.degree;
        let [nu, nv] = self.counts();
        let su = find_span(nu - 1, p, u, &self.knots[0]);
        let sv = find_span(nv - 1, q, v, &self.knots[1]);
        let bu = basis_funs(su, u, p, &self.knots[0]);
        let bv = basis_funs(sv, v, q, &self.knots[1]);
        let mut sum = [0.0; 4];
        for (a, nua) in bu.iter().enumerate() {
            for (b, nvb) in bv.iter().enumerate() {
                let (i, j) = (su - p + a, sv - q + b);
                let w = self.weights[i][j] * nua * nvb;
                for c in 0..3 {
                    sum[c] += self.points[i][j][c] * w;
                }
                sum[3] += w;
            }
        }
        unweigh(sum)
    }

    /// The point and its partial derivatives up to total order `d`:
    /// `out[k][l]` is the derivative `k` times in `u` and `l` in `v`, for
    /// `k + l <= d` (A3.6 for the weighted surface, then A4.4).
    pub fn derivatives(&self, u: f64, v: f64, d: usize) -> Vec<Vec<V3>> {
        if d <= 2 && self.fixed() {
            let f = self.derivatives_fixed(u, v, d);
            return f[..=d].iter().map(|row| row[..=d].to_vec()).collect();
        }
        let (u, v) = self.clamp(u, v);
        let [p, q] = self.degree;
        let [nu, nv] = self.counts();
        let su = find_span(nu - 1, p, u, &self.knots[0]);
        let sv = find_span(nv - 1, q, v, &self.knots[1]);
        let du = ders_basis_funs(su, u, p, d, &self.knots[0]);
        let dv = ders_basis_funs(sv, v, q, d, &self.knots[1]);
        let mut a = vec![vec![[0.0; 4]; d + 1]; d + 1];
        for k in 0..=d {
            for l in 0..=d - k {
                let mut sum = [0.0; 4];
                for (r, nur) in du[k].iter().enumerate() {
                    for (s, nvs) in dv[l].iter().enumerate() {
                        let (i, j) = (su - p + r, sv - q + s);
                        let pw = weigh(self.points[i][j], self.weights[i][j]);
                        let f = nur * nvs;
                        for c in 0..4 {
                            sum[c] += f * pw[c];
                        }
                    }
                }
                a[k][l] = sum;
            }
        }
        let mut out = vec![vec![[0.0; 3]; d + 1]; d + 1];
        for k in 0..=d {
            for l in 0..=d - k {
                let mut x = [a[k][l][0], a[k][l][1], a[k][l][2]];
                for j in 1..=l {
                    x = sub(x, scale(out[k][l - j], binomial(l, j) * a[0][j][3]));
                }
                for i in 1..=k {
                    x = sub(x, scale(out[k - i][l], binomial(k, i) * a[i][0][3]));
                    let mut y = [0.0; 3];
                    for j in 1..=l {
                        let f = binomial(l, j) * a[i][j][3];
                        for c in 0..3 {
                            y[c] += f * out[k - i][l - j][c];
                        }
                    }
                    x = sub(x, scale(y, binomial(k, i)));
                }
                out[k][l] = scale(x, 1.0 / a[0][0][3]);
            }
        }
        out
    }

    /// [`derivatives`](Self::derivatives) up to total order two, for
    /// degrees up to [`MAX_DEGREE`], with no allocation: the same
    /// operations in the same order, so the same bits. `out[k][l]` for
    /// `k + l <= d`; the rest nought.
    pub(crate) fn derivatives_fixed(&self, u: f64, v: f64, d: usize) -> [[V3; 3]; 3] {
        let (u, v) = self.clamp(u, v);
        let [p, q] = self.degree;
        let [nu, nv] = self.counts();
        let su = find_span(nu - 1, p, u, &self.knots[0]);
        let sv = find_span(nv - 1, q, v, &self.knots[1]);
        let du = ders_basis_fixed(su, u, p, d, &self.knots[0]);
        let dv = ders_basis_fixed(sv, v, q, d, &self.knots[1]);
        let mut a = [[[0.0; 4]; 3]; 3];
        for k in 0..=d {
            for l in 0..=d - k {
                let mut sum = [0.0; 4];
                for r in 0..=p {
                    for s in 0..=q {
                        let (i, j) = (su - p + r, sv - q + s);
                        let pw = weigh(self.points[i][j], self.weights[i][j]);
                        let f = du[k][r] * dv[l][s];
                        for c in 0..4 {
                            sum[c] += f * pw[c];
                        }
                    }
                }
                a[k][l] = sum;
            }
        }
        let mut out = [[[0.0; 3]; 3]; 3];
        for k in 0..=d {
            for l in 0..=d - k {
                let mut x = [a[k][l][0], a[k][l][1], a[k][l][2]];
                for j in 1..=l {
                    x = sub(x, scale(out[k][l - j], binomial(l, j) * a[0][j][3]));
                }
                for i in 1..=k {
                    x = sub(x, scale(out[k - i][l], binomial(k, i) * a[i][0][3]));
                    let mut y = [0.0; 3];
                    for j in 1..=l {
                        let f = binomial(l, j) * a[i][j][3];
                        for c in 0..3 {
                            y[c] += f * out[k - i][l - j][c];
                        }
                    }
                    x = sub(x, scale(y, binomial(k, i)));
                }
                out[k][l] = scale(x, 1.0 / a[0][0][3]);
            }
        }
        out
    }

    /// Whether both degrees are low enough to evaluate without allocating.
    pub(crate) fn fixed(&self) -> bool {
        self.degree[0] <= MAX_DEGREE && self.degree[1] <= MAX_DEGREE
    }

    /// The unit normal at `(u, v)`, `∂u × ∂v` normalised; nought where the
    /// surface is degenerate, as at the pole of a sphere.
    pub fn normal(&self, u: f64, v: f64) -> V3 {
        let d = self.derivatives(u, v, 1);
        unit(cross(d[1][0], d[0][1])).unwrap_or([0.0; 3])
    }

    /// The curve of constant `v` through the surface, running along `u`.
    pub fn iso_u(&self, v: f64) -> Curve {
        self.transposed().iso_v(v)
    }

    /// The curve of constant `u` through the surface, running along `v`.
    pub fn iso_v(&self, u: f64) -> Curve {
        let (u, _) = self.clamp(u, self.domain()[1].0);
        let p = self.degree[0];
        let [nu, nv] = self.counts();
        let su = find_span(nu - 1, p, u, &self.knots[0]);
        let bu = basis_funs(su, u, p, &self.knots[0]);
        let pw: Vec<V4> = (0..nv)
            .map(|j| {
                let mut sum = [0.0; 4];
                for (a, n) in bu.iter().enumerate() {
                    let i = su - p + a;
                    let x = weigh(self.points[i][j], self.weights[i][j]);
                    for c in 0..4 {
                        sum[c] += n * x[c];
                    }
                }
                sum
            })
            .collect();
        from_weighted(self.degree[1], self.knots[1].clone(), &pw).expect("a row of a valid surface")
    }

    /// The same surface with `u` and `v` exchanged.
    pub fn transposed(&self) -> Surface {
        let [nu, nv] = self.counts();
        Surface {
            degree: [self.degree[1], self.degree[0]],
            knots: [self.knots[1].clone(), self.knots[0].clone()],
            points: (0..nv)
                .map(|j| (0..nu).map(|i| self.points[i][j]).collect())
                .collect(),
            weights: (0..nv)
                .map(|j| (0..nu).map(|i| self.weights[i][j]).collect())
                .collect(),
        }
    }

    /// Apply a curve operation to every column along `u` — the curves made
    /// of `points[*][j]` — and put the surface back together. Each column
    /// has the same knots, so each comes back with the same new ones.
    fn along_u(
        &self,
        f: impl Fn(&Curve) -> Result<Curve, NurbsError>,
    ) -> Result<Surface, NurbsError> {
        let [nu, nv] = self.counts();
        let mut columns = Vec::with_capacity(nv);
        for j in 0..nv {
            let c = Curve::new(
                self.degree[0],
                self.knots[0].clone(),
                (0..nu).map(|i| self.points[i][j]).collect(),
                (0..nu).map(|i| self.weights[i][j]).collect(),
            )?;
            columns.push(f(&c)?);
        }
        let first = &columns[0];
        let count = first.points().len();
        Surface::new(
            [first.degree(), self.degree[1]],
            [first.knots().to_vec(), self.knots[1].clone()],
            (0..count)
                .map(|i| columns.iter().map(|c| c.points()[i]).collect())
                .collect(),
            (0..count)
                .map(|i| columns.iter().map(|c| c.weights()[i]).collect())
                .collect(),
        )
    }

    /// The same surface with `u` made a knot once more.
    pub fn insert_knot_u(&self, u: f64) -> Result<Surface, NurbsError> {
        self.along_u(|c| c.insert_knot(u))
    }

    /// The same surface with `v` made a knot once more.
    pub fn insert_knot_v(&self, v: f64) -> Result<Surface, NurbsError> {
        Ok(self.transposed().insert_knot_u(v)?.transposed())
    }

    /// The same surface at degree `degree + by` in `u`.
    pub fn elevate_u(&self, by: usize) -> Result<Surface, NurbsError> {
        self.along_u(|c| c.elevate(by))
    }

    /// The same surface at degree `degree + by` in `v`.
    pub fn elevate_v(&self, by: usize) -> Result<Surface, NurbsError> {
        Ok(self.transposed().elevate_u(by)?.transposed())
    }

    /// Points on an evenly spaced grid of parameters, `count[0]` along `u`
    /// and `count[1]` along `v`, ends included: row by row along `u`.
    pub fn sample(&self, count: [usize; 2]) -> Vec<Vec<V3>> {
        let [(a, b), (c, d)] = self.domain();
        let (nu, nv) = (count[0].max(2), count[1].max(2));
        (0..nu)
            .map(|i| {
                let u = a + (b - a) * i as f64 / (nu - 1) as f64;
                (0..nv)
                    .map(|j| self.eval(u, c + (d - c) * j as f64 / (nv - 1) as f64))
                    .collect()
            })
            .collect()
    }
}
