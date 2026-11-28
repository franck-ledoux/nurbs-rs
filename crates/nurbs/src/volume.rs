//! A rational trivariate B-spline volume: what a curved block is.

use crate::basis::{basis_funs, ders_basis_fixed, ders_basis_funs, find_span, MAX_DEGREE};
use crate::vector::{cross, dot, scale, sub, unweigh, weigh, V3, V4};
use crate::{Curve, NurbsError, Surface};

/// A non-uniform rational B-spline volume: a degree and a knot vector in
/// each of `u`, `v` and `w`, and a lattice of control points with their
/// weights — `(i, j, k)` the `i`-th along `u`, `j`-th along `v`, `k`-th
/// along `w`, stored at `(i · nv + j) · nw + k`.
#[derive(Clone, Debug, PartialEq)]
pub struct Volume {
    degree: [usize; 3],
    knots: [Vec<f64>; 3],
    counts: [usize; 3],
    points: Vec<V3>,
    weights: Vec<f64>,
}

impl Volume {
    /// A volume, checked the way a [`Curve`] is in each direction.
    pub fn new(
        degree: [usize; 3],
        knots: [Vec<f64>; 3],
        counts: [usize; 3],
        points: Vec<V3>,
        weights: Vec<f64>,
    ) -> Result<Volume, NurbsError> {
        let total = counts[0] * counts[1] * counts[2];
        if points.len() != total || weights.len() != total || total == 0 {
            return Err(NurbsError::KnotCount {
                expected: total,
                found: points.len().min(weights.len()),
            });
        }
        let v = Volume {
            degree,
            knots,
            counts,
            points,
            weights,
        };
        // One line along each direction says whether its degree and knots
        // are right; every weight has to be positive.
        for d in 0..3 {
            let line = v.line(d, [0, 0, 0]);
            Curve::new(
                degree[d],
                v.knots[d].clone(),
                line.iter().map(|&n| v.points[n]).collect(),
                line.iter().map(|&n| v.weights[n]).collect(),
            )?;
        }
        for (n, w) in v.weights.iter().enumerate() {
            if !(w.is_finite() && *w > 0.0) {
                return Err(NurbsError::Weight(n));
            }
        }
        for (n, p) in v.points.iter().enumerate() {
            if !p.iter().all(|x| x.is_finite()) {
                return Err(NurbsError::Point(n));
            }
        }
        Ok(v)
    }

    pub fn degree(&self) -> [usize; 3] {
        self.degree
    }

    pub fn knots(&self) -> [&[f64]; 3] {
        [&self.knots[0], &self.knots[1], &self.knots[2]]
    }

    /// How many control points along `u`, `v` and `w`.
    pub fn counts(&self) -> [usize; 3] {
        self.counts
    }

    /// Every control point, `(i, j, k)` at `(i · nv + j) · nw + k`.
    pub fn points(&self) -> &[V3] {
        &self.points
    }

    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    fn at(&self, i: usize, j: usize, k: usize) -> usize {
        (i * self.counts[1] + j) * self.counts[2] + k
    }

    /// Control point `(i, j, k)`.
    pub fn point(&self, i: usize, j: usize, k: usize) -> V3 {
        self.points[self.at(i, j, k)]
    }

    /// The weight of control point `(i, j, k)`.
    pub fn weight(&self, i: usize, j: usize, k: usize) -> f64 {
        self.weights[self.at(i, j, k)]
    }

    /// The indices of the control points along direction `d` through the
    /// one at `from`, whose own index along `d` is ignored.
    fn line(&self, d: usize, from: [usize; 3]) -> Vec<usize> {
        (0..self.counts[d])
            .map(|n| {
                let mut ijk = from;
                ijk[d] = n;
                self.at(ijk[0], ijk[1], ijk[2])
            })
            .collect()
    }

    /// The parameters it is defined over, in each direction.
    pub fn domain(&self) -> [(f64, f64); 3] {
        [0, 1, 2].map(|d| {
            let (p, k) = (self.degree[d], &self.knots[d]);
            (k[p], k[k.len() - p - 1])
        })
    }

    fn clamp(&self, x: [f64; 3]) -> [f64; 3] {
        let dom = self.domain();
        [0, 1, 2].map(|d| x[d].max(dom[d].0).min(dom[d].1))
    }

    /// The point at `(u, v, w)`, clamped to the domain.
    pub fn eval(&self, u: f64, v: f64, w: f64) -> V3 {
        let x = self.clamp([u, v, w]);
        let spans: [usize; 3] =
            [0, 1, 2].map(|d| find_span(self.counts[d] - 1, self.degree[d], x[d], &self.knots[d]));
        let basis: Vec<Vec<f64>> = (0..3)
            .map(|d| basis_funs(spans[d], x[d], self.degree[d], &self.knots[d]))
            .collect();
        let [p, q, r] = self.degree;
        let mut sum = [0.0; 4];
        for a in 0..=p {
            for b in 0..=q {
                for c in 0..=r {
                    let (i, j, k) = (spans[0] - p + a, spans[1] - q + b, spans[2] - r + c);
                    let n = self.at(i, j, k);
                    let f = basis[0][a] * basis[1][b] * basis[2][c];
                    let pw = weigh(self.points[n], self.weights[n]);
                    for e in 0..4 {
                        sum[e] += f * pw[e];
                    }
                }
            }
        }
        unweigh(sum)
    }

    /// The point at `(u, v, w)` and its derivatives along `u`, `v` and `w`:
    /// the columns of the Jacobian of the map from parameters to space.
    pub fn derivatives(&self, u: f64, v: f64, w: f64) -> (V3, [V3; 3]) {
        let x = self.clamp([u, v, w]);
        let spans: [usize; 3] =
            [0, 1, 2].map(|d| find_span(self.counts[d] - 1, self.degree[d], x[d], &self.knots[d]));
        // Values and first derivatives of the basis in each direction.
        let ders: Vec<[Vec<f64>; 2]> = (0..3)
            .map(|d| {
                let p = self.degree[d];
                if p <= MAX_DEGREE {
                    let f = ders_basis_fixed(spans[d], x[d], p, 1, &self.knots[d]);
                    [f[0][..=p].to_vec(), f[1][..=p].to_vec()]
                } else {
                    let f = ders_basis_funs(spans[d], x[d], p, 1, &self.knots[d]);
                    [f[0].clone(), f[1].clone()]
                }
            })
            .collect();
        let [p, q, r] = self.degree;
        // The weighted point and its three partials.
        let mut a: [V4; 4] = [[0.0; 4]; 4];
        for i in 0..=p {
            for j in 0..=q {
                for k in 0..=r {
                    let n = self.at(spans[0] - p + i, spans[1] - q + j, spans[2] - r + k);
                    let pw = weigh(self.points[n], self.weights[n]);
                    let (bu, bv, bw) = (ders[0][0][i], ders[1][0][j], ders[2][0][k]);
                    let (du, dv, dw) = (ders[0][1][i], ders[1][1][j], ders[2][1][k]);
                    let f = [bu * bv * bw, du * bv * bw, bu * dv * bw, bu * bv * dw];
                    for (s, fs) in f.iter().enumerate() {
                        for e in 0..4 {
                            a[s][e] += fs * pw[e];
                        }
                    }
                }
            }
        }
        let point = unweigh(a[0]);
        let partial = |s: usize| {
            let numerator = [a[s][0], a[s][1], a[s][2]];
            scale(sub(numerator, scale(point, a[s][3])), 1.0 / a[0][3])
        };
        (point, [partial(1), partial(2), partial(3)])
    }

    /// The determinant of the Jacobian at `(u, v, w)`: positive where the
    /// parameters map onto space the right way round, nought where the
    /// volume folds flat.
    pub fn jacobian(&self, u: f64, v: f64, w: f64) -> f64 {
        let (_, [du, dv, dw]) = self.derivatives(u, v, w);
        dot(du, cross(dv, dw))
    }

    /// Points on an evenly spaced lattice of parameters, `count` along each
    /// direction, ends included: `(i, j, k)` at `(i · count[1] + j) ·
    /// count[2] + k`.
    pub fn sample(&self, count: [usize; 3]) -> Vec<V3> {
        let dom = self.domain();
        let n = count.map(|c| c.max(2));
        let at =
            |d: usize, i: usize| dom[d].0 + (dom[d].1 - dom[d].0) * i as f64 / (n[d] - 1) as f64;
        let mut out = Vec::with_capacity(n[0] * n[1] * n[2]);
        for i in 0..n[0] {
            for j in 0..n[1] {
                for k in 0..n[2] {
                    out.push(self.eval(at(0, i), at(1, j), at(2, k)));
                }
            }
        }
        out
    }

    /// One of its six boundary faces: direction `d` held at its start
    /// (`end` false) or its end, the other two directions in order as the
    /// face's `u` and `v`.
    pub fn face(&self, d: usize, end: bool) -> Surface {
        let (a, b) = match d {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let fixed = if end { self.counts[d] - 1 } else { 0 };
        let mut points = Vec::with_capacity(self.counts[a]);
        let mut weights = Vec::with_capacity(self.counts[a]);
        for x in 0..self.counts[a] {
            let mut row = Vec::with_capacity(self.counts[b]);
            let mut wrow = Vec::with_capacity(self.counts[b]);
            for y in 0..self.counts[b] {
                let mut ijk = [0; 3];
                ijk[d] = fixed;
                ijk[a] = x;
                ijk[b] = y;
                let n = self.at(ijk[0], ijk[1], ijk[2]);
                row.push(self.points[n]);
                wrow.push(self.weights[n]);
            }
            points.push(row);
            weights.push(wrow);
        }
        Surface::new(
            [self.degree[a], self.degree[b]],
            [self.knots[a].clone(), self.knots[b].clone()],
            points,
            weights,
        )
        .expect("a face of a valid volume")
    }

    /// Apply a curve operation to every line of control points along
    /// direction `d`, and put the volume back together: each line has the
    /// same knots, so each comes back with the same new ones.
    fn along(
        &self,
        d: usize,
        f: impl Fn(&Curve) -> Result<Curve, NurbsError>,
    ) -> Result<Volume, NurbsError> {
        let (a, b) = match d {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        let mut lines: Vec<((usize, usize), Curve)> = Vec::new();
        for x in 0..self.counts[a] {
            for y in 0..self.counts[b] {
                let mut from = [0; 3];
                from[a] = x;
                from[b] = y;
                let idx = self.line(d, from);
                let c = Curve::new(
                    self.degree[d],
                    self.knots[d].clone(),
                    idx.iter().map(|&n| self.points[n]).collect(),
                    idx.iter().map(|&n| self.weights[n]).collect(),
                )?;
                lines.push(((x, y), f(&c)?));
            }
        }
        let first = &lines[0].1;
        let mut counts = self.counts;
        counts[d] = first.points().len();
        let mut degree = self.degree;
        degree[d] = first.degree();
        let mut knots = self.knots.clone();
        knots[d] = first.knots().to_vec();
        let total = counts[0] * counts[1] * counts[2];
        let mut points = vec![[0.0; 3]; total];
        let mut weights = vec![0.0; total];
        for ((x, y), c) in &lines {
            for n in 0..counts[d] {
                let mut ijk = [0; 3];
                ijk[a] = *x;
                ijk[b] = *y;
                ijk[d] = n;
                let at = (ijk[0] * counts[1] + ijk[1]) * counts[2] + ijk[2];
                points[at] = c.points()[n];
                weights[at] = c.weights()[n];
            }
        }
        Volume::new(degree, knots, counts, points, weights)
    }

    /// The same volume with `t` made a knot once more along direction `d`.
    pub fn insert_knot(&self, d: usize, t: f64) -> Result<Volume, NurbsError> {
        self.along(d, |c| c.insert_knot(t))
    }

    /// The same volume at degree `degree + by` along direction `d`.
    pub fn elevate(&self, d: usize, by: usize) -> Result<Volume, NurbsError> {
        self.along(d, |c| c.elevate(by))
    }

    /// The same volume on a finer knot vector along direction `d`: see
    /// [`Curve::refined_to`].
    pub fn refined_to(&self, d: usize, knots: &[f64]) -> Result<Volume, NurbsError> {
        self.along(d, |c| c.refined_to(knots))
    }
}

/// A volume's lattice from weighted points, for the constructions.
pub(crate) fn from_weighted_lattice(
    degree: [usize; 3],
    knots: [Vec<f64>; 3],
    counts: [usize; 3],
    pw: &[V4],
) -> Result<Volume, NurbsError> {
    let points = pw.iter().map(|x| unweigh(*x)).collect();
    let weights = pw.iter().map(|x| x[3]).collect();
    Volume::new(degree, knots, counts, points, weights)
}
