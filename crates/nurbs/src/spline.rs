//! A tensor-product B-spline of one, two or three parameters whose values
//! are **weighted points** `(w x, w y, w z, w)`: what a rational curve,
//! surface or volume is before it is projected.
//!
//! Projected, a NURBS is not a vector space — two of them cannot be added,
//! nor one taken from another. In homogeneous space they can: a
//! [`Spline`] is a plain polynomial spline with four coordinates, closed
//! under sums and differences, and everything that does not change a shape
//! — knot insertion, degree elevation, splitting — is linear on it. Which
//! is what an edit kept as a **difference** from some default shape needs:
//! the difference survives the default changing under it.
//!
//! Every operation is exact but for rounding, and uses only the four
//! operations: the same bits on every platform.

use crate::basis::{all_basis, basis_funs, find_span};
use crate::curve::{elevated_knots, interpolate};
use crate::linalg::solve;
use crate::vector::{mix4, V4};
use crate::{Curve, NurbsError, Surface, Volume};

/// A tensor-product spline of weighted points: see the module.
#[derive(Clone, Debug, PartialEq)]
pub struct Spline {
    degree: Vec<usize>,
    knots: Vec<Vec<f64>>,
    counts: Vec<usize>,
    /// Row-major: the last parameter's index runs fastest.
    points: Vec<V4>,
}

/// One line of a spline: a curve of weighted points, unprojected.
#[derive(Clone, Debug)]
struct Line {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<V4>,
}

impl Line {
    fn n(&self) -> usize {
        self.points.len() - 1
    }

    fn domain(&self) -> (f64, f64) {
        (
            self.knots[self.degree],
            self.knots[self.knots.len() - self.degree - 1],
        )
    }

    fn multiplicity(&self, u: f64) -> usize {
        self.knots.iter().filter(|k| **k == u).count()
    }

    fn eval(&self, u: f64) -> V4 {
        let p = self.degree;
        let span = find_span(self.n(), p, u, &self.knots);
        let n = basis_funs(span, u, p, &self.knots);
        let mut sum = [0.0; 4];
        for (j, nj) in n.iter().enumerate() {
            for c in 0..4 {
                sum[c] += nj * self.points[span - p + j][c];
            }
        }
        sum
    }

    /// Boehm's algorithm: `u` a knot once more, the line unchanged.
    fn insert_knot(&self, u: f64) -> Result<Line, NurbsError> {
        let (a, b) = self.domain();
        if !(u > a && u < b) {
            return Err(NurbsError::Parameter(u));
        }
        let p = self.degree;
        let s = self.multiplicity(u);
        if s >= p {
            return Err(NurbsError::Multiplicity {
                knot: u,
                multiplicity: s,
            });
        }
        let k = find_span(self.n(), p, u, &self.knots);
        let pw = &self.points;
        let mut q: Vec<V4> = Vec::with_capacity(pw.len() + 1);
        for i in 0..=pw.len() {
            if i + p <= k {
                q.push(pw[i]);
            } else if i > k {
                q.push(pw[i - 1]);
            } else {
                let alpha = (u - self.knots[i]) / (self.knots[i + p] - self.knots[i]);
                q.push(mix4(pw[i - 1], pw[i], alpha));
            }
        }
        let mut knots = self.knots.clone();
        knots.insert(k + 1, u);
        Ok(Line {
            degree: p,
            knots,
            points: q,
        })
    }

    /// `u` made a knot `degree` times: the line then passes through a
    /// control point there, and splits at it.
    fn saturated(&self, u: f64) -> Result<Line, NurbsError> {
        let mut out = self.clone();
        while out.multiplicity(u) < out.degree {
            out = out.insert_knot(u)?;
        }
        Ok(out)
    }

    /// Degree raised by `by`, by interpolation at the Greville abscissae of
    /// the larger space — exact, as for [`Curve::elevate`].
    fn elevate(&self, by: usize) -> Result<Line, NurbsError> {
        if by == 0 {
            return Ok(self.clone());
        }
        let q = self.degree + by;
        let knots = elevated_knots(&self.knots, by);
        let count = knots.len() - q - 1;
        let points = interpolate(q, &knots, count, |u| self.eval(u))?;
        Ok(Line {
            degree: q,
            knots,
            points,
        })
    }

    /// On a finer knot vector holding every knot of this one.
    fn refined_to(&self, knots: &[f64]) -> Result<Line, NurbsError> {
        let p = self.degree;
        let mut out = self.clone();
        let mut wanted: Vec<f64> = knots[p + 1..knots.len() - p - 1].to_vec();
        wanted.dedup();
        for k in wanted {
            let target = knots.iter().filter(|x| **x == k).count();
            while out.multiplicity(k) < target {
                out = out.insert_knot(k)?;
            }
        }
        if out.knots != knots {
            return Err(NurbsError::Incompatible(
                "a spline and the knots it is refined to",
            ));
        }
        Ok(out)
    }
}

/// Every knot of either vector, each as many times as the more of the two
/// has it. Exact: no two knots are taken for one unless they are equal.
pub fn union(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() || j < b.len() {
        let k = match (a.get(i), b.get(j)) {
            (Some(x), Some(y)) => x.min(*y),
            (Some(x), None) => *x,
            (None, Some(y)) => *y,
            (None, None) => unreachable!(),
        };
        let (mut m, mut n) = (0, 0);
        while a.get(i) == Some(&k) {
            m += 1;
            i += 1;
        }
        while b.get(j) == Some(&k) {
            n += 1;
            j += 1;
        }
        out.extend(std::iter::repeat_n(k, m.max(n)));
    }
    out
}

impl Spline {
    /// A spline from its degrees, knots, counts of control points and the
    /// weighted points themselves, row-major — the last parameter's index
    /// running fastest. One to three parameters, every knot vector clamped.
    pub fn new(
        degree: Vec<usize>,
        knots: Vec<Vec<f64>>,
        counts: Vec<usize>,
        points: Vec<V4>,
    ) -> Result<Spline, NurbsError> {
        let dims = degree.len();
        if !(1..=3).contains(&dims) || knots.len() != dims || counts.len() != dims {
            return Err(NurbsError::Incompatible(
                "a spline's degrees, knots and counts",
            ));
        }
        for d in 0..dims {
            let (p, k, n) = (degree[d], &knots[d], counts[d]);
            if p == 0 || n < p + 1 {
                return Err(NurbsError::Degree {
                    degree: p,
                    points: n,
                });
            }
            if k.len() != n + p + 1 {
                return Err(NurbsError::KnotCount {
                    expected: n + p + 1,
                    found: k.len(),
                });
            }
            if let Some(i) = (0..k.len()).find(|&i| !k[i].is_finite() || (i > 0 && k[i] < k[i - 1]))
            {
                return Err(NurbsError::KnotOrder(i));
            }
            let clamped =
                k[..=p].iter().all(|x| *x == k[0]) && k[n..].iter().all(|x| *x == k[n + p]);
            if !clamped || k[0] == k[n + p] {
                return Err(NurbsError::NotClamped);
            }
        }
        if points.len() != counts.iter().product::<usize>() {
            return Err(NurbsError::Incompatible("a spline's counts and points"));
        }
        if let Some(i) = points.iter().position(|x| x.iter().any(|c| !c.is_finite())) {
            return Err(NurbsError::Point(i));
        }
        Ok(Spline {
            degree,
            knots,
            counts,
            points,
        })
    }

    /// Nought everywhere, on these degrees and knots: what a difference is
    /// before anything has been made different.
    pub fn zero(degree: Vec<usize>, knots: Vec<Vec<f64>>) -> Result<Spline, NurbsError> {
        let counts: Vec<usize> = degree
            .iter()
            .zip(&knots)
            .map(|(p, k)| k.len().saturating_sub(p + 1))
            .collect();
        let total = counts.iter().product();
        Spline::new(degree, knots, counts, vec![[0.0; 4]; total])
    }

    /// How many parameters: 1, 2 or 3.
    pub fn dims(&self) -> usize {
        self.degree.len()
    }

    pub fn degree(&self) -> &[usize] {
        &self.degree
    }

    pub fn knots(&self) -> &[Vec<f64>] {
        &self.knots
    }

    pub fn counts(&self) -> &[usize] {
        &self.counts
    }

    /// The weighted points, row-major.
    pub fn points(&self) -> &[V4] {
        &self.points
    }

    /// Where control point `index` is in [`points`](Self::points).
    pub fn flat(&self, index: &[usize]) -> usize {
        index
            .iter()
            .zip(&self.counts)
            .fold(0, |at, (i, n)| at * n + i)
    }

    /// The control point at `index`, one number a parameter.
    pub fn point(&self, index: &[usize]) -> V4 {
        self.points[self.flat(index)]
    }

    /// The same spline with one control point moved.
    pub fn with_point(&self, index: &[usize], to: V4) -> Spline {
        let mut out = self.clone();
        let at = self.flat(index);
        out.points[at] = to;
        out
    }

    /// Each parameter's domain.
    pub fn domain(&self) -> Vec<(f64, f64)> {
        (0..self.dims())
            .map(|d| {
                let (p, k) = (self.degree[d], &self.knots[d]);
                (k[p], k[k.len() - p - 1])
            })
            .collect()
    }

    /// The weighted point at these parameters, one a direction.
    pub fn eval(&self, at: &[f64]) -> V4 {
        let dims = self.dims();
        let mut spans = Vec::with_capacity(dims);
        let mut bases = Vec::with_capacity(dims);
        for d in 0..dims {
            let (p, k) = (self.degree[d], &self.knots[d]);
            let span = find_span(self.counts[d] - 1, p, at[d], k);
            spans.push(span);
            bases.push(basis_funs(span, at[d], p, k));
        }
        let mut sum = [0.0; 4];
        let mut index = vec![0usize; dims];
        let total: usize = self.degree.iter().map(|p| p + 1).product();
        for n in 0..total {
            let mut rest = n;
            let mut weight = 1.0;
            for d in (0..dims).rev() {
                let p1 = self.degree[d] + 1;
                let j = rest % p1;
                rest /= p1;
                index[d] = spans[d] - self.degree[d] + j;
                weight *= bases[d][j];
            }
            let x = self.point(&index);
            for c in 0..4 {
                sum[c] += weight * x[c];
            }
        }
        sum
    }

    /// The control points of the line along direction `d` through `index`
    /// (whose own `d` entry is ignored), as flat indices.
    fn line(&self, d: usize, index: &[usize]) -> Vec<usize> {
        let mut at = index.to_vec();
        (0..self.counts[d])
            .map(|n| {
                at[d] = n;
                self.flat(&at)
            })
            .collect()
    }

    /// Every index with a nought in place `d`: one per line along `d`.
    fn line_starts(&self, d: usize) -> Vec<Vec<usize>> {
        let mut out = vec![vec![]];
        for (e, n) in self.counts.iter().enumerate() {
            let range = if e == d { 1 } else { *n };
            out = out
                .into_iter()
                .flat_map(|prefix| {
                    (0..range).map(move |i| {
                        let mut x = prefix.clone();
                        x.push(i);
                        x
                    })
                })
                .collect();
        }
        out
    }

    /// Apply a line operation along direction `d` to every line of control
    /// points, and put the spline back together. Each line has the same
    /// knots, so each comes back with the same new ones.
    fn along(
        &self,
        d: usize,
        f: impl Fn(&Line) -> Result<Line, NurbsError>,
    ) -> Result<Spline, NurbsError> {
        let starts = self.line_starts(d);
        let mut lines = Vec::with_capacity(starts.len());
        for start in &starts {
            let line = Line {
                degree: self.degree[d],
                knots: self.knots[d].clone(),
                points: self
                    .line(d, start)
                    .iter()
                    .map(|&n| self.points[n])
                    .collect(),
            };
            lines.push(f(&line)?);
        }
        let first = &lines[0];
        let mut degree = self.degree.clone();
        let mut knots = self.knots.clone();
        let mut counts = self.counts.clone();
        degree[d] = first.degree;
        knots[d] = first.knots.clone();
        counts[d] = first.points.len();
        let mut out = Spline {
            degree,
            knots,
            counts,
            points: vec![[0.0; 4]; 0],
        };
        out.points = vec![[0.0; 4]; out.counts.iter().product()];
        for (start, line) in starts.iter().zip(&lines) {
            for (n, at) in out.line(d, start).into_iter().enumerate() {
                out.points[at] = line.points[n];
            }
        }
        Ok(out)
    }

    /// `t` made a knot once more along direction `d`; the shape unchanged.
    pub fn insert_knot(&self, d: usize, t: f64) -> Result<Spline, NurbsError> {
        self.along(d, |l| l.insert_knot(t))
    }

    /// The degree along direction `d` raised by `by`; the shape unchanged.
    pub fn elevate(&self, d: usize, by: usize) -> Result<Spline, NurbsError> {
        self.along(d, |l| l.elevate(by))
    }

    /// On a finer knot vector along direction `d`, holding every knot this
    /// one has at least as many times; the shape unchanged.
    pub fn refined_to(&self, d: usize, knots: &[f64]) -> Result<Spline, NurbsError> {
        self.along(d, |l| l.refined_to(knots))
    }

    /// Every domain taken onto [0, 1]: a change of parameter, not of
    /// shape.
    pub fn normalized(&self) -> Spline {
        let mut out = self.clone();
        for (d, (a, b)) in self.domain().into_iter().enumerate() {
            out.knots[d] = self.knots[d].iter().map(|k| (k - a) / (b - a)).collect();
            // The ends exactly, whatever the rounding made of them.
            let p = self.degree[d];
            let n = out.knots[d].len();
            for i in 0..=p {
                out.knots[d][i] = 0.0;
                out.knots[d][n - 1 - i] = 1.0;
            }
        }
        out
    }

    /// Direction `d` run the other way: `t` becomes `a + b - t`.
    pub fn reversed(&self, d: usize) -> Spline {
        let (a, b) = self.domain()[d];
        let mut out = self.clone();
        out.knots[d] = self.knots[d].iter().rev().map(|k| a + b - k).collect();
        for start in self.line_starts(d) {
            let line = self.line(d, &start);
            for (n, at) in line.iter().enumerate() {
                out.points[*at] = self.points[line[line.len() - 1 - n]];
            }
        }
        out
    }

    /// Directions `a` and `b` swapped.
    pub fn swapped(&self, a: usize, b: usize) -> Spline {
        let mut order: Vec<usize> = (0..self.dims()).collect();
        order.swap(a, b);
        self.permuted(&order)
    }

    /// The directions in a new order: direction `e` of the result is
    /// direction `order[e]` of this one.
    pub fn permuted(&self, order: &[usize]) -> Spline {
        let degree: Vec<usize> = order.iter().map(|&e| self.degree[e]).collect();
        let knots: Vec<Vec<f64>> = order.iter().map(|&e| self.knots[e].clone()).collect();
        let counts: Vec<usize> = order.iter().map(|&e| self.counts[e]).collect();
        let mut out = Spline {
            degree,
            knots,
            counts,
            points: self.points.clone(),
        };
        let total = self.points.len();
        let mut index = vec![0usize; self.dims()];
        for n in 0..total {
            let mut rest = n;
            for d in (0..self.dims()).rev() {
                index[d] = rest % out.counts[d];
                rest /= out.counts[d];
            }
            let mut mine = vec![0usize; self.dims()];
            for (e, &src) in order.iter().enumerate() {
                mine[src] = index[e];
            }
            out.points[n] = self.point(&mine);
        }
        out
    }

    /// The spline cut in two across direction `d` at `t`: the piece before
    /// and the piece after, each clamped, which together are the whole.
    /// Their domains are what they were, `[a, t]` and `[t, b]`.
    pub fn split(&self, d: usize, t: f64) -> Result<(Spline, Spline), NurbsError> {
        let (a, b) = self.domain()[d];
        if !(t > a && t < b) {
            return Err(NurbsError::Parameter(t));
        }
        let full = self.along(d, |l| l.saturated(t))?;
        let p = full.degree[d];
        let first = full.knots[d]
            .iter()
            .position(|k| *k == t)
            .expect("inserted");
        let mut left_knots: Vec<f64> = full.knots[d][..first].to_vec();
        left_knots.extend(std::iter::repeat_n(t, p + 1));
        let mut right_knots: Vec<f64> = vec![t; p + 1];
        right_knots.extend_from_slice(&full.knots[d][first + p..]);
        let left = full.slab(d, 0, first, left_knots);
        let right = full.slab(d, first - 1, full.counts[d], right_knots);
        Ok((left, right))
    }

    /// The control points from `from` to `to` along `d`, on `knots`.
    fn slab(&self, d: usize, from: usize, to: usize, knots: Vec<f64>) -> Spline {
        let mut counts = self.counts.clone();
        counts[d] = to - from;
        let mut out = Spline {
            degree: self.degree.clone(),
            knots: self.knots.clone(),
            counts,
            points: Vec::new(),
        };
        out.knots[d] = knots;
        out.points = vec![[0.0; 4]; out.counts.iter().product()];
        for start in self.line_starts(d) {
            let mine = self.line(d, &start);
            for (n, at) in out.line(d, &start).into_iter().enumerate() {
                out.points[at] = self.points[mine[from + n]];
            }
        }
        out
    }

    /// The piece over `[from, to]` along direction `d`, its domain still
    /// `[from, to]`: two splits.
    pub fn piece(&self, d: usize, from: f64, to: f64) -> Result<Spline, NurbsError> {
        let (a, b) = self.domain()[d];
        let mut out = self.clone();
        if to < b {
            out = out.split(d, to)?.0;
        }
        if from > a {
            out = out.split(d, from)?.1;
        }
        Ok(out)
    }

    /// The spline of one parameter fewer where direction `d` is `t`: an
    /// iso-curve of a surface, an iso-surface of a volume. Exact.
    pub fn iso(&self, d: usize, t: f64) -> Result<Spline, NurbsError> {
        if self.dims() < 2 {
            return Err(NurbsError::Incompatible("an iso-line of a curve"));
        }
        let starts = self.line_starts(d);
        let points: Vec<V4> = starts
            .iter()
            .map(|start| {
                Line {
                    degree: self.degree[d],
                    knots: self.knots[d].clone(),
                    points: self
                        .line(d, start)
                        .iter()
                        .map(|&n| self.points[n])
                        .collect(),
                }
                .eval(t)
            })
            .collect();
        let keep: Vec<usize> = (0..self.dims()).filter(|e| *e != d).collect();
        Spline::new(
            keep.iter().map(|&e| self.degree[e]).collect(),
            keep.iter().map(|&e| self.knots[e].clone()).collect(),
            keep.iter().map(|&e| self.counts[e]).collect(),
            points,
        )
    }

    /// Two splines on a common footing: the higher degree in each
    /// direction, every knot of either, both domains taken onto [0, 1].
    pub fn compatible(a: &Spline, b: &Spline) -> Result<(Spline, Spline), NurbsError> {
        if a.dims() != b.dims() {
            return Err(NurbsError::Incompatible(
                "two splines of different dimensions",
            ));
        }
        let (mut a, mut b) = (a.normalized(), b.normalized());
        for d in 0..a.dims() {
            let p = a.degree[d].max(b.degree[d]);
            a = a.elevate(d, p - a.degree[d])?;
            b = b.elevate(d, p - b.degree[d])?;
            let knots = union(&a.knots[d], &b.knots[d]);
            a = a.refined_to(d, &knots)?;
            b = b.refined_to(d, &knots)?;
        }
        Ok((a, b))
    }

    /// The same shape at least at these degrees and on at least these knots
    /// (each on [0, 1]): the spline brought into a given space.
    pub fn onto(&self, degree: &[usize], knots: &[Vec<f64>]) -> Result<Spline, NurbsError> {
        let mut out = self.normalized();
        for d in 0..self.dims() {
            if degree[d] < out.degree[d] {
                return Err(NurbsError::Incompatible("a spline lowered in degree"));
            }
            out = out.elevate(d, degree[d] - out.degree[d])?;
            out = out.refined_to(d, &union(&out.knots[d], &knots[d]))?;
        }
        Ok(out)
    }

    fn zip(&self, other: &Spline, f: impl Fn(f64, f64) -> f64) -> Result<Spline, NurbsError> {
        if self.degree != other.degree || self.knots != other.knots || self.counts != other.counts {
            return Err(NurbsError::Incompatible("two splines added or taken apart"));
        }
        let mut out = self.clone();
        for (x, y) in out.points.iter_mut().zip(&other.points) {
            for c in 0..4 {
                x[c] = f(x[c], y[c]);
            }
        }
        Ok(out)
    }

    /// The sum, control point by control point: both on the same degrees
    /// and knots — see [`compatible`](Self::compatible).
    pub fn plus(&self, other: &Spline) -> Result<Spline, NurbsError> {
        self.zip(other, |a, b| a + b)
    }

    /// The difference, likewise.
    pub fn minus(&self, other: &Spline) -> Result<Spline, NurbsError> {
        self.zip(other, |a, b| a - b)
    }

    /// Every control point times `s`.
    pub fn scaled(&self, s: f64) -> Spline {
        let mut out = self.clone();
        for x in &mut out.points {
            for c in x.iter_mut() {
                *c *= s;
            }
        }
        out
    }

    /// The same control points on other knots of the same counts: a
    /// change of parameter where the knots differ, of shape too unless they
    /// differ by no more than rounding — which is what it is for, putting
    /// knots that should have been equal back together.
    pub fn with_knots(&self, knots: Vec<Vec<f64>>) -> Result<Spline, NurbsError> {
        Spline::new(
            self.degree.clone(),
            knots,
            self.counts.clone(),
            self.points.clone(),
        )
    }

    /// The largest coordinate of any control point, weight included: how
    /// far from nought a difference is.
    pub fn size(&self) -> f64 {
        self.points
            .iter()
            .flat_map(|x| x.iter())
            .fold(0.0f64, |m, c| m.max(c.abs()))
    }

    /// The same spline with its **interior** control points — those on no
    /// boundary of its parameter box — moved so that it comes as close as
    /// least squares can to `values` on a grid of parameters, `params[d]`
    /// along direction `d`, `values` row-major like the control points; the
    /// boundary left exactly where it was.
    ///
    /// On a grid the fit separates: the residual once the boundary's part
    /// is taken off is fitted along one direction at a time, which is the
    /// least-squares solution of the whole tensor system, exactly — and a
    /// handful of small systems where the whole would be one large one.
    /// Each direction needs at least as many parameters as it has interior
    /// control points, spread so that every one of them is reached.
    pub fn fit_interior(&self, params: &[Vec<f64>], values: &[V4]) -> Result<Spline, NurbsError> {
        let dims = self.dims();
        if params.len() != dims || values.len() != params.iter().map(Vec::len).product::<usize>() {
            return Err(NurbsError::Incompatible("a fit's grid and its values"));
        }
        if self.counts.iter().any(|n| *n < 3) {
            // Nothing inside to move.
            return Ok(self.clone());
        }
        // The boundary's own part of every value, taken off.
        let mut boundary = self.clone();
        let total = self.points.len();
        let mut index = vec![0usize; dims];
        for n in 0..total {
            let mut rest = n;
            for d in (0..dims).rev() {
                index[d] = rest % self.counts[d];
                rest /= self.counts[d];
            }
            let inside = (0..dims).all(|d| index[d] > 0 && index[d] + 1 < self.counts[d]);
            if inside {
                boundary.points[n] = [0.0; 4];
            }
        }
        let mut grid: Vec<V4> = Vec::with_capacity(values.len());
        let mut shape: Vec<usize> = params.iter().map(Vec::len).collect();
        let mut at = vec![0.0; dims];
        for (n, v) in values.iter().enumerate() {
            let mut rest = n;
            for d in (0..dims).rev() {
                at[d] = params[d][rest % shape[d]];
                rest /= shape[d];
            }
            let b = boundary.eval(&at);
            grid.push([v[0] - b[0], v[1] - b[1], v[2] - b[2], v[3] - b[3]]);
        }
        // Direction by direction, the grid's samples along it replaced by
        // the interior coefficients that fit them.
        for d in 0..dims {
            let (p, k, n) = (self.degree[d], &self.knots[d], self.counts[d]);
            let inner = n - 2;
            let rows: Vec<Vec<f64>> = params[d]
                .iter()
                .map(|u| all_basis(n - 1, p, *u, k)[1..n - 1].to_vec())
                .collect();
            if rows.len() < inner {
                return Err(NurbsError::Singular);
            }
            // The normal matrix, the same for every line along `d`.
            let normal: Vec<Vec<f64>> = (0..inner)
                .map(|a| {
                    (0..inner)
                        .map(|b| rows.iter().map(|r| r[a] * r[b]).sum())
                        .collect()
                })
                .collect();
            let mut next_shape = shape.clone();
            next_shape[d] = inner;
            let lines: usize = shape.iter().product::<usize>() / shape[d];
            let mut next = vec![[0.0; 4]; next_shape.iter().product()];
            let strides = |s: &[usize]| -> Vec<usize> {
                let mut out = vec![1; s.len()];
                for e in (0..s.len() - 1).rev() {
                    out[e] = out[e + 1] * s[e + 1];
                }
                out
            };
            let (from, to) = (strides(&shape), strides(&next_shape));
            // Every line along `d`, by its index in the other directions.
            let others: Vec<usize> = (0..dims).filter(|e| *e != d).collect();
            let mut rhs: Vec<Vec<f64>> = vec![vec![0.0; 4 * lines]; inner];
            let mut bases = Vec::with_capacity(lines);
            for line in 0..lines {
                let mut rest = line;
                let (mut base_from, mut base_to) = (0, 0);
                for &e in others.iter().rev() {
                    let i = rest % shape[e];
                    rest /= shape[e];
                    base_from += i * from[e];
                    base_to += i * to[e];
                }
                for a in 0..inner {
                    let mut sum = [0.0; 4];
                    for (s, r) in rows.iter().enumerate() {
                        let v = grid[base_from + s * from[d]];
                        for c in 0..4 {
                            sum[c] += r[a] * v[c];
                        }
                    }
                    rhs[a][4 * line..4 * line + 4].copy_from_slice(&sum);
                }
                bases.push(base_to);
            }
            let solved = solve(normal, rhs).ok_or(NurbsError::Singular)?;
            for (line, base) in bases.iter().enumerate() {
                for (a, row) in solved.iter().enumerate() {
                    let x = &row[4 * line..4 * line + 4];
                    next[base + a * to[d]] = [x[0], x[1], x[2], x[3]];
                }
            }
            grid = next;
            shape = next_shape;
        }
        // The interior coefficients back among the boundary's.
        let mut out = self.clone();
        let mut m = 0;
        for n in 0..total {
            let mut rest = n;
            for d in (0..dims).rev() {
                index[d] = rest % self.counts[d];
                rest /= self.counts[d];
            }
            if (0..dims).all(|d| index[d] > 0 && index[d] + 1 < self.counts[d]) {
                out.points[n] = grid[m];
                m += 1;
            }
        }
        Ok(out)
    }

    fn weights_positive(&self) -> Result<(), NurbsError> {
        match self
            .points
            .iter()
            .position(|x| !x[3].is_finite() || x[3] <= 0.0)
        {
            Some(i) => Err(NurbsError::Weight(i)),
            None => Ok(()),
        }
    }

    fn unweighed(&self) -> (Vec<[f64; 3]>, Vec<f64>) {
        (
            self.points
                .iter()
                .map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]])
                .collect(),
            self.points.iter().map(|x| x[3]).collect(),
        )
    }

    /// Projected, as a curve: one parameter, every weight positive.
    pub fn to_curve(&self) -> Result<Curve, NurbsError> {
        if self.dims() != 1 {
            return Err(NurbsError::Incompatible("a spline taken for a curve"));
        }
        self.weights_positive()?;
        let (points, weights) = self.unweighed();
        Curve::new(self.degree[0], self.knots[0].clone(), points, weights)
    }

    /// Projected, as a surface.
    pub fn to_surface(&self) -> Result<Surface, NurbsError> {
        if self.dims() != 2 {
            return Err(NurbsError::Incompatible("a spline taken for a surface"));
        }
        self.weights_positive()?;
        let (points, weights) = self.unweighed();
        let nv = self.counts[1];
        Surface::new(
            [self.degree[0], self.degree[1]],
            [self.knots[0].clone(), self.knots[1].clone()],
            points.chunks(nv).map(<[_]>::to_vec).collect(),
            weights.chunks(nv).map(<[_]>::to_vec).collect(),
        )
    }

    /// Projected, as a volume.
    pub fn to_volume(&self) -> Result<Volume, NurbsError> {
        if self.dims() != 3 {
            return Err(NurbsError::Incompatible("a spline taken for a volume"));
        }
        self.weights_positive()?;
        let (points, weights) = self.unweighed();
        Volume::new(
            [self.degree[0], self.degree[1], self.degree[2]],
            [
                self.knots[0].clone(),
                self.knots[1].clone(),
                self.knots[2].clone(),
            ],
            [self.counts[0], self.counts[1], self.counts[2]],
            points,
            weights,
        )
    }
}

fn weighted(points: impl Iterator<Item = ([f64; 3], f64)>) -> Vec<V4> {
    points
        .map(|(p, w)| [p[0] * w, p[1] * w, p[2] * w, w])
        .collect()
}

impl Curve {
    /// The curve in homogeneous space: see [`Spline`].
    pub fn homogeneous(&self) -> Spline {
        Spline {
            degree: vec![self.degree()],
            knots: vec![self.knots().to_vec()],
            counts: vec![self.points().len()],
            points: weighted(
                self.points()
                    .iter()
                    .copied()
                    .zip(self.weights().iter().copied()),
            ),
        }
    }
}

impl Surface {
    /// The surface in homogeneous space: see [`Spline`].
    pub fn homogeneous(&self) -> Spline {
        let [ku, kv] = self.knots();
        Spline {
            degree: self.degree().to_vec(),
            knots: vec![ku.to_vec(), kv.to_vec()],
            counts: self.counts().to_vec(),
            points: weighted(
                self.points()
                    .iter()
                    .flatten()
                    .copied()
                    .zip(self.weights().iter().flatten().copied()),
            ),
        }
    }
}

impl Volume {
    /// The volume in homogeneous space: see [`Spline`].
    pub fn homogeneous(&self) -> Spline {
        Spline {
            degree: self.degree().to_vec(),
            knots: self.knots().iter().map(|k| k.to_vec()).collect(),
            counts: self.counts().to_vec(),
            points: weighted(
                self.points()
                    .iter()
                    .copied()
                    .zip(self.weights().iter().copied()),
            ),
        }
    }
}
