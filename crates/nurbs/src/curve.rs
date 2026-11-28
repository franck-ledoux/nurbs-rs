//! A rational B-spline curve in space.

use crate::basis::{
    all_basis, basis_funs, ders_basis_fixed, ders_basis_funs, find_span, MAX_DEGREE,
};
use crate::linalg::solve;
use crate::vector::{binomial, cross, dot, mix4, norm, scale, sub, unweigh, weigh, V3, V4};
use crate::NurbsError;

/// A non-uniform rational B-spline curve: a degree, a knot vector, control
/// points and their weights. A curve with every weight one is a plain
/// B-spline; a plane curve is one whose points all have z = 0.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<V3>,
    weights: Vec<f64>,
}

impl Curve {
    /// A curve, checked: degree at least one, at least degree + 1 control
    /// points, `points + degree + 1` knots that never decrease, positive
    /// weights, finite everything.
    pub fn new(
        degree: usize,
        knots: Vec<f64>,
        points: Vec<V3>,
        weights: Vec<f64>,
    ) -> Result<Curve, NurbsError> {
        if degree == 0 || points.len() < degree + 1 {
            return Err(NurbsError::Degree {
                degree,
                points: points.len(),
            });
        }
        let expected = points.len() + degree + 1;
        if knots.len() != expected {
            return Err(NurbsError::KnotCount {
                expected,
                found: knots.len(),
            });
        }
        for (i, k) in knots.iter().enumerate() {
            if !k.is_finite() || (i > 0 && *k < knots[i - 1]) {
                return Err(NurbsError::KnotOrder(i));
            }
        }
        if knots[degree] >= knots[points.len()] {
            return Err(NurbsError::KnotOrder(degree));
        }
        // A knot inside the domain at most `degree` times: once more and the
        // curve comes apart there, which no operation here expects.
        let (start, end) = (knots[degree], knots[points.len()]);
        let mut i = 0;
        while i < knots.len() {
            let k = knots[i];
            let m = knots[i..].iter().take_while(|x| **x == k).count();
            if k > start && k < end && m > degree {
                return Err(NurbsError::Repeated {
                    knot: k,
                    multiplicity: m,
                    degree,
                });
            }
            i += m;
        }
        if weights.len() != points.len() {
            return Err(NurbsError::KnotCount {
                expected: points.len(),
                found: weights.len(),
            });
        }
        for (i, w) in weights.iter().enumerate() {
            if !(w.is_finite() && *w > 0.0) {
                return Err(NurbsError::Weight(i));
            }
        }
        for (i, p) in points.iter().enumerate() {
            if !p.iter().all(|x| x.is_finite()) {
                return Err(NurbsError::Point(i));
            }
        }
        Ok(Curve {
            degree,
            knots,
            points,
            weights,
        })
    }

    /// A plain B-spline: every weight one.
    pub fn bspline(degree: usize, knots: Vec<f64>, points: Vec<V3>) -> Result<Curve, NurbsError> {
        let weights = vec![1.0; points.len()];
        Curve::new(degree, knots, points, weights)
    }

    /// A clamped B-spline with its interior knots evenly spaced on [0, 1].
    pub fn uniform(degree: usize, points: Vec<V3>) -> Result<Curve, NurbsError> {
        let knots = clamped_uniform(degree, points.len());
        Curve::bspline(degree, knots, points)
    }

    pub fn degree(&self) -> usize {
        self.degree
    }

    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    pub fn points(&self) -> &[V3] {
        &self.points
    }

    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// The same curve with control point `i` moved — what dragging one does.
    pub fn with_point(&self, i: usize, at: V3) -> Result<Curve, NurbsError> {
        let mut points = self.points.clone();
        *points.get_mut(i).ok_or(NurbsError::Point(i))? = at;
        Curve::new(
            self.degree,
            self.knots.clone(),
            points,
            self.weights.clone(),
        )
    }

    /// The same curve with weight `i` changed.
    pub fn with_weight(&self, i: usize, w: f64) -> Result<Curve, NurbsError> {
        let mut weights = self.weights.clone();
        *weights.get_mut(i).ok_or(NurbsError::Weight(i))? = w;
        Curve::new(
            self.degree,
            self.knots.clone(),
            self.points.clone(),
            weights,
        )
    }

    /// The same curve with other knots, as many as before.
    pub fn with_knots(&self, knots: Vec<f64>) -> Result<Curve, NurbsError> {
        Curve::new(
            self.degree,
            knots,
            self.points.clone(),
            self.weights.clone(),
        )
    }

    /// The index of the last control point, `n` in the book.
    fn n(&self) -> usize {
        self.points.len() - 1
    }

    /// Where the parameter runs: from the knot at the degree to the one
    /// after the last control point.
    pub fn domain(&self) -> (f64, f64) {
        (self.knots[self.degree], self.knots[self.n() + 1])
    }

    /// Whether each end of the knot vector is repeated degree + 1 times, so
    /// that the curve starts at its first control point and ends at its last.
    pub fn is_clamped(&self) -> bool {
        let p = self.degree;
        let k = &self.knots;
        let last = k.len() - 1;
        (0..p).all(|i| k[i] == k[p]) && (0..p).all(|i| k[last - i] == k[last - p])
    }

    fn weighted(&self) -> Vec<V4> {
        self.points
            .iter()
            .zip(&self.weights)
            .map(|(p, w)| weigh(*p, *w))
            .collect()
    }

    fn clamp(&self, u: f64) -> f64 {
        let (a, b) = self.domain();
        u.max(a).min(b)
    }

    /// The point at `u`, clamped to the domain.
    pub fn eval(&self, u: f64) -> V3 {
        let u = self.clamp(u);
        let p = self.degree;
        let span = find_span(self.n(), p, u, &self.knots);
        let n = basis_funs(span, u, p, &self.knots);
        let mut sum = [0.0; 4];
        for (j, nj) in n.iter().enumerate() {
            let i = span - p + j;
            let w = self.weights[i] * nj;
            for k in 0..3 {
                sum[k] += self.points[i][k] * w;
            }
            sum[3] += w;
        }
        unweigh(sum)
    }

    /// The point at `u` and its derivatives up to order `d`: `out[k]` is the
    /// `k`-th (A4.2 — the derivatives of the weighted curve, then the
    /// quotient rule, order by order).
    pub fn derivatives(&self, u: f64, d: usize) -> Vec<V3> {
        if d <= 2 && self.degree <= MAX_DEGREE {
            return self.derivatives_fixed(u, d)[..=d].to_vec();
        }
        let u = self.clamp(u);
        let p = self.degree;
        let span = find_span(self.n(), p, u, &self.knots);
        let nders = ders_basis_funs(span, u, p, d, &self.knots);
        let mut a = vec![[0.0; 4]; d + 1];
        for (k, row) in nders.iter().enumerate() {
            for (j, nkj) in row.iter().enumerate() {
                let i = span - p + j;
                let pw = weigh(self.points[i], self.weights[i]);
                for c in 0..4 {
                    a[k][c] += nkj * pw[c];
                }
            }
        }
        let mut out: Vec<V3> = vec![[0.0; 3]; d + 1];
        for k in 0..=d {
            let mut v = [a[k][0], a[k][1], a[k][2]];
            for i in 1..=k {
                let f = binomial(k, i) * a[i][3];
                v = sub(v, scale(out[k - i], f));
            }
            out[k] = scale(v, 1.0 / a[0][3]);
        }
        out
    }

    /// [`derivatives`](Self::derivatives) up to the second, for a degree up
    /// to [`MAX_DEGREE`], with no allocation: the same operations in the
    /// same order, so the same bits. Entries past `d` are nought.
    pub(crate) fn derivatives_fixed(&self, u: f64, d: usize) -> [V3; 3] {
        let u = self.clamp(u);
        let p = self.degree;
        let span = find_span(self.n(), p, u, &self.knots);
        let nders = ders_basis_fixed(span, u, p, d, &self.knots);
        let mut a = [[0.0; 4]; 3];
        for k in 0..=d {
            for j in 0..=p {
                let i = span - p + j;
                let pw = weigh(self.points[i], self.weights[i]);
                for c in 0..4 {
                    a[k][c] += nders[k][j] * pw[c];
                }
            }
        }
        let mut out: [V3; 3] = [[0.0; 3]; 3];
        for k in 0..=d {
            let mut v = [a[k][0], a[k][1], a[k][2]];
            for i in 1..=k {
                let f = binomial(k, i) * a[i][3];
                v = sub(v, scale(out[k - i], f));
            }
            out[k] = scale(v, 1.0 / a[0][3]);
        }
        out
    }

    /// The unit tangent at `u`.
    pub fn tangent(&self, u: f64) -> V3 {
        let d = self.derivatives(u, 1);
        let n = norm(d[1]);
        if n > 1e-300 {
            scale(d[1], 1.0 / n)
        } else {
            [0.0; 3]
        }
    }

    /// The curvature vector at `u`: towards the centre of the osculating
    /// circle, as long as the curvature is large — what a curvature comb
    /// draws. Nought where the curve is straight, or stops.
    pub fn curvature(&self, u: f64) -> V3 {
        let d = self.derivatives(u, 2);
        let speed2 = dot(d[1], d[1]);
        if speed2 <= 1e-300 {
            return [0.0; 3];
        }
        let along = dot(d[2], d[1]) / speed2;
        scale(sub(d[2], scale(d[1], along)), 1.0 / speed2)
    }

    /// The curvature at `u` as a number: one over the radius.
    pub fn curvature_value(&self, u: f64) -> f64 {
        let d = self.derivatives(u, 2);
        let speed = norm(d[1]);
        if speed <= 1e-300 {
            return 0.0;
        }
        norm(cross(d[1], d[2])) / (speed * speed * speed)
    }

    /// Every basis function at `u`, one per control point.
    pub fn basis_at(&self, u: f64) -> Vec<f64> {
        all_basis(self.n(), self.degree, self.clamp(u), &self.knots)
    }

    /// The rational basis at `u`: each control point's share of the point,
    /// its weight included. They add up to one.
    pub fn rational_basis_at(&self, u: f64) -> Vec<f64> {
        let n = self.basis_at(u);
        let total: f64 = n.iter().zip(&self.weights).map(|(n, w)| n * w).sum();
        n.iter()
            .zip(&self.weights)
            .map(|(n, w)| n * w / total)
            .collect()
    }

    /// The de Boor construction at `u`, level by level: the `p + 1`
    /// control points it starts from, then each level of interpolation
    /// down to the single point on the curve. Worked on the weighted points
    /// and shown divided through, which is what a reader sees.
    pub fn de_boor(&self, u: f64) -> Vec<Vec<V3>> {
        let u = self.clamp(u);
        let p = self.degree;
        let k = find_span(self.n(), p, u, &self.knots);
        let pw = self.weighted();
        let mut level: Vec<V4> = (0..=p).map(|j| pw[k - p + j]).collect();
        let mut out = vec![level.iter().map(|x| unweigh(*x)).collect::<Vec<_>>()];
        for r in 1..=p {
            let mut next = Vec::with_capacity(p + 1 - r);
            for j in r..=p {
                let i = k - p + j;
                let den = self.knots[i + p + 1 - r] - self.knots[i];
                let alpha = if den > 0.0 {
                    (u - self.knots[i]) / den
                } else {
                    0.0
                };
                next.push(mix4(level[j - r], level[j - r + 1], alpha));
            }
            out.push(next.iter().map(|x| unweigh(*x)).collect());
            level = next;
        }
        out
    }

    /// How many times `u` is a knot.
    pub fn multiplicity(&self, u: f64) -> usize {
        self.knots.iter().filter(|k| **k == u).count()
    }

    /// The same curve with `u` made a knot once more (Boehm's algorithm, on
    /// the weighted points). The shape does not change.
    pub fn insert_knot(&self, u: f64) -> Result<Curve, NurbsError> {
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
        let pw = self.weighted();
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
        from_weighted(p, knots, &q)
    }

    /// The same curve cut in two at `u`: the piece before and the piece
    /// after, each clamped, which together are the whole.
    pub fn split(&self, u: f64) -> Result<(Curve, Curve), NurbsError> {
        if !self.is_clamped() {
            return Err(NurbsError::NotClamped);
        }
        let (a, b) = self.domain();
        if !(u > a && u < b) {
            return Err(NurbsError::Parameter(u));
        }
        let p = self.degree;
        let mut c = self.clone();
        while c.multiplicity(u) < p {
            c = c.insert_knot(u)?;
        }
        // The first copy of u; the control point before it is on the curve.
        let first = c.knots.iter().position(|k| *k == u).expect("inserted");
        let pw = c.weighted();
        let mut left_knots: Vec<f64> = c.knots[..first].to_vec();
        left_knots.extend(std::iter::repeat_n(u, p + 1));
        let left = from_weighted(p, left_knots, &pw[..first])?;
        let mut right_knots: Vec<f64> = vec![u; p + 1];
        right_knots.extend_from_slice(&c.knots[first + p..]);
        let right = from_weighted(p, right_knots, &pw[first - 1..])?;
        Ok((left, right))
    }

    /// The same curve at degree `degree + by`, as smooth as it was at every
    /// knot: each interior knot gains `by` in multiplicity, and so do the
    /// ends.
    ///
    /// Not Piegl and Tiller's A5.9. The elevated curve is the same curve in
    /// a larger spline space, so it is found **exactly** by interpolating the
    /// weighted curve at the Greville abscissae of that space — where the
    /// collocation matrix is known to be invertible — which is short and
    /// leaves nothing to approximate but rounding.
    pub fn elevate(&self, by: usize) -> Result<Curve, NurbsError> {
        if by == 0 {
            return Ok(self.clone());
        }
        if !self.is_clamped() {
            return Err(NurbsError::NotClamped);
        }
        let p = self.degree;
        let q = p + by;
        let knots = elevated_knots(&self.knots, by);
        let count = knots.len() - q - 1;
        let pw = self.weighted();
        let weighted_at = |u: f64| -> V4 {
            let span = find_span(self.n(), p, u, &self.knots);
            let n = basis_funs(span, u, p, &self.knots);
            let mut sum = [0.0; 4];
            for (j, nj) in n.iter().enumerate() {
                for c in 0..4 {
                    sum[c] += nj * pw[span - p + j][c];
                }
            }
            sum
        };
        let q_points = interpolate(q, &knots, count, weighted_at)?;
        from_weighted(q, knots, &q_points)
    }

    /// The same curve, run the other way: `u` becomes `a + b - u`.
    pub fn reversed(&self) -> Curve {
        let (a, b) = (self.knots[0], self.knots[self.knots.len() - 1]);
        let knots = self.knots.iter().rev().map(|k| a + b - k).collect();
        let mut points = self.points.clone();
        points.reverse();
        let mut weights = self.weights.clone();
        weights.reverse();
        Curve {
            degree: self.degree,
            knots,
            points,
            weights,
        }
    }

    /// Two curves on a common footing: the same degree, and the same knots
    /// once both domains are taken onto [0, 1]. What a Coons patch or a
    /// ruled surface between them needs.
    pub fn compatible(a: &Curve, b: &Curve) -> Result<(Curve, Curve), NurbsError> {
        let degree = a.degree.max(b.degree);
        let mut a = a.elevate(degree - a.degree)?.normalized();
        let mut b = b.elevate(degree - b.degree)?.normalized();
        // Every interior knot of each, as many times, into the other.
        let merge = |to: &mut Curve, from: &Curve| -> Result<(), NurbsError> {
            let mut knots: Vec<f64> =
                from.knots[degree + 1..from.knots.len() - degree - 1].to_vec();
            knots.dedup();
            for k in knots {
                while to.multiplicity(k) < from.multiplicity(k) {
                    *to = to.insert_knot(k)?;
                }
            }
            Ok(())
        };
        let a0 = a.clone();
        merge(&mut a, &b)?;
        merge(&mut b, &a0)?;
        Ok((a, b))
    }

    /// The same curve with its domain taken onto [0, 1].
    pub fn normalized(&self) -> Curve {
        let (a, b) = self.domain();
        let knots = self.knots.iter().map(|k| (k - a) / (b - a)).collect();
        Curve {
            degree: self.degree,
            knots,
            points: self.points.clone(),
            weights: self.weights.clone(),
        }
    }

    /// The same curve on [0, 1] with a weight of one at each end.
    ///
    /// What lets rational curves meet as a Coons patch needs them to: in
    /// homogeneous coordinates a corner is a weighted point, and two curves
    /// ending at one corner have to end at the same weighted point, not
    /// only the same point. Every weight scaled alike changes nothing; one
    /// end's against the other's takes a reparametrization —
    /// `u = s / (c + (1 − c) s)`, a rational linear one, which moves the
    /// curve's parameter along it and not its shape.
    ///
    /// Done exactly, the way [`elevate`](Self::elevate) is: the curve so
    /// reparametrized, multiplied through by its denominator, is a spline of
    /// the same degree on the knots mapped across, and is found by
    /// interpolating it at that space's Greville abscissae.
    pub fn with_unit_end_weights(&self) -> Result<Curve, NurbsError> {
        if !self.is_clamped() {
            return Err(NurbsError::NotClamped);
        }
        let c0 = self.normalized();
        let p = c0.degree;
        let (w0, wn) = (c0.weights[0], c0.weights[c0.weights.len() - 1]);
        // `c` such that c^p · w0 = wn: the start's weight becomes the end's.
        let c = root(wn / w0, p);
        let curve = if c == 1.0 {
            c0
        } else {
            // u = φ(s) = s / D(s), D(s) = c + (1 − c) s; and s = c u / (1 − u + c u).
            let knots: Vec<f64> = c0
                .knots
                .iter()
                .map(|u| {
                    if *u <= 0.0 {
                        0.0
                    } else if *u >= 1.0 {
                        1.0
                    } else {
                        c * u / (1.0 - u + c * u)
                    }
                })
                .collect();
            let pw = c0.weighted();
            let at = |s: f64| -> V4 {
                let d = c + (1.0 - c) * s;
                let u = (s / d).clamp(0.0, 1.0);
                let span = find_span(c0.n(), p, u, &c0.knots);
                let n = basis_funs(span, u, p, &c0.knots);
                let mut sum = [0.0; 4];
                for (j, nj) in n.iter().enumerate() {
                    for k in 0..4 {
                        sum[k] += nj * pw[span - p + j][k];
                    }
                }
                let mut dp = 1.0;
                for _ in 0..p {
                    dp *= d;
                }
                sum.map(|x| x * dp)
            };
            let count = c0.points.len();
            let q_points = interpolate(p, &knots, count, at)?;
            from_weighted(p, knots, &q_points)?
        };
        // And every weight by one figure, so that the ends are one.
        let end = curve.weights[curve.weights.len() - 1];
        let mut out = curve.clone();
        for w in out.weights.iter_mut() {
            *w /= end;
        }
        // What rounding leaves of the two ends' agreement, made exact.
        let n = out.weights.len();
        out.weights[0] = 1.0;
        out.weights[n - 1] = 1.0;
        Ok(out)
    }

    /// The same curve on a finer knot vector: `knots` has every knot this
    /// curve has, at least as many times, and others besides — inserted one
    /// by one. Both on [0, 1].
    pub fn refined_to(&self, knots: &[f64]) -> Result<Curve, NurbsError> {
        let mut out = self.normalized();
        let p = out.degree;
        if knots.len() < p + 2 {
            return Err(NurbsError::Incompatible(
                "a curve and the knots it is refined to",
            ));
        }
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
                "a curve and the knots it is refined to",
            ));
        }
        Ok(out)
    }

    /// Points along the curve at `count` evenly spaced parameters, ends
    /// included.
    pub fn sample(&self, count: usize) -> Vec<V3> {
        let (a, b) = self.domain();
        let count = count.max(2);
        (0..count)
            .map(|i| self.eval(a + (b - a) * i as f64 / (count - 1) as f64))
            .collect()
    }

    /// The Greville abscissae: where each control point "belongs" along the
    /// parameter, the average of the degree knots after it.
    pub fn greville(&self) -> Vec<f64> {
        greville(self.degree, &self.knots, self.points.len())
    }
}

/// The `p`-th root of `x > 0`, by Newton's method: only the four
/// operations, so the same bits on every platform, which `powf` does not
/// promise.
pub(crate) fn root(x: f64, p: usize) -> f64 {
    if p <= 1 || x == 1.0 {
        return x;
    }
    let pf = p as f64;
    let mut y = if x > 1.0 { 1.0 + (x - 1.0) / pf } else { 1.0 };
    for _ in 0..200 {
        let mut yp = 1.0;
        for _ in 0..p - 1 {
            yp *= y;
        }
        let next = ((pf - 1.0) * y + x / yp) / pf;
        if next == y {
            break;
        }
        y = next;
    }
    y
}

/// The knots of several clamped knot vectors on [0, 1] together: every
/// distinct knot, as many times as the most any of them has it — the
/// coarsest vector each of them refines to. Knots within `tolerance` of one
/// already taken are that one.
pub fn merged_knots(degree: usize, lists: &[&[f64]], tolerance: f64) -> Vec<f64> {
    let mut seen: Vec<(f64, usize)> = Vec::new();
    for list in lists {
        let mut i = degree + 1;
        let end = list.len().saturating_sub(degree + 1);
        while i < end {
            let k = list[i];
            let mut m = 0;
            while i < end && list[i] == k {
                m += 1;
                i += 1;
            }
            match seen.iter_mut().find(|(x, _)| (*x - k).abs() <= tolerance) {
                Some(entry) => entry.1 = entry.1.max(m),
                None => seen.push((k, m)),
            }
        }
    }
    seen.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out = vec![0.0; degree + 1];
    for (k, m) in seen {
        out.extend(std::iter::repeat_n(k, m));
    }
    out.extend(std::iter::repeat_n(1.0, degree + 1));
    out
}

/// A curve from weighted points.
pub(crate) fn from_weighted(
    degree: usize,
    knots: Vec<f64>,
    pw: &[V4],
) -> Result<Curve, NurbsError> {
    let points = pw.iter().map(|x| unweigh(*x)).collect();
    let weights = pw.iter().map(|x| x[3]).collect();
    Curve::new(degree, knots, points, weights)
}

/// A clamped knot vector on [0, 1] with evenly spaced interior knots.
pub(crate) fn clamped_uniform(degree: usize, points: usize) -> Vec<f64> {
    let inner = points.saturating_sub(degree + 1);
    let mut knots = vec![0.0; degree + 1];
    for i in 1..=inner {
        knots.push(i as f64 / (inner + 1) as f64);
    }
    knots.extend(std::iter::repeat_n(1.0, degree + 1));
    knots
}

/// The knot vector of a clamped one elevated by `by`: every distinct knot
/// `by` more times.
pub(crate) fn elevated_knots(knots: &[f64], by: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(knots.len() * 2);
    let mut i = 0;
    while i < knots.len() {
        let k = knots[i];
        let mut m = 0;
        while i < knots.len() && knots[i] == k {
            m += 1;
            i += 1;
        }
        out.extend(std::iter::repeat_n(k, m + by));
    }
    out
}

pub(crate) fn greville(degree: usize, knots: &[f64], count: usize) -> Vec<f64> {
    (0..count)
        .map(|i| knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64)
        .collect()
}

/// The weighted control points of degree `degree` on `knots` whose curve
/// passes through `f` at the Greville abscissae.
pub(crate) fn interpolate(
    degree: usize,
    knots: &[f64],
    count: usize,
    f: impl Fn(f64) -> V4,
) -> Result<Vec<V4>, NurbsError> {
    let at = greville(degree, knots, count);
    let n = count - 1;
    let matrix: Vec<Vec<f64>> = at.iter().map(|u| all_basis(n, degree, *u, knots)).collect();
    let rhs: Vec<Vec<f64>> = at.iter().map(|u| f(*u).to_vec()).collect();
    let solved = solve(matrix, rhs).ok_or(NurbsError::Singular)?;
    Ok(solved
        .into_iter()
        .map(|r| [r[0], r[1], r[2], r[3]])
        .collect())
}
