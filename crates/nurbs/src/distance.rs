//! The nearest points of two shapes — a point, a curve or a surface each —
//! and how far apart two shapes are at their worst, the Hausdorff distance.
//!
//! ## One search for all of them
//!
//! Each shape is a map from its parameters — none for a point, one for a
//! curve, two for a surface — to space. The squared distance between a
//! point of one and a point of the other is a function of at most four
//! parameters, and its minimum is found the same way whatever the pair:
//!
//! 1. **Seeds.** Both shapes are sampled on a fixed grid of parameters, and
//!    the closest pairs of samples — a handful, spread apart — are where
//!    the search starts. Fixed, so the answer is the same every time.
//! 2. **Newton, damped and bounded.** The squared distance is minimised
//!    with its true Hessian — the shapes' first derivatives, and their
//!    second ones against the gap: without them, Gauss–Newton, a point more
//!    than a radius off a curved shape overshoots at every step, and creeps
//!    to within 1e-10 instead of landing. Each step has a Levenberg–Marquardt
//!    damping, is clamped to the parameters' domain, and is kept only if it
//!    brings the points closer. A parameter at the edge of its domain with the
//!    gradient pushing it out is held there, which is how a minimum on the
//!    boundary — an end of a curve, an edge of a surface — is found.
//!
//! The best of the seeds' answers wins, the first of equals.
//!
//! What a sampling cannot promise: two shapes that come close only in a
//! feature smaller than the sampling — a hairpin narrower than the gap
//! between samples — can be missed. The samples are fine enough for any
//! shape a person draws; for a pathological one, refine it first.
//!
//! ## Hausdorff
//!
//! The one-sided Hausdorff distance from `A` to `B` is the farthest any
//! point of `A` is from `B`. It is estimated by projecting a fine sampling
//! of `A` onto `B` and taking the largest: a lower bound that approaches the
//! true value as the sampling does. The symmetric one is the larger of the
//! two one-sided ones.

use crate::linalg::solve;
use crate::vector::{dot, sub, V3};
use crate::{Curve, Surface};

/// The nearest points of two shapes.
#[derive(Clone, Debug, PartialEq)]
pub struct Closest {
    /// How far apart they are.
    pub distance: f64,
    /// The parameters of the nearest point of the first: none for a point,
    /// `[t]` for a curve, `[u, v]` for a surface.
    pub first: Vec<f64>,
    /// The same for the second.
    pub second: Vec<f64>,
    /// The nearest point of the first.
    pub on_first: V3,
    /// The nearest point of the second.
    pub on_second: V3,
}

/// A shape, as a map from its parameters to space.
#[derive(Clone, Copy, Debug)]
pub enum Shape<'a> {
    Point(V3),
    Curve(&'a Curve),
    Surface(&'a Surface),
}

impl Shape<'_> {
    fn dims(&self) -> usize {
        match self {
            Shape::Point(_) => 0,
            Shape::Curve(_) => 1,
            Shape::Surface(_) => 2,
        }
    }

    fn bounds(&self) -> Vec<(f64, f64)> {
        match self {
            Shape::Point(_) => vec![],
            Shape::Curve(c) => vec![c.domain()],
            Shape::Surface(s) => s.domain().to_vec(),
        }
    }

    /// The point at `x`, its derivative along each parameter, and — when
    /// `order` is two — its second derivatives, `[i][j]` along `i` and `j`:
    /// in arrays, evaluated once, with no allocation for the degrees most
    /// shapes have. The same bits as [`at`](Self::at) and
    /// [`second`](Self::second) give.
    fn local(&self, x: &[f64], order: usize) -> (V3, [V3; 2], [[V3; 2]; 2]) {
        let zero = [0.0; 3];
        match self {
            Shape::Point(p) => (*p, [zero; 2], [[zero; 2]; 2]),
            Shape::Curve(c) if c.degree() <= crate::basis::MAX_DEGREE => {
                let d = c.derivatives_fixed(x[0], order);
                (d[0], [d[1], zero], [[d[2], zero], [zero; 2]])
            }
            Shape::Surface(s) if s.fixed() => {
                let d = s.derivatives_fixed(x[0], x[1], order);
                (
                    d[0][0],
                    [d[1][0], d[0][1]],
                    [[d[2][0], d[1][1]], [d[1][1], d[0][2]]],
                )
            }
            _ => {
                let (p, first) = self.at(x);
                let mut d1 = [zero; 2];
                for (i, v) in first.into_iter().enumerate() {
                    d1[i] = v;
                }
                let mut d2 = [[zero; 2]; 2];
                if order >= 2 {
                    for (i, row) in self.second(x).into_iter().enumerate() {
                        for (j, v) in row.into_iter().enumerate() {
                            d2[i][j] = v;
                        }
                    }
                }
                (p, d1, d2)
            }
        }
    }

    /// The point at `x`, and its derivative along each parameter.
    fn at(&self, x: &[f64]) -> (V3, Vec<V3>) {
        match self {
            Shape::Point(p) => (*p, vec![]),
            Shape::Curve(c) => {
                let d = c.derivatives(x[0], 1);
                (d[0], vec![d[1]])
            }
            Shape::Surface(s) => {
                let d = s.derivatives(x[0], x[1], 1);
                (d[0][0], vec![d[1][0], d[0][1]])
            }
        }
    }

    /// The second derivatives at `x`, `[i][j]` along parameters `i` and `j`.
    fn second(&self, x: &[f64]) -> Vec<Vec<V3>> {
        match self {
            Shape::Point(_) => vec![],
            Shape::Curve(c) => vec![vec![c.derivatives(x[0], 2)[2]]],
            Shape::Surface(s) => {
                let d = s.derivatives(x[0], x[1], 2);
                vec![vec![d[2][0], d[1][1]], vec![d[1][1], d[0][2]]]
            }
        }
    }

    /// Parameters on a fixed grid, `per` along each direction.
    fn grid(&self, per: usize) -> Vec<Vec<f64>> {
        let at = |(a, b): (f64, f64), i: usize| a + (b - a) * i as f64 / (per - 1) as f64;
        match self.bounds().as_slice() {
            [] => vec![vec![]],
            [d] => (0..per).map(|i| vec![at(*d, i)]).collect(),
            [du, dv] => (0..per)
                .flat_map(|i| (0..per).map(move |j| vec![at(*du, i), at(*dv, j)]))
                .collect(),
            _ => unreachable!("a shape has at most two parameters"),
        }
    }

    /// How finely to sample it when looking for seeds.
    fn seeding(&self) -> usize {
        match self {
            Shape::Point(_) => 1,
            Shape::Curve(c) => (8 * c.points().len()).clamp(64, 256),
            Shape::Surface(s) => {
                let n = s.points().len().max(s.points()[0].len());
                (4 * n).clamp(24, 48)
            }
        }
    }
}

/// How many of the closest pairs of samples a search starts from.
const SEEDS: usize = 8;

/// The nearest points of two shapes.
pub fn closest(a: Shape<'_>, b: Shape<'_>) -> Closest {
    let (ga, gb) = (a.grid(a.seeding()), b.grid(b.seeding()));
    let pa: Vec<V3> = ga.iter().map(|x| a.at(x).0).collect();
    let pb: Vec<V3> = gb.iter().map(|x| b.at(x).0).collect();
    let mut pairs: Vec<(f64, usize, usize)> = Vec::with_capacity(pa.len() * pb.len());
    for (i, p) in pa.iter().enumerate() {
        for (j, q) in pb.iter().enumerate() {
            let d = sub(*p, *q);
            pairs.push((dot(d, d), i, j));
        }
    }
    pairs.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
    // The closest pairs, each far enough in parameter from the ones already
    // taken that it is not the same valley twice.
    let spread = |x: &[f64], y: &[f64], bounds: &[(f64, f64)], per: usize| {
        x.iter()
            .zip(y)
            .zip(bounds)
            .any(|((x, y), (lo, hi))| (x - y).abs() > 2.0 * (hi - lo) / (per - 1).max(1) as f64)
    };
    let (ba, bb) = (a.bounds(), b.bounds());
    let mut seeds: Vec<(usize, usize)> = Vec::with_capacity(SEEDS);
    for (_, i, j) in &pairs {
        if seeds.len() == SEEDS {
            break;
        }
        // And not the same two points of space under other parameters: the
        // apex of a cone, the pole of a sphere, is a whole row of samples,
        // and eight seeds there are one seed — where, besides, the
        // parameter along the row says nothing.
        let same = |p: V3, q: V3| {
            let d = sub(p, q);
            dot(d, d) <= 1e-24 * (1.0 + dot(p, p))
        };
        let apart = seeds.iter().all(|(si, sj)| {
            (spread(&ga[*i], &ga[*si], &ba, a.seeding())
                || spread(&gb[*j], &gb[*sj], &bb, b.seeding()))
                && !(same(pa[*i], pa[*si]) && same(pb[*j], pb[*sj]))
        });
        if apart {
            seeds.push((*i, *j));
        }
    }
    let mut best: Option<Closest> = None;
    for (i, j) in seeds {
        let found = refine(a, b, ga[i].clone(), gb[j].clone());
        if best.as_ref().is_none_or(|b| found.distance < b.distance) {
            best = Some(found);
        }
    }
    best.expect("at least one seed")
}

/// Damped, bounded Gauss–Newton from one seed.
fn refine(a: Shape<'_>, b: Shape<'_>, xa: Vec<f64>, xb: Vec<f64>) -> Closest {
    let (na, nb) = (a.dims(), b.dims());
    let bounds: Vec<(f64, f64)> = a.bounds().into_iter().chain(b.bounds()).collect();
    let k = na + nb;
    let mut x: Vec<f64> = xa.into_iter().chain(xb).collect();
    // Each shape evaluated as far as needed and no further: the point
    // alone for a trial step, its first derivatives for the slope, and
    // both orders once per step for the Newton system.
    let gap = |x: &[f64]| -> (V3, V3, f64) {
        let (p, _, _) = a.local(&x[..na], 0);
        let (q, _, _) = b.local(&x[na..], 0);
        let d = sub(p, q);
        (p, q, dot(d, d))
    };
    // The gradient of the squared distance, held components left out: what
    // still says which way is closer once the squared distance itself has
    // stopped changing in its last digit.
    let slope_of = |x: &[f64], p: V3, da: &[V3], q: V3, db: &[V3]| -> f64 {
        let r = sub(p, q);
        let mut sum = 0.0;
        for (i, c) in da.iter().chain(db.iter()).enumerate() {
            let gi = if i < na { dot(*c, r) } else { -dot(*c, r) };
            let (lo, hi) = bounds[i];
            let held = (x[i] <= lo && gi > 0.0) || (x[i] >= hi && gi < 0.0);
            if !held {
                sum += gi * gi;
            }
        }
        sum
    };
    let slope = |x: &[f64]| -> f64 {
        let (p, da, _) = a.local(&x[..na], 1);
        let (q, db, _) = b.local(&x[na..], 1);
        slope_of(x, p, &da[..na], q, &db[..nb])
    };
    let (_, _, mut f) = gap(&x);
    let mut lambda = 1e-3;
    for _ in 0..200 {
        if k == 0 || f == 0.0 {
            break;
        }
        let (p, da, sa) = a.local(&x[..na], 2);
        let (q, db, sb) = b.local(&x[na..], 2);
        let r = sub(p, q);
        // The slope here, worked out when a step needs it and then kept.
        let mut slope_here: Option<f64> = None;
        // The Jacobian of the gap: the first shape's derivatives, and the
        // second's negated.
        let jac: Vec<V3> = da[..na]
            .iter()
            .copied()
            .chain(db[..nb].iter().map(|v| [-v[0], -v[1], -v[2]]))
            .collect();
        let g: Vec<f64> = jac.iter().map(|c| dot(*c, r)).collect();
        // Held at a bound the gradient pushes it past.
        let free: Vec<usize> = (0..k)
            .filter(|&i| {
                let (lo, hi) = bounds[i];
                !((x[i] <= lo && g[i] > 0.0) || (x[i] >= hi && g[i] < 0.0))
            })
            .collect();
        if free.is_empty() {
            break;
        }
        // The Hessian of half the squared distance: JᵀJ, and the second
        // derivatives against the gap — the first shape's, and the
        // second's negated. Nothing across: each point moves on its own.
        let curvature = |i: usize, j: usize| -> f64 {
            if i < na && j < na {
                dot(sa[i][j], r)
            } else if i >= na && j >= na {
                -dot(sb[i - na][j - na], r)
            } else {
                0.0
            }
        };
        let h: Vec<Vec<f64>> = free
            .iter()
            .map(|&i| {
                free.iter()
                    .map(|&j| dot(jac[i], jac[j]) + curvature(i, j))
                    .collect()
            })
            .collect();
        // Damped against JᵀJ's diagonal, which is never negative: the full
        // Hessian is, away from a minimum.
        let scale: Vec<f64> = free.iter().map(|&i| dot(jac[i], jac[i])).collect();
        let trace: f64 = scale.iter().sum::<f64>().max(1e-300);
        let mut accepted = false;
        let mut moved = 0.0f64;
        for _ in 0..30 {
            let mut damped = h.clone();
            for (i, row) in damped.iter_mut().enumerate() {
                row[i] += lambda * (scale[i] + 1e-12 * trace);
            }
            let rhs: Vec<Vec<f64>> = free.iter().map(|&i| vec![-g[i]]).collect();
            let Some(step) = solve(damped, rhs) else {
                lambda *= 4.0;
                continue;
            };
            let mut trial = x.clone();
            for (s, &i) in step.iter().zip(&free) {
                let (lo, hi) = bounds[i];
                trial[i] = (x[i] + s[0]).max(lo).min(hi);
            }
            let (pt, qt, ft) = gap(&trial);
            // Closer; or, at the bottom of the valley where the squared
            // distance no longer changes in its last digits, no farther and
            // flatter. A squared distance alone pins its minimum down only
            // to the square root of the precision: about 1e-8.
            //
            // "No farther" up to the rounding of the squared distance
            // itself: each point is good to an epsilon of its size, and the
            // gap between them to that — far more than an epsilon of the
            // gap when the two are close together.
            let size = dot(pt, pt).max(dot(qt, qt)).sqrt();
            let noise = 8.0 * f64::EPSILON * (f + size * f.sqrt());
            // The slopes only when they decide it: not for a step that is
            // plainly closer.
            let flatter = ft >= f
                && ft <= f + noise
                && slope(&trial)
                    < *slope_here.get_or_insert_with(|| slope_of(&x, p, &da[..na], q, &db[..nb]));
            if ft < f || flatter {
                moved = trial
                    .iter()
                    .zip(&x)
                    .zip(&bounds)
                    .map(|((t, x), (lo, hi))| (t - x).abs() / (hi - lo).max(1e-300))
                    .fold(0.0, f64::max);
                x = trial;
                f = ft;
                lambda = (lambda / 3.0).max(1e-12);
                accepted = true;
                break;
            }
            lambda *= 4.0;
        }
        if !accepted || moved <= 1e-15 {
            break;
        }
    }
    let (p, q, f) = gap(&x);
    Closest {
        distance: f.sqrt(),
        first: x[..na].to_vec(),
        second: x[na..].to_vec(),
        on_first: p,
        on_second: q,
    }
}

/// The nearest points of two shapes, the search started from the seeds
/// given — each the parameters of the first shape and of the second —
/// rather than from a sampling of both: for a caller that already knows
/// roughly where they are, from a tessellation, at a fraction of the cost.
/// The best of the seeds' answers wins, the first of equals.
///
/// It finds the minimum the seeds lead to, and only that: seeds from far
/// away find a minimum far away. With no seeds, it is [`closest`].
pub fn closest_from(a: Shape<'_>, b: Shape<'_>, seeds: &[(Vec<f64>, Vec<f64>)]) -> Closest {
    let mut best: Option<Closest> = None;
    for (xa, xb) in seeds {
        let found = refine(a, b, clamp(&a, xa), clamp(&b, xb));
        if best.as_ref().is_none_or(|b| found.distance < b.distance) {
            best = Some(found);
        }
    }
    best.unwrap_or_else(|| closest(a, b))
}

/// Parameters held inside a shape's domain.
fn clamp(shape: &Shape<'_>, x: &[f64]) -> Vec<f64> {
    shape
        .bounds()
        .iter()
        .zip(x)
        .map(|((lo, hi), v)| v.max(*lo).min(*hi))
        .collect()
}

impl Curve {
    /// The point of the curve nearest `p`: its parameter, the point, and
    /// how far it is.
    pub fn project(&self, p: V3) -> (f64, V3, f64) {
        let c = closest(Shape::Curve(self), Shape::Point(p));
        (c.first[0], c.on_first, c.distance)
    }

    /// The same, the search started from these parameters instead of a
    /// sampling of the whole curve: see [`closest_from`].
    pub fn project_from(&self, p: V3, seeds: &[f64]) -> (f64, V3, f64) {
        let seeds: Vec<_> = seeds.iter().map(|&t| (vec![t], vec![])).collect();
        let c = closest_from(Shape::Curve(self), Shape::Point(p), &seeds);
        (c.first[0], c.on_first, c.distance)
    }
}

impl Surface {
    /// The point of the surface nearest `p`: its parameters, the point, and
    /// how far it is.
    pub fn project(&self, p: V3) -> ([f64; 2], V3, f64) {
        let c = closest(Shape::Surface(self), Shape::Point(p));
        ([c.first[0], c.first[1]], c.on_first, c.distance)
    }

    /// The same, the search started from these parameters instead of a
    /// sampling of the whole surface: see [`closest_from`].
    pub fn project_from(&self, p: V3, seeds: &[[f64; 2]]) -> ([f64; 2], V3, f64) {
        let seeds: Vec<_> = seeds.iter().map(|uv| (uv.to_vec(), vec![])).collect();
        let c = closest_from(Shape::Surface(self), Shape::Point(p), &seeds);
        ([c.first[0], c.first[1]], c.on_first, c.distance)
    }
}

/// The nearest points of two curves.
pub fn curve_curve(a: &Curve, b: &Curve) -> Closest {
    closest(Shape::Curve(a), Shape::Curve(b))
}

/// The nearest points of a curve and a surface.
pub fn curve_surface(a: &Curve, b: &Surface) -> Closest {
    closest(Shape::Curve(a), Shape::Surface(b))
}

/// The nearest points of two surfaces.
pub fn surface_surface(a: &Surface, b: &Surface) -> Closest {
    closest(Shape::Surface(a), Shape::Surface(b))
}

/// How far the farthest point of `a` is from `b`, estimated from `samples`
/// points of `a` along each of its parameters: a lower bound that
/// approaches the true value as `samples` grows.
pub fn hausdorff_from(a: Shape<'_>, b: Shape<'_>, samples: usize) -> f64 {
    a.grid(samples.max(2))
        .iter()
        .map(|x| closest(Shape::Point(a.at(x).0), b).distance)
        .fold(0.0, f64::max)
}

/// The Hausdorff distance between two shapes: the larger of the two
/// one-sided ones.
pub fn hausdorff(a: Shape<'_>, b: Shape<'_>, samples: usize) -> f64 {
    hausdorff_from(a, b, samples).max(hausdorff_from(b, a, samples))
}
