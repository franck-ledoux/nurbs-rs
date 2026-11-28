//! A surface from its four boundary curves (Coons), and a volume from its
//! six boundary surfaces (transfinite interpolation) — rational, exact.
//!
//! ## In homogeneous coordinates
//!
//! The classic Coons patch is a Boolean sum: the surface ruled between two
//! opposite boundaries, plus the one ruled between the other two, less the
//! bilinear patch of the four corners. For rational boundaries the same sum
//! is taken of their **weighted** points `(w x, w y, w z, w)`: each term is
//! a spline in homogeneous space, the sum is one too, and its projection
//! back is a rational surface that passes through all four boundaries —
//! provided the boundaries agree at the corners as weighted points, not
//! only as points. Which is why every boundary curve is first given a
//! weight of one at both ends ([`Curve::with_unit_end_weights`]): two curves
//! meeting at a corner then meet there with the same weight.
//!
//! ## On control points
//!
//! A B-spline space reproduces linear functions, with coefficients the
//! function's values at the space's Greville abscissae. So a ruled term, or
//! the bilinear one, written in the patch's own spline space — the degree
//! and knots of its boundaries — has the boundary control points, blended
//! by the Greville abscissae, as control points: and the whole patch is a
//! blend of control points, exactly, not a fit. The volume is the same
//! construction one dimension up: six ruled terms, less twelve along the
//! edges, plus eight at the corners.

use crate::curve::greville;
use crate::vector::{dot, sub, weigh, V3, V4};
use crate::volume::from_weighted_lattice;
use crate::{Curve, NurbsError, Surface, Volume};

/// How far apart two points meant to be one may be, as a share of how big
/// the shapes are.
const MEET: f64 = 1e-9;

fn gap(a: V3, b: V3) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

/// How big a set of points is, corner to corner of their box — at least 1,
/// so that a tolerance is never nought.
fn size(points: impl Iterator<Item = V3>) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    gap(lo, hi).max(1.0)
}

fn lerp4(a: V4, b: V4, t: f64) -> V4 {
    [0, 1, 2, 3].map(|k| (1.0 - t) * a[k] + t * b[k])
}

/// The knots of a clamped vector taken onto [0, 1].
fn unit_knots(knots: &[f64], degree: usize) -> Vec<f64> {
    let (a, b) = (knots[degree], knots[knots.len() - degree - 1]);
    knots.iter().map(|k| (k - a) / (b - a)).collect()
}

impl Surface {
    /// The Coons patch of four boundary curves, exact for rational ones:
    /// `c0` its side at `v = 0` and `c1` at `v = 1`, both running along
    /// `u` from the side at `u = 0` to the one at `u = 1`; `d0` its side at
    /// `u = 0` and `d1` at `u = 1`, running along `v`. Each pair is put on a
    /// common footing — the higher degree, every knot of either — and every
    /// curve given unit end weights, so any four that meet at their
    /// corners will do.
    pub fn coons(c0: &Curve, c1: &Curve, d0: &Curve, d1: &Curve) -> Result<Surface, NurbsError> {
        let (c0, c1) =
            Curve::compatible(&c0.with_unit_end_weights()?, &c1.with_unit_end_weights()?)?;
        let (d0, d1) =
            Curve::compatible(&d0.with_unit_end_weights()?, &d1.with_unit_end_weights()?)?;
        let first = |c: &Curve| c.points()[0];
        let last = |c: &Curve| c.points()[c.points().len() - 1];
        let scale = size(
            [&c0, &c1, &d0, &d1]
                .into_iter()
                .flat_map(|c| c.points().iter().copied()),
        );
        let corners = [
            (first(&c0), first(&d0)),
            (last(&c0), first(&d1)),
            (first(&c1), last(&d0)),
            (last(&c1), last(&d1)),
        ];
        let worst = corners.iter().map(|(a, b)| gap(*a, *b)).fold(0.0, f64::max);
        if worst > MEET * scale {
            return Err(NurbsError::Apart {
                what: "the corners of a Coons patch",
                gap: worst,
            });
        }
        let (p, q) = (c0.degree(), d0.degree());
        let (m, n) = (c0.points().len(), d0.points().len());
        let xi = greville(p, c0.knots(), m);
        let eta = greville(q, d0.knots(), n);
        let w = |c: &Curve, i: usize| weigh(c.points()[i], c.weights()[i]);
        // The corners as weighted points, weight one each.
        let (p00, p10, p01, p11) = (
            weigh(first(&c0), 1.0),
            weigh(last(&c0), 1.0),
            weigh(first(&c1), 1.0),
            weigh(last(&c1), 1.0),
        );
        let mut grid: Vec<Vec<V4>> = Vec::with_capacity(m);
        for i in 0..m {
            let mut row = Vec::with_capacity(n);
            for j in 0..n {
                let ruled_v = lerp4(w(&c0, i), w(&c1, i), eta[j]);
                let ruled_u = lerp4(w(&d0, j), w(&d1, j), xi[i]);
                let bilinear = lerp4(lerp4(p00, p10, xi[i]), lerp4(p01, p11, xi[i]), eta[j]);
                row.push([0, 1, 2, 3].map(|k| ruled_v[k] + ruled_u[k] - bilinear[k]));
            }
            grid.push(row);
        }
        from_weighted_grid([p, q], [c0.knots().to_vec(), d0.knots().to_vec()], &grid)
    }
}

/// A surface from weighted points.
fn from_weighted_grid(
    degree: [usize; 2],
    knots: [Vec<f64>; 2],
    grid: &[Vec<V4>],
) -> Result<Surface, NurbsError> {
    let points = grid
        .iter()
        .map(|row| {
            row.iter()
                .map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]])
                .collect()
        })
        .collect();
    let weights = grid
        .iter()
        .map(|row| row.iter().map(|x| x[3]).collect())
        .collect();
    Surface::new(degree, knots, points, weights)
}

impl Volume {
    /// The transfinite interpolation of six boundary surfaces, exact for
    /// rational ones — the volume whose six faces they are: in order the
    /// faces at `u = 0` and `u = 1`, each parametrized by `(v, w)`; at
    /// `v = 0` and `v = 1`, by `(u, w)`; at `w = 0` and `w = 1`, by `(u, v)`.
    ///
    /// They have to fit together already: the same degree and knots along
    /// each direction they share, and each of the twelve edges the same
    /// weighted points in the two faces that meet along it — which is what
    /// six [Coons patches](Surface::coons) of twelve shared edges are.
    pub fn tfi(faces: [&Surface; 6]) -> Result<Volume, NurbsError> {
        let [fu0, fu1, fv0, fv1, fw0, fw1] = faces;
        // The degree and knots of each direction, from the faces it runs
        // across, the same everywhere.
        let along =
            |s: &Surface, d: usize| (s.degree()[d], unit_knots(s.knots()[d], s.degree()[d]));
        let u = along(fv0, 0);
        let v = along(fu0, 0);
        let w = along(fu0, 1);
        let agree = [
            along(fv1, 0) == u && along(fw0, 0) == u && along(fw1, 0) == u,
            along(fu1, 0) == v && along(fw0, 1) == v && along(fw1, 1) == v,
            along(fu1, 1) == w && along(fv0, 1) == w && along(fv1, 1) == w,
        ];
        if agree.iter().any(|a| !a) {
            return Err(NurbsError::Incompatible("the six faces of a volume"));
        }
        let (p, q, r) = (u.0, v.0, w.0);
        let counts = [
            fv0.points().len(),
            fu0.points().len(),
            fu0.points()[0].len(),
        ];
        let [nu, nv, nw] = counts;
        let at = |s: &Surface, a: usize, b: usize| weigh(s.points()[a][b], s.weights()[a][b]);
        // Every edge, as two faces have it, has to be the same.
        let scale = size(
            faces
                .iter()
                .flat_map(|s| s.points().iter().flatten().copied()),
        );
        let mut worst = 0.0f64;
        let mut check = |x: V4, y: V4| {
            let d = [0, 1, 2, 3].map(|k| x[k] - y[k]);
            worst = worst.max((d[0] * d[0] + d[1] * d[1] + d[2] * d[2] + d[3] * d[3]).sqrt());
        };
        for k in 0..nw {
            check(at(fu0, 0, k), at(fv0, 0, k));
            check(at(fu0, nv - 1, k), at(fv1, 0, k));
            check(at(fu1, 0, k), at(fv0, nu - 1, k));
            check(at(fu1, nv - 1, k), at(fv1, nu - 1, k));
        }
        for j in 0..nv {
            check(at(fu0, j, 0), at(fw0, 0, j));
            check(at(fu0, j, nw - 1), at(fw1, 0, j));
            check(at(fu1, j, 0), at(fw0, nu - 1, j));
            check(at(fu1, j, nw - 1), at(fw1, nu - 1, j));
        }
        for i in 0..nu {
            check(at(fv0, i, 0), at(fw0, i, 0));
            check(at(fv0, i, nw - 1), at(fw1, i, 0));
            check(at(fv1, i, 0), at(fw0, i, nv - 1));
            check(at(fv1, i, nw - 1), at(fw1, i, nv - 1));
        }
        if worst > MEET * scale {
            return Err(NurbsError::Apart {
                what: "the edges of a volume's faces",
                gap: worst,
            });
        }
        let xi = greville(p, &u.1, nu);
        let eta = greville(q, &v.1, nv);
        let zeta = greville(r, &w.1, nw);
        let end = |t: f64, side: usize| if side == 0 { 1.0 - t } else { t };
        let mut lattice: Vec<V4> = Vec::with_capacity(nu * nv * nw);
        for i in 0..nu {
            for j in 0..nv {
                for k in 0..nw {
                    let (a, b, c) = (xi[i], eta[j], zeta[k]);
                    let mut acc = [0.0; 4];
                    let mut add = |x: V4, f: f64| {
                        for e in 0..4 {
                            acc[e] += f * x[e];
                        }
                    };
                    // The six faces.
                    add(at(fu0, j, k), 1.0 - a);
                    add(at(fu1, j, k), a);
                    add(at(fv0, i, k), 1.0 - b);
                    add(at(fv1, i, k), b);
                    add(at(fw0, i, j), 1.0 - c);
                    add(at(fw1, i, j), c);
                    // Less the twelve edges, each counted twice above.
                    for (su, fu) in [(0, fu0), (1, fu1)] {
                        for (sv, jv) in [(0, 0), (1, nv - 1)] {
                            add(at(fu, jv, k), -end(a, su) * end(b, sv));
                        }
                        for (sw, kw) in [(0, 0), (1, nw - 1)] {
                            add(at(fu, j, kw), -end(a, su) * end(c, sw));
                        }
                    }
                    for (sv, fv) in [(0, fv0), (1, fv1)] {
                        for (sw, kw) in [(0, 0), (1, nw - 1)] {
                            add(at(fv, i, kw), -end(b, sv) * end(c, sw));
                        }
                    }
                    // Plus the eight corners, taken away once too often.
                    for (su, fu) in [(0, fu0), (1, fu1)] {
                        for (sv, jv) in [(0, 0), (1, nv - 1)] {
                            for (sw, kw) in [(0, 0), (1, nw - 1)] {
                                add(at(fu, jv, kw), end(a, su) * end(b, sv) * end(c, sw));
                            }
                        }
                    }
                    lattice.push(acc);
                }
            }
        }
        from_weighted_lattice([p, q, r], [u.1, v.1, w.1], counts, &lattice)
    }
}
