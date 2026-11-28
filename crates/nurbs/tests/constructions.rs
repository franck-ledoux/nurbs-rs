//! What curved blocks are built from — unit end weights, knot vectors
//! merged and refined, least-squares fits, Coons patches, transfinite
//! volumes — held to closed forms.

use nurbs::shapes::{arc, line};
use nurbs::{merged_knots, Curve, NurbsError, Surface, Volume};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

fn norm(a: [f64; 3]) -> f64 {
    apart(a, [0.0; 3])
}

/// How far the farthest of `samples` points of `a` is from `b`.
fn off(a: &Curve, b: &Curve, samples: usize) -> f64 {
    a.sample(samples)
        .into_iter()
        .map(|p| b.project(p).2)
        .fold(0.0, f64::max)
}

/// The great-circle arc of the unit sphere from `a` to `b`, exactly: a
/// rational quadratic, its middle weight the cosine of half the angle.
fn great(a: [f64; 3], b: [f64; 3]) -> Curve {
    let (a, b) = (a.map(|x| x / norm(a)), b.map(|x| x / norm(b)));
    let m = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
    let half = (norm(m) / 2.0).min(1.0); // cos(θ / 2)
    let mid = m.map(|x| x / norm(m) / half);
    Curve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![a, mid, b],
        vec![1.0, half, 1.0],
    )
    .unwrap()
}

// --- unit end weights, knots --------------------------------------------------

#[test]
fn unit_end_weights_leave_a_rational_curve_where_it_was() {
    let curves = [
        Curve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 0.5, 1.0]],
            vec![2.0, 1.2, 0.5],
        )
        .unwrap(),
        Curve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0],
            vec![
                [0.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [2.0, -1.0, 0.5],
                [3.0, 0.0, 1.0],
                [4.0, 1.0, 0.0],
                [5.0, 0.0, 0.0],
            ],
            vec![0.3, 1.7, 0.9, 2.2, 1.1, 4.0],
        )
        .unwrap(),
    ];
    for c in &curves {
        let d = c.with_unit_end_weights().unwrap();
        let w = d.weights();
        assert_eq!((w[0], w[w.len() - 1]), (1.0, 1.0));
        assert_eq!(d.domain(), (0.0, 1.0));
        assert_eq!(d.degree(), c.degree());
        assert!(apart(d.eval(0.0), c.eval(c.domain().0)) < 1e-12);
        assert!(apart(d.eval(1.0), c.eval(c.domain().1)) < 1e-12);
        assert!(off(c, &d, 200) < 1e-11, "{}", off(c, &d, 200));
        assert!(off(&d, c, 200) < 1e-11, "{}", off(&d, c, 200));
    }
}

#[test]
fn merged_knots_refine_both_curves_without_moving_them() {
    let a = Curve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0, 1.0],
        (0..6)
            .map(|i| [i as f64, (i * i % 3) as f64, 0.0])
            .collect(),
        vec![1.0; 6],
    )
    .unwrap();
    let b = Curve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.8, 1.0, 1.0, 1.0, 1.0],
        (0..7).map(|i| [0.0, i as f64, (i % 2) as f64]).collect(),
        vec![1.0, 2.0, 1.0, 0.5, 1.0, 1.5, 1.0],
    )
    .unwrap();
    let knots = merged_knots(3, &[a.knots(), b.knots()], 1e-12);
    assert_eq!(
        knots,
        vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 0.8, 1.0, 1.0, 1.0, 1.0]
    );
    for c in [&a, &b] {
        let r = c.refined_to(&knots).unwrap();
        assert_eq!(r.knots(), &knots[..]);
        assert!(off(c, &r, 100) < 1e-12 && off(&r, c, 100) < 1e-12);
    }
    // Knots it does not have all of are refused, not guessed at.
    assert!(matches!(
        a.refined_to(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        Err(NurbsError::Incompatible(_))
    ));
}

// --- fitting -------------------------------------------------------------------

#[test]
fn a_fit_to_a_quarter_circle_closes_in_as_the_degree_rises() {
    let circle = arc([0.0; 3], X, Y, 1.0, 1).unwrap();
    let dense = circle.sample(400);
    // Chord-length parameters.
    let mut params = vec![0.0];
    for w in dense.windows(2) {
        params.push(params[params.len() - 1] + apart(w[0], w[1]));
    }
    let total = params[params.len() - 1];
    let params: Vec<f64> = params.iter().map(|t| t / total).collect();
    let mut last = f64::INFINITY;
    for degree in 2..=7 {
        let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let tangents = Some([Y, [-1.0, 0.0, 0.0]]);
        let fit = Curve::fit(degree, knots, &params, &dense, tangents).unwrap();
        assert!(
            apart(fit.eval(0.0), X) < 1e-14 && apart(fit.eval(1.0), Y) < 1e-14,
            "ends exact"
        );
        let worst = fit
            .sample(1000)
            .iter()
            .map(|p| (norm(*p) - 1.0).abs())
            .fold(0.0, f64::max);
        // Leaving its ends along the circle's tangents, from four control
        // points up: at degree 2 there is none between the ends' to hold.
        if degree >= 3 {
            let (t0, t1) = (fit.tangent(0.0), fit.tangent(1.0));
            assert!(
                apart(t0, Y) < 1e-12 && apart(t1, [-1.0, 0.0, 0.0]) < 1e-12,
                "degree {degree}: {t0:?}, {t1:?}"
            );
        }
        assert!(worst < last, "degree {degree}: {worst:e} after {last:e}");
        last = worst;
    }
    assert!(last < 1e-7, "degree 7 within {last:e}");
}

// --- Coons ---------------------------------------------------------------------

#[test]
fn the_coons_patch_of_two_arcs_and_two_radii_is_the_annulus_between_them() {
    // Radii 1 to 2, a quarter turn: arcs exact, rational, weights √2/2.
    let (r0, r1) = (1.0, 2.0);
    let inner = arc([0.0; 3], X, Y, r0, 1).unwrap();
    let outer = arc([0.0; 3], X, Y, r1, 1).unwrap();
    let start = line([r0, 0.0, 0.0], [r1, 0.0, 0.0]);
    let end = line([0.0, r0, 0.0], [0.0, r1, 0.0]);
    // Along u the arcs (v = 0 the inner), along v the radii.
    let s = Surface::coons(&inner, &outer, &start, &end).unwrap();
    for i in 0..=20 {
        for j in 0..=20 {
            let (u, v) = (i as f64 / 20.0, j as f64 / 20.0);
            let p = s.eval(u, v);
            let r = norm(p);
            assert!(r >= r0 - 1e-12 && r <= r1 + 1e-12, "({u}, {v}): radius {r}");
            // Straight out from the inner arc's point at u, as far as v says.
            let on = inner.eval(u);
            let along = on.map(|x| x * (r0 + (r1 - r0) * v) / r0);
            assert!(
                apart(p, along) < 1e-12,
                "({u}, {v}): {p:?} should be {along:?}"
            );
        }
    }
}

#[test]
fn the_coons_patch_of_four_arcs_passes_through_all_four() {
    // A "square" of the unit sphere: great circles between the corners of
    // the cube's top face — rational, and weighted differently along each.
    let c = |x: f64, y: f64| [x, y, 1.0];
    let (a, b, cc, d) = (c(-1.0, -1.0), c(1.0, -1.0), c(1.0, 1.0), c(-1.0, 1.0));
    let (s0, s1, t0, t1) = (great(a, b), great(d, cc), great(a, d), great(b, cc));
    let s = Surface::coons(&s0, &s1, &t0, &t1).unwrap();
    // Each side is its curve, point for point — reparametrized, not moved.
    let side = |f: &dyn Fn(f64) -> [f64; 3], curve: &Curve| {
        (0..=100)
            .map(|k| curve.project(f(k as f64 / 100.0)).2)
            .fold(0.0, f64::max)
    };
    assert!(side(&|t| s.eval(t, 0.0), &s0) < 1e-12);
    assert!(side(&|t| s.eval(t, 1.0), &s1) < 1e-12);
    assert!(side(&|t| s.eval(0.0, t), &t0) < 1e-12);
    assert!(side(&|t| s.eval(1.0, t), &t1) < 1e-12);
    // And inside it is not the sphere: a Coons patch knows its boundary only.
    let sag = 1.0 - norm(s.eval(0.5, 0.5));
    assert!(sag > 1e-3, "the middle {sag} inside the sphere");
}

/// The same arc with its weights `(c² w0, c w1, w2)`: the same curve, run
/// at another pace, its end weights no longer equal.
fn repaced(arc: &Curve, c: f64) -> Curve {
    let w = arc.weights();
    Curve::new(
        2,
        arc.knots().to_vec(),
        arc.points().to_vec(),
        vec![c * c * w[0], c * w[1], w[2]],
    )
    .unwrap()
}

#[test]
fn the_coons_patch_of_arcs_with_unequal_end_weights_still_passes_through_them() {
    // Two sides weighted 4 at one end and 1 at the other: as weighted
    // points they meet the sides beside them nowhere, until each is given
    // unit end weights.
    let c = |x: f64, y: f64| [x, y, 1.0];
    let (a, b, cc, d) = (c(-1.0, -1.0), c(1.0, -1.0), c(1.0, 1.0), c(-1.0, 1.0));
    let (s0, s1) = (repaced(&great(a, b), 2.0), repaced(&great(d, cc), 0.5));
    let (t0, t1) = (great(a, d), repaced(&great(b, cc), 3.0));
    assert!(s0.weights()[0] != s0.weights()[2]);
    let s = Surface::coons(&s0, &s1, &t0, &t1).unwrap();
    let side = |f: &dyn Fn(f64) -> [f64; 3], curve: &Curve| {
        (0..=100)
            .map(|k| curve.project(f(k as f64 / 100.0)).2)
            .fold(0.0, f64::max)
    };
    assert!(side(&|t| s.eval(t, 0.0), &s0) < 1e-12);
    assert!(side(&|t| s.eval(t, 1.0), &s1) < 1e-12);
    assert!(side(&|t| s.eval(0.0, t), &t0) < 1e-12);
    assert!(side(&|t| s.eval(1.0, t), &t1) < 1e-12);
}

#[test]
fn four_curves_that_do_not_meet_make_no_coons_patch() {
    let a = line([0.0; 3], [1.0, 0.0, 0.0]);
    let b = line([0.0, 1.0, 0.0], [1.0, 1.0, 0.0]);
    let c = line([0.0; 3], [0.0, 1.0, 0.0]);
    let d = line([1.0, 0.0, 0.0], [1.0, 1.0, 0.1]);
    assert!(matches!(
        Surface::coons(&a, &b, &c, &d),
        Err(NurbsError::Apart { .. })
    ));
}

// --- refitting a surface's interior ---------------------------------------------

#[test]
fn a_coons_patch_refitted_onto_the_sphere_closes_in_as_the_degree_rises() {
    let c = |x: f64, y: f64| [x, y, 1.0];
    let (a, b, cc, d) = (c(-1.0, -1.0), c(1.0, -1.0), c(1.0, 1.0), c(-1.0, 1.0));
    // The error at each degree, from 2.
    let mut errors: Vec<f64> = Vec::new();
    for degree in 2..=6 {
        let up = |k: Curve| k.elevate(degree - 2).unwrap();
        let (s0, s1, t0, t1) = (
            up(great(a, b)),
            up(great(d, cc)),
            up(great(a, d)),
            up(great(b, cc)),
        );
        let coons = Surface::coons(&s0, &s1, &t0, &t1).unwrap();
        // Samples pulled onto the sphere, and the interior fitted to them.
        let mut params = Vec::new();
        let mut points = Vec::new();
        for i in 1..4 * degree {
            for j in 1..4 * degree {
                let (u, v) = (
                    i as f64 / (4 * degree) as f64,
                    j as f64 / (4 * degree) as f64,
                );
                let p = coons.eval(u, v);
                params.push([u, v]);
                points.push(p.map(|x| x / norm(p)));
            }
        }
        let fitted = coons.refit_interior(&params, &points).unwrap();
        // The boundary is untouched, control point for control point.
        let (pc, pf) = (coons.points(), fitted.points());
        let (nu, nv) = (pc.len(), pc[0].len());
        for i in 0..nu {
            for j in 0..nv {
                if i == 0 || j == 0 || i == nu - 1 || j == nv - 1 {
                    assert_eq!(pc[i][j], pf[i][j]);
                }
            }
        }
        let off_sphere = |s: &Surface| {
            s.sample([41, 41])
                .into_iter()
                .flatten()
                .map(|p| (norm(p) - 1.0).abs())
                .fold(0.0, f64::max)
        };
        let (before, after) = (off_sphere(&coons), off_sphere(&fitted));
        assert!(
            after < before / 5.0,
            "degree {degree}: {after:e}, the Coons patch {before:e}"
        );
        errors.push(after);
    }
    // Closing in every two degrees. Not every one: the worst is the middle
    // of a patch as symmetric as this, and the control points an odd degree
    // adds, its weights held, do no better there than the even one below.
    for d in 2..errors.len() {
        assert!(
            errors[d] < errors[d - 2] / 5.0,
            "degree {}: {:e} after {:e}",
            d + 2,
            errors[d],
            errors[d - 2]
        );
    }
    assert!(
        errors[4] < 1e-3,
        "degree 6 within {:e} of the sphere",
        errors[4]
    );
}

// --- volumes ---------------------------------------------------------------------

/// The quarter of a thick cylinder — radii 1 to 2, height 3 — as the
/// transfinite volume of its six faces, each the Coons patch of four of its
/// twelve edges: `u` out from the axis, `v` round it, `w` up it.
fn sector() -> (Volume, [Surface; 6]) {
    let (r0, r1, h) = (1.0, 2.0, 3.0);
    let at = |z: f64| [0.0, 0.0, z];
    let ring = |r: f64, z: f64| arc(at(z), X, Y, r, 1).unwrap();
    // Out from the axis at height z, along x (angle 0) or along y.
    let ray = |angle: usize, z: f64| {
        let (x, y) = if angle == 0 { (1.0, 0.0) } else { (0.0, 1.0) };
        line([x * r0, y * r0, z], [x * r1, y * r1, z])
    };
    let up = |r: f64, angle: usize| {
        let p = if angle == 0 {
            [r, 0.0, 0.0]
        } else {
            [0.0, r, 0.0]
        };
        line(p, [p[0], p[1], h])
    };
    // u = 0 is the inner cylinder (v round it, w up); u = 1 the outer.
    let fu0 = Surface::coons(&ring(r0, 0.0), &ring(r0, h), &up(r0, 0), &up(r0, 1)).unwrap();
    let fu1 = Surface::coons(&ring(r1, 0.0), &ring(r1, h), &up(r1, 0), &up(r1, 1)).unwrap();
    // v = 0 the plane y = 0 (u out, w up); v = 1 the plane x = 0.
    let fv0 = Surface::coons(&ray(0, 0.0), &ray(0, h), &up(r0, 0), &up(r1, 0)).unwrap();
    let fv1 = Surface::coons(&ray(1, 0.0), &ray(1, h), &up(r0, 1), &up(r1, 1)).unwrap();
    // w = 0 the bottom (u out, v round); w = 1 the top.
    let fw0 = Surface::coons(&ray(0, 0.0), &ray(1, 0.0), &ring(r0, 0.0), &ring(r1, 0.0)).unwrap();
    let fw1 = Surface::coons(&ray(0, h), &ray(1, h), &ring(r0, h), &ring(r1, h)).unwrap();
    let faces = [fu0, fu1, fv0, fv1, fw0, fw1];
    let v = Volume::tfi([
        &faces[0], &faces[1], &faces[2], &faces[3], &faces[4], &faces[5],
    ])
    .unwrap();
    (v, faces)
}

#[test]
fn the_transfinite_volume_of_a_thick_cylinders_faces_is_the_thick_cylinder() {
    let (v, faces) = sector();
    let inner = arc([0.0; 3], X, Y, 1.0, 1).unwrap();
    for i in 0..=8 {
        for j in 0..=8 {
            for k in 0..=8 {
                let (a, b, c) = (i as f64 / 8.0, j as f64 / 8.0, k as f64 / 8.0);
                let p = v.eval(a, b, c);
                // Out from the axis by 1 + a, round it as the inner arc at
                // b, up it by 3 c.
                let on = inner.eval(b);
                let want = [on[0] * (1.0 + a), on[1] * (1.0 + a), 3.0 * c];
                assert!(
                    apart(p, want) < 1e-12,
                    "({a}, {b}, {c}): {p:?} should be {want:?}"
                );
            }
        }
    }
    // Its faces are the six it was made of.
    for (n, (d, end)) in [
        (0, false),
        (0, true),
        (1, false),
        (1, true),
        (2, false),
        (2, true),
    ]
    .into_iter()
    .enumerate()
    {
        let f = v.face(d, end);
        for (x, y) in f
            .points()
            .iter()
            .flatten()
            .zip(faces[n].points().iter().flatten())
        {
            assert!(apart(*x, *y) < 1e-12, "face {n}");
        }
    }
    // Right way round everywhere inside.
    assert!(v.jacobian(0.5, 0.5, 0.5) > 0.0);
}

#[test]
fn refining_or_elevating_a_volume_leaves_it_where_it_was() {
    let (v, _) = sector();
    let changed = [
        v.insert_knot(0, 0.3).unwrap(),
        v.insert_knot(1, 0.5).unwrap(),
        v.elevate(2, 2).unwrap(),
        v.elevate(1, 1).unwrap(),
    ];
    let before = v.sample([6, 6, 6]);
    for w in &changed {
        for (a, b) in before.iter().zip(w.sample([6, 6, 6])) {
            assert!(apart(*a, b) < 1e-12);
        }
    }
    assert_eq!(changed[2].degree()[2], v.degree()[2] + 2);
}

#[test]
fn a_volumes_derivatives_are_its_differences() {
    let (v, _) = sector();
    let h = 1e-6;
    for x in [[0.2, 0.3, 0.4], [0.7, 0.9, 0.1], [0.5, 0.5, 0.5]] {
        let (_, d) = v.derivatives(x[0], x[1], x[2]);
        for dir in 0..3 {
            let (mut up, mut down) = (x, x);
            up[dir] += h;
            down[dir] -= h;
            let (a, b) = (
                v.eval(up[0], up[1], up[2]),
                v.eval(down[0], down[1], down[2]),
            );
            let fd = [0, 1, 2].map(|k| (a[k] - b[k]) / (2.0 * h));
            assert!(
                apart(fd, d[dir]) < 1e-6,
                "{x:?} along {dir}: {:?} against {fd:?}",
                d[dir]
            );
        }
    }
}

#[test]
fn faces_that_do_not_fit_together_make_no_volume() {
    let (_, faces) = sector();
    // The top face lifted: its edges no longer the side faces'.
    let lifted = Surface::new(
        faces[5].degree(),
        [faces[5].knots()[0].to_vec(), faces[5].knots()[1].to_vec()],
        faces[5]
            .points()
            .iter()
            .map(|r| r.iter().map(|p| [p[0], p[1], p[2] + 0.1]).collect())
            .collect(),
        faces[5].weights().to_vec(),
    )
    .unwrap();
    let f = &faces;
    assert!(matches!(
        Volume::tfi([&f[0], &f[1], &f[2], &f[3], &f[4], &lifted]),
        Err(NurbsError::Apart { .. })
    ));
}
