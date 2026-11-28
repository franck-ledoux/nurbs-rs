//! Surfaces: the quadrics are exact, the derivatives are right, and the
//! operations that should not change the shape do not.

#![allow(clippy::needless_range_loop)]

use nurbs::shapes::{bezier, bilinear, cone, cylinder, extrude, sphere, torus};
use nurbs::Surface;

fn params(s: &Surface, n: usize) -> Vec<(f64, f64)> {
    let [(a, b), (c, d)] = s.domain();
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            out.push((
                a + (b - a) * i as f64 / n as f64,
                c + (d - c) * j as f64 / n as f64,
            ));
        }
    }
    out
}

fn same_shape(a: &Surface, b: &Surface, tol: f64) {
    for (u, v) in params(a, 40) {
        let (p, q) = (a.eval(u, v), b.eval(u, v));
        for k in 0..3 {
            assert!(
                (p[k] - q[k]).abs() <= tol,
                "at ({u}, {v}): {p:?} against {q:?}"
            );
        }
    }
}

#[test]
fn the_quadrics_are_exact() {
    let s = sphere([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], 2.0).unwrap();
    for (u, v) in params(&s, 60) {
        let p = s.eval(u, v);
        let r = ((p[0] - 1.0).powi(2) + (p[1] - 2.0).powi(2) + (p[2] - 3.0).powi(2)).sqrt();
        assert!((r - 2.0).abs() < 1e-14, "sphere at ({u}, {v}): {r}");
    }
    let c = cylinder([0.0; 3], [0.0, 0.0, 1.0], 1.5, 4.0).unwrap();
    for (u, v) in params(&c, 60) {
        let p = c.eval(u, v);
        assert!(((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.5).abs() < 1e-14);
        assert!(p[2] >= -1e-15 && p[2] <= 4.0 + 1e-15);
    }
    let k = cone([0.0; 3], [0.0, 0.0, 1.0], 2.0, 1.0, 2.0).unwrap();
    for (u, v) in params(&k, 60) {
        let p = k.eval(u, v);
        let want = 2.0 - p[2] / 2.0;
        assert!(((p[0] * p[0] + p[1] * p[1]).sqrt() - want).abs() < 1e-14);
    }
    let t = torus([0.0; 3], [0.0, 0.0, 1.0], 3.0, 1.0).unwrap();
    for (u, v) in params(&t, 60) {
        let p = t.eval(u, v);
        let ring = (p[0] * p[0] + p[1] * p[1]).sqrt() - 3.0;
        assert!(((ring * ring + p[2] * p[2]).sqrt() - 1.0).abs() < 1e-14);
    }
}

#[test]
fn partial_derivatives_match_differences_and_the_normal_points_out_of_a_sphere() {
    let t = torus([0.0; 3], [0.0, 0.0, 1.0], 3.0, 1.0).unwrap();
    let h = 1e-5;
    for (u, v) in [(0.1, 0.2), (0.33, 0.61), (0.77, 0.45), (0.52, 0.93)] {
        let d = t.derivatives(u, v, 2);
        let du = |s: f64| t.eval(u + s, v);
        let dv = |s: f64| t.eval(u, v + s);
        for k in 0..3 {
            let fu = (du(h)[k] - du(-h)[k]) / (2.0 * h);
            let fv = (dv(h)[k] - dv(-h)[k]) / (2.0 * h);
            let fuu = (du(h)[k] - 2.0 * d[0][0][k] + du(-h)[k]) / (h * h);
            let fuv = (t.eval(u + h, v + h)[k] - t.eval(u + h, v - h)[k] - t.eval(u - h, v + h)[k]
                + t.eval(u - h, v - h)[k])
                / (4.0 * h * h);
            assert!((d[1][0][k] - fu).abs() < 1e-5 * (1.0 + fu.abs()));
            assert!((d[0][1][k] - fv).abs() < 1e-5 * (1.0 + fv.abs()));
            assert!((d[2][0][k] - fuu).abs() < 1e-2 * (1.0 + fuu.abs()));
            assert!((d[1][1][k] - fuv).abs() < 1e-2 * (1.0 + fuv.abs()));
        }
    }
    let s = sphere([0.0; 3], [0.0, 0.0, 1.0], 1.0).unwrap();
    for (u, v) in [(0.3, 0.1), (0.5, 0.5), (0.7, 0.85)] {
        let (p, n) = (s.eval(u, v), s.normal(u, v));
        let along: f64 = (0..3).map(|k| p[k] * n[k]).sum();
        assert!(
            (along.abs() - 1.0).abs() < 1e-12,
            "the normal is the radius: {along}"
        );
    }
}

#[test]
fn knot_insertion_elevation_and_iso_curves_keep_the_shape() {
    let t = torus([0.0; 3], [0.0, 0.0, 1.0], 3.0, 1.0).unwrap();
    same_shape(&t, &t.insert_knot_u(0.4).unwrap(), 1e-13);
    same_shape(&t, &t.insert_knot_v(0.6).unwrap(), 1e-13);
    let up = t.elevate_u(1).unwrap().elevate_v(2).unwrap();
    assert_eq!(up.degree(), [3, 4]);
    same_shape(&t, &up, 1e-11);
    same_shape(&t, &t.transposed().transposed(), 0.0);
    for (u, v) in [(0.2, 0.7), (0.55, 0.15)] {
        let a = t.iso_v(u).eval(v);
        let b = t.iso_u(v).eval(u);
        let p = t.eval(u, v);
        for k in 0..3 {
            assert!((a[k] - p[k]).abs() < 1e-13 && (b[k] - p[k]).abs() < 1e-13);
        }
    }
}

#[test]
fn an_extrusion_and_a_bilinear_patch_are_what_they_say() {
    let profile = bezier(vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]]).unwrap();
    let e = extrude(&profile, [0.0, 0.0, 3.0]);
    for (u, v) in params(&e, 10) {
        let (p, q) = (e.eval(u, v), profile.eval(u));
        assert!((p[0] - q[0]).abs() < 1e-14 && (p[1] - q[1]).abs() < 1e-14);
        assert!((p[2] - 3.0 * v).abs() < 1e-14);
    }
    let b = bilinear([
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ]);
    let p = b.eval(0.5, 0.5);
    assert!((p[0] - 1.0).abs() < 1e-15 && (p[1] - 0.5).abs() < 1e-15);
}

#[test]
fn a_surface_is_edited_one_point_weight_or_knot_vector_at_a_time() {
    let t = torus([0.0; 3], [0.0, 0.0, 1.0], 3.0, 1.0).unwrap();
    let moved = t.with_point(2, 3, [9.0, 9.0, 9.0]).unwrap();
    assert_eq!(moved.points()[2][3], [9.0, 9.0, 9.0]);
    assert_eq!(moved.points()[1][3], t.points()[1][3]);
    let heavy = t.with_weight(2, 3, 5.0).unwrap();
    assert_eq!(heavy.weights()[2][3], 5.0);
    assert!(t.with_weight(2, 3, 0.0).is_err());
    let mut v: Vec<f64> = t.knots()[1].to_vec();
    v[3] = 0.3;
    v[4] = 0.3;
    let shifted = t.with_knots(1, v.clone()).unwrap();
    assert_eq!(shifted.knots()[1], v.as_slice());
    assert_eq!(shifted.knots()[0], t.knots()[0]);
    assert!(t.with_point(99, 0, [0.0; 3]).is_err());
}
