//! Curves: the exact shapes are exact, and every operation that should
//! leave a curve's shape alone does.

#![allow(clippy::needless_range_loop)]

use nurbs::shapes::{arc, bezier, circle, line};
use nurbs::{Curve, NurbsError};

fn close(a: [f64; 3], b: [f64; 3], tol: f64) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() <= tol)
}

fn radius(p: [f64; 3], c: [f64; 3]) -> f64 {
    ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).sqrt()
}

/// A clamped cubic with an interior knot of multiplicity two: something
/// that is neither a Bézier curve nor uniform.
fn wiggly() -> Curve {
    Curve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.5, 0.5, 0.8, 1.0, 1.0, 1.0, 1.0],
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 0.5],
            [3.0, 1.5, 0.0],
            [4.0, 0.0, -0.5],
            [5.0, 2.0, 0.0],
            [6.0, -1.0, 1.0],
            [7.0, 0.5, 0.0],
        ],
        vec![1.0, 0.8, 1.5, 1.0, 0.6, 1.2, 1.0, 1.0],
    )
    .unwrap()
}

/// Parameters across a curve's domain, ends included.
fn params(c: &Curve, n: usize) -> Vec<f64> {
    let (a, b) = c.domain();
    (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect()
}

fn same_shape(a: &Curve, b: &Curve, tol: f64) {
    for u in params(a, 400) {
        let (p, q) = (a.eval(u), b.eval(u));
        assert!(close(p, q, tol), "at {u}: {p:?} against {q:?}");
    }
}

#[test]
fn a_circle_is_a_circle_to_rounding_and_its_curvature_is_one_over_its_radius() {
    let c = circle([1.0, -2.0, 0.5], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0], 3.0).unwrap();
    for u in params(&c, 1000) {
        let r = radius(c.eval(u), [1.0, -2.0, 0.5]);
        assert!((r - 3.0).abs() < 1e-14, "{u}: {r}");
        // Away from the joins between quarters, where the speed is not
        // even but the curve still is.
        let k = c.curvature_value(u);
        assert!((k - 1.0 / 3.0).abs() < 1e-12, "{u}: {k}");
    }
    // The ends meet, and a quarter of the parameter is a quarter turn.
    assert!(close(c.eval(0.0), c.eval(1.0), 1e-15));
    let q = c.eval(0.25);
    let s = 3.0 / 2f64.sqrt();
    assert!(close(q, [1.0 - s, -2.0 + s, 0.5], 1e-14), "{q:?}");
}

#[test]
fn derivatives_match_differences_and_de_boor_lands_on_the_curve() {
    let c = wiggly();
    for u in [0.05, 0.2, 0.37, 0.61, 0.79, 0.93] {
        let d = c.derivatives(u, 2);
        let h = 1e-5;
        let (up, down) = (c.eval(u + h), c.eval(u - h));
        for k in 0..3 {
            let first = (up[k] - down[k]) / (2.0 * h);
            let second = (up[k] - 2.0 * d[0][k] + down[k]) / (h * h);
            assert!((d[1][k] - first).abs() < 1e-5 * (1.0 + first.abs()), "{u}");
            assert!(
                (d[2][k] - second).abs() < 1e-2 * (1.0 + second.abs()),
                "{u}"
            );
        }
        let levels = c.de_boor(u);
        assert_eq!(levels.len(), c.degree() + 1);
        assert_eq!(levels.last().unwrap().len(), 1);
        assert!(close(levels.last().unwrap()[0], c.eval(u), 1e-13));
        let basis: f64 = c.rational_basis_at(u).iter().sum();
        assert!((basis - 1.0).abs() < 1e-14);
    }
}

#[test]
fn inserting_a_knot_and_splitting_leave_the_shape_alone() {
    let c = wiggly();
    let once = c.insert_knot(0.42).unwrap();
    assert_eq!(once.points().len(), c.points().len() + 1);
    same_shape(&c, &once, 1e-13);
    // A knot already there twice in a cubic takes one more, and no more.
    let thrice = c.insert_knot(0.5).unwrap();
    same_shape(&c, &thrice, 1e-13);
    assert_eq!(
        thrice.insert_knot(0.5),
        Err(NurbsError::Multiplicity {
            knot: 0.5,
            multiplicity: 3
        })
    );
    assert_eq!(c.insert_knot(1.0), Err(NurbsError::Parameter(1.0)));

    for u in [0.3, 0.42, 0.5, 0.9] {
        let (left, right) = c.split(u).unwrap();
        assert_eq!(left.domain(), (0.0, u));
        assert_eq!(right.domain(), (u, 1.0));
        assert!(close(left.eval(u), c.eval(u), 1e-13));
        assert!(close(right.eval(u), c.eval(u), 1e-13));
        for t in params(&c, 100) {
            let piece = if t <= u { &left } else { &right };
            assert!(close(piece.eval(t), c.eval(t), 1e-12), "{u}, {t}");
        }
    }
}

#[test]
fn elevating_the_degree_keeps_the_shape_and_the_smoothness() {
    let c = wiggly();
    for by in 1..=3 {
        let e = c.elevate(by).unwrap();
        assert_eq!(e.degree(), 3 + by);
        same_shape(&c, &e, 1e-11);
        // Every distinct knot `by` more times: the interior double knot
        // stays as smooth as it was.
        assert_eq!(e.multiplicity(0.5), 2 + by);
        assert_eq!(e.multiplicity(0.3), 1 + by);
        assert_eq!(e.multiplicity(0.0), 4 + by);
    }
    // A rational circle, elevated, is still the circle.
    let ring = circle([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 2.0).unwrap();
    let up = ring.elevate(2).unwrap();
    for u in params(&up, 500) {
        assert!((radius(up.eval(u), [0.0; 3]) - 2.0).abs() < 1e-12, "{u}");
    }
    // A Bézier curve elevated by one has the textbook control points:
    // P'_i = i/(n+1) P_{i-1} + (1 - i/(n+1)) P_i.
    let b = bezier(vec![[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 0.0, 0.0]]).unwrap();
    let e = b.elevate(1).unwrap();
    let want = [
        [0.0, 0.0, 0.0],
        [2.0 / 3.0, 4.0 / 3.0, 0.0],
        [5.0 / 3.0, 4.0 / 3.0, 0.0],
        [3.0, 0.0, 0.0],
    ];
    for (got, want) in e.points().iter().zip(want) {
        assert!(close(*got, want, 1e-14), "{got:?} against {want:?}");
    }
}

#[test]
fn two_curves_made_compatible_share_a_degree_and_knots_and_keep_their_shapes() {
    let a = wiggly();
    let b = arc([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, 3).unwrap();
    let (ca, cb) = Curve::compatible(&a, &b).unwrap();
    assert_eq!(ca.degree(), cb.degree());
    assert_eq!(ca.knots(), cb.knots());
    same_shape(&a, &ca, 1e-11);
    same_shape(&b, &cb, 1e-11);
}

#[test]
fn a_reversed_curve_runs_the_other_way_and_a_line_is_straight() {
    let c = wiggly();
    let r = c.reversed();
    for u in params(&c, 50) {
        assert!(close(c.eval(u), r.eval(1.0 - u), 1e-13));
    }
    let l = line([0.0, 0.0, 0.0], [2.0, 4.0, 6.0]);
    assert!(close(l.eval(0.25), [0.5, 1.0, 1.5], 1e-15));
    assert_eq!(l.curvature(0.5), [0.0; 3]);
}

#[test]
fn a_curve_that_is_not_one_is_refused_with_the_reason() {
    let p = vec![[0.0; 3]; 3];
    assert!(matches!(
        Curve::bspline(3, vec![0.0; 7], p.clone()),
        Err(NurbsError::Degree { .. })
    ));
    assert!(matches!(
        Curve::bspline(2, vec![0.0, 0.0, 0.0, 1.0, 1.0], p.clone()),
        Err(NurbsError::KnotCount { expected: 6, .. })
    ));
    assert_eq!(
        Curve::bspline(2, vec![0.0, 0.0, 1.0, 0.5, 1.0, 1.0], p.clone()),
        Err(NurbsError::KnotOrder(3))
    );
    assert_eq!(
        Curve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            p,
            vec![1.0, -1.0, 1.0]
        ),
        Err(NurbsError::Weight(1))
    );
    // An interior knot more times than the degree would break the curve.
    let four = vec![[0.0; 3]; 4];
    assert_eq!(
        Curve::bspline(1, vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0], four),
        Err(NurbsError::Repeated {
            knot: 0.5,
            multiplicity: 2,
            degree: 1
        })
    );
}
