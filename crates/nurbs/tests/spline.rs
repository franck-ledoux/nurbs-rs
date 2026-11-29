//! Splines of weighted points: round trips, splits, iso-surfaces and
//! differences, each against the shape it came from.

use nurbs::shapes::{arc, line};
use nurbs::{NurbsError, Spline, Surface, Volume};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];

fn project(x: [f64; 4]) -> [f64; 3] {
    [x[0] / x[3], x[1] / x[3], x[2] / x[3]]
}

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// A quarter of a thick cylinder, radii 1 and 2, height 3: rational round
/// it, `u` out from the axis, `v` round it, `w` up.
fn sector() -> Volume {
    let (r0, r1, h) = (1.0, 2.0, 3.0);
    let at = |z: f64| [0.0, 0.0, z];
    let ring = |r: f64, z: f64| arc(at(z), X, Y, r, 1).unwrap();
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
    let fu0 = Surface::coons(&ring(r0, 0.0), &ring(r0, h), &up(r0, 0), &up(r0, 1)).unwrap();
    let fu1 = Surface::coons(&ring(r1, 0.0), &ring(r1, h), &up(r1, 0), &up(r1, 1)).unwrap();
    let fv0 = Surface::coons(&ray(0, 0.0), &ray(0, h), &up(r0, 0), &up(r1, 0)).unwrap();
    let fv1 = Surface::coons(&ray(1, 0.0), &ray(1, h), &up(r0, 1), &up(r1, 1)).unwrap();
    let fw0 = Surface::coons(&ray(0, 0.0), &ray(1, 0.0), &ring(r0, 0.0), &ring(r1, 0.0)).unwrap();
    let fw1 = Surface::coons(&ray(0, h), &ray(1, h), &ring(r0, h), &ring(r1, h)).unwrap();
    Volume::tfi([&fu0, &fu1, &fv0, &fv1, &fw0, &fw1]).unwrap()
}

/// Parameters on a lattice through the unit cube.
fn lattice(n: usize) -> Vec<[f64; 3]> {
    let t = |i: usize| i as f64 / n as f64;
    let mut out = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=n {
                out.push([t(i), t(j), t(k)]);
            }
        }
    }
    out
}

#[test]
fn a_volume_goes_into_homogeneous_space_and_back_to_the_bit() {
    let v = sector();
    let back = v.homogeneous().to_volume().unwrap();
    assert_eq!(back.points(), v.points());
    assert_eq!(back.weights(), v.weights());
    // And evaluates where the volume does.
    let s = v.homogeneous();
    for p in lattice(4) {
        assert!(apart(project(s.eval(&p)), v.eval(p[0], p[1], p[2])) < 1e-14);
    }
}

#[test]
fn a_split_volume_is_its_two_halves() {
    let s = sector().homogeneous();
    let t = 0.3;
    for d in 0..3 {
        let (left, right) = s.split(d, t).unwrap();
        assert_eq!(left.domain()[d], (0.0, t));
        assert_eq!(right.domain()[d], (t, 1.0));
        for p in lattice(4) {
            let (mut a, mut b) = (p, p);
            a[d] = t * p[d];
            b[d] = t + (1.0 - t) * p[d];
            assert!(apart(project(left.eval(&a)), project(s.eval(&a))) < 1e-13);
            assert!(apart(project(right.eval(&b)), project(s.eval(&b))) < 1e-13);
        }
        // Still on the inner cylinder, the half of its face that it has.
        let half = left.to_volume().unwrap();
        let (a, b) = half.domain()[1];
        for k in 0..=6 {
            let v = a + (b - a) * k as f64 / 6.0;
            let p = half.eval(0.0, v, 0.5 * half.domain()[2].1);
            assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-13, "{p:?}");
        }
    }
}

#[test]
fn an_iso_surface_of_a_volume_is_where_the_volume_is() {
    let s = sector().homogeneous();
    for d in 0..3 {
        let iso = s.iso(d, 0.37).unwrap();
        assert_eq!(iso.dims(), 2);
        for p in lattice(4) {
            let mut full = p;
            full[d] = 0.37;
            let rest: Vec<f64> = (0..3).filter(|e| *e != d).map(|e| p[e]).collect();
            assert!(apart(project(iso.eval(&rest)), project(s.eval(&full))) < 1e-13);
        }
    }
    // Round the axis, at a radius: rational, and exactly round.
    let round = s.iso(0, 0.5).unwrap().to_surface().unwrap();
    for p in lattice(4) {
        let x = round.eval(p[0], p[1]);
        let r = x[0].hypot(x[1]);
        assert!((r - round.eval(0.0, 0.0)[0]).abs() < 1e-13, "{r}");
    }
    // And a curve has no iso-line.
    let c = line([0.0; 3], X).homogeneous();
    assert!(matches!(c.iso(0, 0.5), Err(NurbsError::Incompatible(_))));
}

#[test]
fn elevating_or_refining_a_spline_leaves_it_where_it_was() {
    let s = sector().homogeneous();
    let up = s.elevate(2, 2).unwrap().insert_knot(1, 0.25).unwrap();
    assert_eq!(up.degree()[2], s.degree()[2] + 2);
    for p in lattice(5) {
        assert!(apart(project(up.eval(&p)), project(s.eval(&p))) < 1e-13);
    }
}

#[test]
fn a_difference_added_back_gives_the_shape_it_was_taken_from() {
    // A knot at a half, once in one and twice in the other: the common
    // space has it twice.
    let a = sector().homogeneous().insert_knot(1, 0.5).unwrap();
    // Another shape in a larger space: elevated, refined, and one control
    // point moved.
    let b = a.elevate(0, 1).unwrap().insert_knot(1, 0.5).unwrap();
    let mid: Vec<usize> = b.counts().iter().map(|n| n / 2).collect();
    let moved = b.point(&mid);
    let b = b.with_point(&mid, [moved[0] + 0.2, moved[1], moved[2] - 0.1, moved[3]]);
    let (a2, b2) = Spline::compatible(&a, &b).unwrap();
    let delta = b2.minus(&a2).unwrap();
    assert!(delta.size() > 0.05);
    let back = a2.plus(&delta).unwrap();
    for p in lattice(4) {
        assert!(apart(project(back.eval(&p)), project(b.eval(&p))) < 1e-13);
    }
    // Taken into a space it already fits, a shape stays where it was.
    let onto = a.onto(b2.degree(), b2.knots()).unwrap();
    assert_eq!(onto.counts(), b2.counts());
    for p in lattice(4) {
        assert!(apart(project(onto.eval(&p)), project(a.eval(&p))) < 1e-13);
    }
    // Two splines on different footings cannot be added as they are.
    assert!(matches!(a.plus(&b), Err(NurbsError::Incompatible(_))));
}

#[test]
fn a_spline_turned_round_or_reordered_is_the_same_shape_read_another_way() {
    let s = sector().homogeneous();
    let back = s.reversed(1);
    let order = s.permuted(&[2, 0, 1]);
    for p in lattice(4) {
        let x = project(s.eval(&p));
        assert!(apart(project(back.eval(&[p[0], 1.0 - p[1], p[2]])), x) < 1e-13);
        assert!(apart(project(order.eval(&[p[2], p[0], p[1]])), x) < 1e-13);
    }
    assert_eq!(s.swapped(0, 2).swapped(0, 2), s);
}

#[test]
fn a_spline_with_a_weight_at_nought_is_no_shape() {
    let c = line([0.0; 3], X).homogeneous();
    let zero = c.with_point(&[1], [1.0, 0.0, 0.0, 0.0]);
    assert!(matches!(zero.to_curve(), Err(NurbsError::Weight(1))));
    assert!(c.to_curve().is_ok());
    assert!(
        Spline::zero(vec![2], vec![vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]])
            .unwrap()
            .points()
            .iter()
            .all(|x| *x == [0.0; 4])
    );
}

#[test]
fn an_interior_fit_to_a_shape_in_the_space_finds_it_and_leaves_the_boundary() {
    // The sector, elevated so that it has an inside in every direction,
    // and the same with every interior control point pushed off: fitted to
    // the sector's own samples, the inside comes back.
    let s = sector()
        .homogeneous()
        .elevate(0, 2)
        .unwrap()
        .insert_knot(1, 0.5)
        .unwrap()
        .elevate(2, 2)
        .unwrap();
    // Two control points or more inside, every way: a fit that put a
    // line's coefficients in the wrong place would show.
    assert!(s.counts().iter().all(|n| *n >= 4), "{:?}", s.counts());
    let mut off = s.clone();
    let counts = s.counts().to_vec();
    for i in 1..counts[0] - 1 {
        for j in 1..counts[1] - 1 {
            for k in 1..counts[2] - 1 {
                let x = off.point(&[i, j, k]);
                off = off.with_point(&[i, j, k], [x[0] + 0.3, x[1] - 0.2, x[2] + 0.1, x[3] * 1.1]);
            }
        }
    }
    let params: Vec<Vec<f64>> = (0..3)
        .map(|_| (0..=8).map(|i| i as f64 / 8.0).collect())
        .collect();
    let mut values = Vec::new();
    for u in &params[0] {
        for v in &params[1] {
            for w in &params[2] {
                values.push(s.eval(&[*u, *v, *w]));
            }
        }
    }
    let fitted = off.fit_interior(&params, &values).unwrap();
    for (a, b) in fitted.points().iter().zip(s.points()) {
        for c in 0..4 {
            assert!((a[c] - b[c]).abs() < 1e-11, "{a:?} {b:?}");
        }
    }
    // The boundary is the perturbed one's, which is the sector's, untouched.
    for (n, (a, b)) in fitted.points().iter().zip(off.points()).enumerate() {
        let mut rest = n;
        let mut ijk = [0; 3];
        for d in (0..3).rev() {
            ijk[d] = rest % counts[d];
            rest /= counts[d];
        }
        if (0..3).any(|d| ijk[d] == 0 || ijk[d] + 1 == counts[d]) {
            assert_eq!(a, b);
        }
    }
    // A curve, through points it cannot reach: the least squares of them.
    let c = nurbs::shapes::bezier(vec![
        [0.0; 3],
        [1.0, 1.0, 0.0],
        [2.0, 1.0, 0.0],
        [3.0, 0.0, 0.0],
    ])
    .unwrap()
    .homogeneous();
    let ts: Vec<f64> = (0..=10).map(|i| i as f64 / 10.0).collect();
    let flat: Vec<[f64; 4]> = ts.iter().map(|t| [3.0 * t, 0.0, 0.0, 1.0]).collect();
    let line = c.fit_interior(&[ts], &flat).unwrap();
    assert_eq!(line.points()[0], c.points()[0]);
    assert!(line.points()[1][1].abs() < 1e-12 && line.points()[2][1].abs() < 1e-12);
}
