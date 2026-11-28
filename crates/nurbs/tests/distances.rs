//! Distances, against answers known in closed form — minima inside the
//! shapes, on their boundaries, and where they touch.

#![allow(clippy::needless_range_loop)]

use nurbs::distance::{curve_curve, curve_surface, hausdorff, surface_surface};
use nurbs::shapes::{bilinear, circle, cone, cylinder, line, sphere};
use nurbs::Shape;

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn near(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn a_point_projects_onto_a_circle_and_a_sphere() {
    let c = circle([0.0; 3], X, Y, 2.0).unwrap();
    let (_, p, d) = c.project([3.0, 4.0, 0.0]);
    assert!(near(d, 3.0, 1e-12), "{d}");
    assert!(near(p[0], 1.2, 1e-10) && near(p[1], 1.6, 1e-10), "{p:?}");
    let s = sphere([0.0; 3], Z, 1.0).unwrap();
    let (_, q, d) = s.project([0.0, 3.0, 4.0]);
    assert!(near(d, 4.0, 1e-12), "{d}");
    assert!(near(q[1], 0.6, 1e-9) && near(q[2], 0.8, 1e-9), "{q:?}");
}

/// Points spread through a box, the same ones every run.
fn scattered(n: usize, lo: [f64; 3], hi: [f64; 3]) -> Vec<[f64; 3]> {
    let mut state: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| [0, 1, 2].map(|k| lo[k] + (hi[k] - lo[k]) * next()))
        .collect()
}

fn apart(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// A point far off a curved surface — farther than its radius — lands
/// exactly: with the true Hessian, not Gauss–Newton, which overshoots at
/// every step there and creeps.
#[test]
fn a_point_far_off_a_cylinder_lands_on_it_exactly() {
    let s = cylinder([0.0; 3], Z, 1.0, 2.0).unwrap();
    for p in scattered(200, [-3.0, -3.0, 0.0], [3.0, 3.0, 2.0]) {
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        if r < 0.05 {
            continue;
        }
        let (_, q, _) = s.project(p);
        let want = [p[0] / r, p[1] / r, p[2]];
        assert!(apart(q, want) < 1e-11, "{p:?}: {q:?} should be {want:?}");
    }
}

/// A point just off a sphere lands on it exactly: there, the rounding of
/// the squared distance is far more than an epsilon of it, and the last
/// step is "no farther" only up to that.
#[test]
fn a_point_just_off_a_sphere_lands_on_it_exactly() {
    let s = sphere([0.0; 3], Z, 1.5).unwrap();
    for p in scattered(100, [-3.0; 3], [3.0; 3]) {
        let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        if r < 0.05 {
            continue;
        }
        let (_, q, _) = s.project(p);
        let want = p.map(|x| 1.5 * x / r);
        assert!(apart(q, want) < 1e-11, "{p:?}: {q:?} should be {want:?}");
    }
}

/// A point near the apex of a cone lands beside it, not on it: the apex is
/// a whole row of samples, and taken as one seed rather than eight.
#[test]
fn a_point_near_the_apex_of_a_cone_lands_beside_it() {
    let s = cone([0.0; 3], Z, 1.0, 0.0, 2.0).unwrap();
    for p in scattered(150, [-2.0, -2.0, -0.5], [2.0, 2.0, 3.0]) {
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        if r < 0.05 {
            continue;
        }
        // In the half-plane through the axis: the segment (1, 0) to (0, 2).
        let t = ((1.0 - r) + 2.0 * p[2]) / 5.0;
        let t = t.clamp(0.0, 1.0);
        let want = [p[0] / r * (1.0 - t), p[1] / r * (1.0 - t), 2.0 * t];
        let (_, q, _) = s.project(p);
        assert!(apart(q, want) < 1e-11, "{p:?}: {q:?} should be {want:?}");
    }
}

#[test]
fn the_nearest_points_of_two_curves_inside_on_an_end_and_touching() {
    // Skew lines: nearest inside both.
    let a = line([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let b = line([0.3, -1.0, 2.0], [0.3, 1.0, 2.0]);
    let c = curve_curve(&a, &b);
    assert!(near(c.distance, 2.0, 1e-12), "{c:?}");
    assert!(near(c.on_first[0], 0.3, 1e-10));
    // Segments that stop short: nearest at an end of each.
    let a = line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let b = line([2.0, 1.0, 0.0], [3.0, 1.0, 0.0]);
    let c = curve_curve(&a, &b);
    assert!(near(c.distance, 2f64.sqrt(), 1e-12), "{c:?}");
    assert_eq!((c.first[0], c.second[0]), (1.0, 0.0));
    // A circle and a line past it, and a line through it.
    let ring = circle([0.0; 3], X, Y, 1.0).unwrap();
    let past = line([-5.0, 3.0, 0.0], [5.0, 3.0, 0.0]);
    assert!(near(curve_curve(&ring, &past).distance, 2.0, 1e-10));
    let through = line([-5.0, 0.5, 0.0], [5.0, 0.5, 0.0]);
    assert!(curve_curve(&ring, &through).distance < 1e-10);
}

#[test]
fn the_nearest_points_of_a_curve_and_a_surface() {
    let ball = sphere([0.0; 3], Z, 1.0).unwrap();
    let ring = circle([0.0; 3], X, Y, 3.0).unwrap();
    assert!(near(curve_surface(&ring, &ball).distance, 2.0, 1e-10));
    let above = line([-1.0, -1.0, 2.0], [1.0, 1.0, 2.0]);
    let floor = bilinear([
        [-2.0, -2.0, 0.0],
        [2.0, -2.0, 0.0],
        [2.0, 2.0, 0.0],
        [-2.0, 2.0, 0.0],
    ]);
    let c = curve_surface(&above, &floor);
    assert!(near(c.distance, 2.0, 1e-12), "{c:?}");
    // A line piercing the sphere.
    let pierce = line([-3.0, 0.2, 0.1], [3.0, 0.2, 0.1]);
    assert!(curve_surface(&pierce, &ball).distance < 1e-10);
}

#[test]
fn the_nearest_points_of_two_surfaces() {
    let a = sphere([0.0; 3], Z, 1.0).unwrap();
    let b = sphere([5.0, 0.0, 0.0], Z, 1.5).unwrap();
    let c = surface_surface(&a, &b);
    assert!(near(c.distance, 2.5, 1e-10), "{c:?}");
    assert!(
        near(c.on_first[0], 1.0, 1e-6) && near(c.on_second[0], 3.5, 1e-6),
        "{c:?}"
    );
    let overlapping = sphere([1.5, 0.0, 0.0], Z, 1.0).unwrap();
    assert!(surface_surface(&a, &overlapping).distance < 1e-10);
    let tube = cylinder([0.0, 0.0, -1.0], Z, 1.0, 2.0).unwrap();
    let wall = bilinear([
        [3.0, -2.0, -2.0],
        [3.0, 2.0, -2.0],
        [3.0, 2.0, 2.0],
        [3.0, -2.0, 2.0],
    ]);
    assert!(near(surface_surface(&tube, &wall).distance, 2.0, 1e-10));
}

#[test]
fn the_hausdorff_distance_of_concentric_circles_is_the_gap_between_them() {
    let a = circle([0.0; 3], X, Y, 1.0).unwrap();
    let b = circle([0.0; 3], X, Y, 1.5).unwrap();
    let h = hausdorff(Shape::Curve(&a), Shape::Curve(&b), 64);
    assert!(near(h, 0.5, 1e-10), "{h}");
    // A segment and a longer one along it: the far end of the longer.
    let short = line([0.0; 3], [1.0, 0.0, 0.0]);
    let long = line([0.0; 3], [3.0, 0.0, 0.0]);
    let h = hausdorff(Shape::Curve(&short), Shape::Curve(&long), 31);
    assert!(near(h, 2.0, 1e-12), "{h}");
}

/// Started from a seed near the answer, a projection lands where the full
/// search does, to the last digits; started from none, it is the full
/// search.
#[test]
fn a_projection_from_a_seed_lands_where_the_full_search_does() {
    let s = sphere([0.0; 3], Z, 1.5).unwrap();
    let c = circle([0.0; 3], X, Y, 2.0).unwrap();
    for p in scattered(50, [-3.0; 3], [3.0; 3]) {
        let (uv, q, d) = s.project(p);
        let near = [uv[0] + 0.03, uv[1] - 0.02];
        let (_, q2, d2) = s.project_from(p, &[near]);
        assert!(apart(q, q2) < 1e-11 && (d - d2).abs() < 1e-12, "{p:?}");
        assert_eq!(s.project_from(p, &[]), s.project(p));
        let (t, q, _) = c.project(p);
        let (_, q2, _) = c.project_from(p, &[t + 0.02]);
        assert!(apart(q, q2) < 1e-11, "{p:?}");
    }
}
