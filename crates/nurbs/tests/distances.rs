//! Distances, against answers known in closed form — minima inside the
//! shapes, on their boundaries, and where they touch.

#![allow(clippy::needless_range_loop)]

use nurbs::distance::{curve_curve, curve_surface, hausdorff, surface_surface};
use nurbs::shapes::{bilinear, circle, cylinder, line, sphere};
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
