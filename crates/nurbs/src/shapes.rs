//! The shapes every course starts with, built exactly.
//!
//! A circle is not a polynomial curve, but it is a rational one: a quarter
//! of it is a quadratic with its middle weight `√2 / 2`. Everything round
//! here — circles, cylinders, cones, spheres, tori — is built from that, so
//! a point on one of them is on the true shape to rounding.

use crate::curve::clamped_uniform;
use crate::vector::{add, cross, scale, sub, unit, V3};
use crate::{Curve, NurbsError, Surface};

/// The straight segment from `a` to `b`, degree one.
pub fn line(a: V3, b: V3) -> Curve {
    Curve::bspline(1, vec![0.0, 0.0, 1.0, 1.0], vec![a, b]).expect("two points make a line")
}

/// The Bézier curve on these control points: degree one less than how
/// many there are, on [0, 1].
pub fn bezier(points: Vec<V3>) -> Result<Curve, NurbsError> {
    let degree = points.len().saturating_sub(1);
    Curve::bspline(degree, clamped_uniform(degree, points.len()), points)
}

/// An arc of `quarters` quarter-turns, one to four, round `center` with
/// radius `radius`: from `center + radius x` towards `center + radius y`,
/// and on round. `x` and `y` are made a unit, and `y` square to `x`.
pub fn arc(center: V3, x: V3, y: V3, radius: f64, quarters: usize) -> Result<Curve, NurbsError> {
    let quarters = quarters.clamp(1, 4);
    let x = unit(x).ok_or(NurbsError::Point(0))?;
    let y = unit(sub(y, scale(x, crate::vector::dot(y, x)))).ok_or(NurbsError::Point(1))?;
    let toward = [x, y, scale(x, -1.0), scale(y, -1.0)];
    let s = 0.5f64.sqrt();
    let mut points = Vec::with_capacity(2 * quarters + 1);
    let mut weights = Vec::with_capacity(2 * quarters + 1);
    for q in 0..quarters {
        let (a, b) = (toward[q], toward[(q + 1) % 4]);
        if q == 0 {
            points.push(add(center, scale(a, radius)));
            weights.push(1.0);
        }
        points.push(add(center, scale(add(a, b), radius)));
        weights.push(s);
        points.push(add(center, scale(b, radius)));
        weights.push(1.0);
    }
    let mut knots = vec![0.0; 3];
    for q in 1..quarters {
        let k = q as f64 / quarters as f64;
        knots.extend([k, k]);
    }
    knots.extend([1.0; 3]);
    Curve::new(2, knots, points, weights)
}

/// The whole circle round `center` in the plane of `x` and `y`.
pub fn circle(center: V3, x: V3, y: V3, radius: f64) -> Result<Curve, NurbsError> {
    arc(center, x, y, radius, 4)
}

/// The flat quadrilateral with these four corners, in order round it:
/// bilinear, degree one each way.
pub fn bilinear(corners: [V3; 4]) -> Surface {
    let k = vec![0.0, 0.0, 1.0, 1.0];
    Surface::new(
        [1, 1],
        [k.clone(), k],
        vec![vec![corners[0], corners[3]], vec![corners[1], corners[2]]],
        vec![vec![1.0; 2]; 2],
    )
    .expect("four points make a patch")
}

/// The surface swept by `curve` moving straight along `by`: the curve
/// along `u`, the sweep along `v`.
pub fn extrude(curve: &Curve, by: V3) -> Surface {
    let points = curve
        .points()
        .iter()
        .map(|p| vec![*p, add(*p, by)])
        .collect();
    let weights = curve.weights().iter().map(|w| vec![*w; 2]).collect();
    Surface::new(
        [curve.degree(), 1],
        [curve.knots().to_vec(), vec![0.0, 0.0, 1.0, 1.0]],
        points,
        weights,
    )
    .expect("a valid curve sweeps a valid surface")
}

/// The surface swept by `profile` turning a whole turn round the axis
/// through `origin` along `axis`: the profile along `u`, the turn along
/// `v`. Each control point of the profile becomes a circle's nine.
pub fn revolve(profile: &Curve, origin: V3, axis: V3) -> Result<Surface, NurbsError> {
    let axis = unit(axis).ok_or(NurbsError::Point(0))?;
    let s = 0.5f64.sqrt();
    // The nine control points of the unit circle, as (along the radius,
    // along the radius turned a quarter), and their weights.
    let unit_circle: [(f64, f64, f64); 9] = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, s),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, s),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, s),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, s),
        (1.0, 0.0, 1.0),
    ];
    let mut points = Vec::with_capacity(profile.points().len());
    let mut weights = Vec::with_capacity(profile.points().len());
    for (p, w) in profile.points().iter().zip(profile.weights()) {
        let rel = sub(*p, origin);
        let foot = add(origin, scale(axis, crate::vector::dot(rel, axis)));
        // The radius, and the radius a quarter-turn on: on the axis both
        // are nought, and the nine points are one.
        let r = sub(*p, foot);
        let t = cross(axis, r);
        points.push(
            unit_circle
                .iter()
                .map(|(a, b, _)| add(foot, add(scale(r, *a), scale(t, *b))))
                .collect(),
        );
        weights.push(unit_circle.iter().map(|(_, _, c)| w * c).collect());
    }
    let turn = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    Surface::new(
        [profile.degree(), 2],
        [profile.knots().to_vec(), turn],
        points,
        weights,
    )
}

/// The cylinder of `radius` round the axis from `base`, `height` long
/// along `axis`.
pub fn cylinder(base: V3, axis: V3, radius: f64, height: f64) -> Result<Surface, NurbsError> {
    let (a, x) = frame(axis)?;
    let foot = add(base, scale(x, radius));
    revolve(&line(foot, add(foot, scale(a, height))), base, a)
}

/// The cone, or truncated cone, from radius `r0` at `base` to `r1` at
/// `height` along `axis`.
pub fn cone(base: V3, axis: V3, r0: f64, r1: f64, height: f64) -> Result<Surface, NurbsError> {
    let (a, x) = frame(axis)?;
    let bottom = add(base, scale(x, r0));
    let top = add(add(base, scale(a, height)), scale(x, r1));
    revolve(&line(bottom, top), base, a)
}

/// The sphere of `radius` round `center`, its poles along `axis`.
pub fn sphere(center: V3, axis: V3, radius: f64) -> Result<Surface, NurbsError> {
    let (a, x) = frame(axis)?;
    let meridian = arc(center, scale(a, -1.0), x, radius, 2)?;
    revolve(&meridian, center, a)
}

/// The torus round `center` and `axis`: a circle of radius `minor` whose
/// centre runs round a circle of radius `major`.
pub fn torus(center: V3, axis: V3, major: f64, minor: f64) -> Result<Surface, NurbsError> {
    let (a, x) = frame(axis)?;
    let tube = circle(add(center, scale(x, major)), x, a, minor)?;
    revolve(&tube, center, a)
}

/// A unit axis, and a unit direction square to it.
fn frame(axis: V3) -> Result<(V3, V3), NurbsError> {
    let a = unit(axis).ok_or(NurbsError::Point(0))?;
    let other = if a[0].abs() <= a[1].abs() && a[0].abs() <= a[2].abs() {
        [1.0, 0.0, 0.0]
    } else if a[1].abs() <= a[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let x = unit(cross(cross(a, other), a)).ok_or(NurbsError::Point(1))?;
    Ok((a, x))
}
