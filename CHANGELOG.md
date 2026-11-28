# Changelog

## Unreleased

- **The library.** Rational B-spline curves and surfaces: evaluation and
  derivatives, knot insertion, splitting, exact degree elevation, curves
  made compatible; lines, Bézier curves, arcs, circles, extrusions and
  surfaces of revolution — cylinders, cones, spheres and tori, exact;
  projection of a point; the nearest points of two curves, a curve and a
  surface, and two surfaces; and the Hausdorff distance, sampled.
- **The playground**, for curves: control points to drag and weigh, knots
  to drag, a knot to insert, the degree to elevate; the basis functions,
  plain or rational, the de Boor construction, the tangent and osculating
  circle, the curvature comb; and a second curve to measure against.
- **Surfaces in the playground.** A patch, a saddle, and the exact sphere,
  cylinder, cone and torus, turned round in 3D: the control net, with
  points to drag and weigh; the curves at the knots; a checkerboard of the
  parameterisation; the point S(u, v) with ∂u, ∂v and the normal, and how
  it is worked out — every column of the net at u, then the curve of
  constant u at v; the basis along u and along v, each with knots to drag;
  a knot inserted or the degree elevated in either direction; and the
  distance to a sphere or a circle, with the Hausdorff distance to a sphere.
- **Both views drawn with Babylon.js**, as in gecko-rs: lines a fixed
  number of pixels thick, points a fixed number of pixels across, surfaces
  lit from the eye with real depth, and the control net and what is being
  explained drawn over them. The surface view turns, pans and zooms with
  Babylon's own camera.
- **Surfaces, edited:** `Surface::with_point`, `with_weight`, `with_knots`.
