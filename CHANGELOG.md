# Changelog

## 0.3.0

What a curved blocking needs to keep its cells' shapes across cuts,
pillows and smoothing.

- **`Spline`**, a tensor-product B-spline of one, two or three parameters
  whose values are weighted points: a rational curve, surface or volume
  before it is projected, and closed under sums and differences, which a
  NURBS is not. Knot insertion, refinement, degree elevation, splits,
  pieces, iso-curves and iso-surfaces, a direction reversed or the
  directions reordered — all exact; two splines brought onto one footing
  (`compatible`, `onto`); and `fit_interior`, the least-squares fit of the
  interior control points to a grid of values with the boundary kept,
  solved one direction at a time, which on a grid is the whole tensor fit.
- `Curve::homogeneous`, `Surface::homogeneous`, `Volume::homogeneous`, and
  back with `Spline::to_curve`, `to_surface`, `to_volume`.
- `knot_union`: every knot of two vectors, each as often as the more of
  the two has it.

## 0.2.0

What curved blocks are built from: NURBS all the way, rational, exact.

- **`Volume`**, a rational trivariate B-spline: evaluation, the three
  partial derivatives and the Jacobian, a boundary face as a `Surface`,
  knot insertion, degree elevation and refinement along each direction.
- **`Surface::coons`**, the Coons patch of four rational curves, and
  **`Volume::tfi`**, the transfinite volume of six rational surfaces: built
  in homogeneous coordinates and on control points, so exact. A patch of
  two arcs and two radii is the annulus between them; the volume of a
  thick cylinder's six faces is the thick cylinder.
- **`Curve::with_unit_end_weights`**: the same curve, reparametrized, with a
  weight of one at each end — what lets rational curves meet as weighted
  points at the corners of a patch.
- **`merged_knots`** and **`Curve::refined_to`**: the coarsest knot vector
  several curves refine to, and a curve on it.
- **`Curve::fit`**, a least-squares curve on given knots, its ends exact
  and, if asked, its end tangents; **`Surface::refit_interior`**, a
  surface's interior control points fitted to points, its boundary and
  weights kept.

## 0.1.3

Projections 3.7 times faster from a sampling, 6.5 times from a seed, to
the same bits.

- **No allocation in evaluation.** The basis functions and their first and
  second derivatives, and a curve's or a surface's derivatives up to the
  second, in arrays on the stack for degrees up to eight: the same
  operations in the same order as before, so the same numbers. Two thirds
  of the time a projection took went to allocating and freeing vectors.
- **Each shape evaluated once per Newton step**, to second order, instead
  of three times; a trial step evaluates the point alone, and the slopes
  only when the step is not plainly closer.

## 0.1.2

- **A projection from where it already is.** `Curve::project_from` and
  `Surface::project_from` start the search from parameters given — a
  tessellation's, say — instead of sampling the whole shape first; and
  `distance::closest_from` does the same for any two shapes. Where the
  seeds lead, at a fraction of the cost: what gecko-rs's exact geometry
  projects every node of a mesh with.

## 0.1.1

Projections exact to 1e-11, where they were off by up to a few 1e-10, or
by 2e-3 near the apex of a cone. What gecko-rs's exact geometry found.

- **Newton, not Gauss–Newton.** The nearest-point search uses the true
  Hessian of the squared distance, the shapes' second derivatives included.
  A point farther off a curved shape than its radius overshot at every
  step, and crept.
- **"No farther" up to the rounding.** The last steps are kept when they
  flatten the gradient without moving the squared distance by more than its
  own rounding — far more than an epsilon of it for a point just off a
  shape.
- **One seed per point of space.** The apex of a cone, a pole of a sphere,
  is a whole row of samples: eight seeds there were one seed, from which the
  angle round the axis could not be found.

## 0.1.0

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
- **The playground tested in a browser.** Playwright drives both pages
  in Chromium: points dragged land under the pointer, lines and surfaces
  are still drawn after a redraw, knot insertion and degree elevation leave
  the shape where it was, a refused knot says so, and distances match the
  exact ones. Part of `check.sh`.
- **No more flicker when something moves.** A redraw is built hidden and
  takes the place of the picture on screen only once every mesh in it is
  ready to draw. Before, half the frames of a drag showed nothing at all.
  Drags are faster too.
- **Lines as thick as asked on a first visit to Surfaces.** They were made
  for the size the view had hidden — 300 by 150 — and came out a third as
  thick until the next redraw. Lines also follow the view when it is
  resized.
- **A view's border drawn inside it**, so the box a pointer is measured in
  is the one drawn on: a point dragged on a surface landed a pixel off.
- **Surfaces, edited:** `Surface::with_point`, `with_weight`, `with_knots`.
