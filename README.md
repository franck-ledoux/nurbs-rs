# nurbs-rs

NURBS curves and surfaces in Rust, and a page to learn them on.

- **`nurbs`** — the library: evaluation and derivatives, knot insertion and
  splitting, degree elevation, curves made compatible, the exact conics and
  quadrics, projection of a point, and distances between curves and
  surfaces. No dependencies.
- **`nurbs-wasm`** — the library for a browser.
- **`playground`** — a teaching page, for curves and for surfaces. Drag the
  control points, weigh them, drag the knots, insert a knot, elevate the
  degree, and watch the basis functions, the de Boor construction, the
  curvature and the distance to another shape follow. A surface is turned
  round in 3D, with its control net, the curves at its knots, the frame at
  a point and the two curve evaluations a point of it is. Drawn with
  Babylon.js, as gecko-rs is.

It is the geometry under [gecko-rs](https://github.com/franck-ledoux/gecko-rs),
which uses it for curved blocks and CAD geometry, and it stands on its own.

## The same bits everywhere

Only the four operations and square roots — no maths library — so a curve
evaluated natively and in WebAssembly comes out bit for bit the same. The
searches start from fixed samplings and run a fixed iteration, so they are
deterministic too.

## What is in the library

| | |
| --- | --- |
| `Curve` | rational B-spline curve: `eval`, `derivatives`, `tangent`, `curvature`, `de_boor`, `basis_at`, `insert_knot`, `split`, `elevate`, `compatible`, `reversed`, `project` |
| `Surface` | rational tensor-product surface: `eval`, `derivatives`, `normal`, `iso_u` / `iso_v`, `insert_knot_u` / `_v`, `elevate_u` / `_v`, `project` |
| `shapes` | `line`, `bezier`, `arc`, `circle`, `bilinear`, `extrude`, `revolve`, `cylinder`, `cone`, `sphere`, `torus` — the round ones exact |
| `distance` | `curve_curve`, `curve_surface`, `surface_surface`: the nearest points and how far apart; `hausdorff`, sampled |

Degree elevation is exact: the elevated curve is the same curve in a larger
spline space, found by interpolating at that space's Greville abscissae.
The distances share one search — seeds from a fixed sampling, then a
damped, bounded Gauss–Newton — so a minimum on an end of a curve or an edge
of a surface is found the same way as one inside.

## Building

```bash
cargo test --workspace          # the library
cd playground && npm install    # once: Babylon.js, Vite, TypeScript
cargo install wasm-pack         # once, if it is not on the PATH
cd .. && ./check.sh             # everything, and the page into playground/dist
cd playground && npx vite       # the page, live
```

## Licence

AGPL-3.0-only, as gecko-rs.
