# nurbs-rs

NURBS curves, surfaces and volumes in Rust, and a page to learn them on.

- **`nurbs`** — the library: evaluation and derivatives, knot insertion and
  splitting, degree elevation, curves made compatible, the exact conics and
  quadrics, projection of a point, distances between curves and surfaces,
  least-squares fits, Coons patches and transfinite volumes. No
  dependencies.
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
| `Curve` | rational B-spline curve: `eval`, `derivatives`, `tangent`, `curvature`, `de_boor`, `basis_at`, `insert_knot`, `split`, `elevate`, `compatible`, `refined_to`, `with_unit_end_weights`, `reversed`, `project`, `fit` |
| `Surface` | rational tensor-product surface: `eval`, `derivatives`, `normal`, `iso_u` / `iso_v`, `insert_knot_u` / `_v`, `elevate_u` / `_v`, `project`, `coons`, `refit_interior` |
| `Volume` | rational trivariate volume: `eval`, `derivatives`, `jacobian`, `face`, `insert_knot`, `elevate`, `refined_to`, `tfi` |
| `Spline` | a curve, surface or volume in homogeneous coordinates, where they can be added and taken apart: `plus`, `minus`, `compatible`, `onto`, `split`, `piece`, `iso`, `reversed`, `permuted`, `fit_interior`, and `homogeneous` / `to_curve` / `to_surface` / `to_volume` |
| `merged_knots` | the coarsest knot vector several refine to |
| `shapes` | `line`, `bezier`, `arc`, `circle`, `bilinear`, `extrude`, `revolve`, `cylinder`, `cone`, `sphere`, `torus` — the round ones exact |
| `distance` | `curve_curve`, `curve_surface`, `surface_surface`: the nearest points and how far apart; `hausdorff`, sampled |

Degree elevation is exact: the elevated curve is the same curve in a larger
spline space, found by interpolating at that space's Greville abscissae.
The distances share one search — seeds from a fixed sampling, then a
damped, bounded Gauss–Newton — so a minimum on an end of a curve or an edge
of a surface is found the same way as one inside.

A Coons patch of rational curves, and the transfinite volume of rational
surfaces, are built in homogeneous coordinates — the weighted points blended,
each boundary first given unit end weights so neighbours meet at the same
weighted corner — and on control points, by the Greville abscissae, since a
B-spline space reproduces linear functions with those as coefficients: they
are exact, not fitted. A patch of two arcs and two radii is the annulus
between them, a volume of a thick cylinder's faces the thick cylinder.

## Building

Once:

```bash
cargo install wasm-pack                  # if it is not on the PATH
rustup target add wasm32-unknown-unknown
cd playground && npm install             # Babylon.js, Vite, TypeScript, Playwright
npx playwright install chromium          # the browser the page is tested in
```

Then, from the top of the repository:

```bash
./check.sh    # formatting, lint, the library's tests, the module, the page, and the page in a browser
```

It tests the page on port 4174, stopping whatever is there; `NURBS_PORT=4176
./check.sh` leaves a preview of your own running.

To use the page yourself, the module built first (`check.sh` does it, or
the `wasm-pack build` line in it):

```bash
cd playground && npx vite                # live, at http://localhost:5173, reloaded on every change
cd playground && npm run preview         # the built page, at http://localhost:4174
```

The browser tests alone, the page built: `cd playground && npx playwright
test` — or `npx playwright test --headed` to watch them.

## Licence

AGPL-3.0-only, as gecko-rs.
