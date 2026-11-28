//! The `nurbs` crate for a browser: a curve as an object, numbers in and
//! out as flat arrays — `[x, y, z, x, y, z, …]` for points — so nothing
//! has to be serialised on either side.

use nurbs::distance::{curve_curve, curve_surface, hausdorff, surface_surface};
use nurbs::{shapes, Curve, Shape, Surface};
use wasm_bindgen::prelude::*;

fn err(e: nurbs::NurbsError) -> JsError {
    JsError::new(&e.to_string())
}

fn triples(flat: &[f64]) -> Vec<[f64; 3]> {
    flat.as_chunks::<3>().0.to_vec()
}

fn flat(points: &[[f64; 3]]) -> Vec<f64> {
    points.iter().flatten().copied().collect()
}

/// A NURBS curve.
#[wasm_bindgen]
pub struct NurbsCurve {
    inner: Curve,
}

#[wasm_bindgen]
impl NurbsCurve {
    /// A curve from its degree, knots, control points and weights.
    #[wasm_bindgen(constructor)]
    pub fn new(
        degree: usize,
        knots: Vec<f64>,
        points: Vec<f64>,
        weights: Vec<f64>,
    ) -> Result<NurbsCurve, JsError> {
        Curve::new(degree, knots, triples(&points), weights)
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    /// A clamped B-spline with evenly spaced knots.
    pub fn uniform(degree: usize, points: Vec<f64>) -> Result<NurbsCurve, JsError> {
        Curve::uniform(degree, triples(&points))
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    /// The exact circle round `(cx, cy)` in the plane z = 0.
    pub fn circle(cx: f64, cy: f64, radius: f64) -> Result<NurbsCurve, JsError> {
        shapes::circle([cx, cy, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], radius)
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    pub fn degree(&self) -> usize {
        self.inner.degree()
    }

    pub fn knots(&self) -> Vec<f64> {
        self.inner.knots().to_vec()
    }

    pub fn points(&self) -> Vec<f64> {
        flat(self.inner.points())
    }

    pub fn weights(&self) -> Vec<f64> {
        self.inner.weights().to_vec()
    }

    /// `[start, end]` of the parameter.
    pub fn domain(&self) -> Vec<f64> {
        let (a, b) = self.inner.domain();
        vec![a, b]
    }

    pub fn multiplicity(&self, u: f64) -> usize {
        self.inner.multiplicity(u)
    }

    pub fn greville(&self) -> Vec<f64> {
        self.inner.greville()
    }

    #[wasm_bindgen(js_name = withPoint)]
    pub fn with_point(&self, i: usize, x: f64, y: f64, z: f64) -> Result<NurbsCurve, JsError> {
        self.inner
            .with_point(i, [x, y, z])
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    #[wasm_bindgen(js_name = withWeight)]
    pub fn with_weight(&self, i: usize, w: f64) -> Result<NurbsCurve, JsError> {
        self.inner
            .with_weight(i, w)
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    #[wasm_bindgen(js_name = withKnots)]
    pub fn with_knots(&self, knots: Vec<f64>) -> Result<NurbsCurve, JsError> {
        self.inner
            .with_knots(knots)
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    pub fn eval(&self, u: f64) -> Vec<f64> {
        self.inner.eval(u).to_vec()
    }

    /// `count` points at evenly spaced parameters.
    pub fn sample(&self, count: usize) -> Vec<f64> {
        flat(&self.inner.sample(count))
    }

    /// Every basis function at `count` evenly spaced parameters: row by
    /// row, one value per control point. Rational — the weights included
    /// — when `rational` is true.
    pub fn basis(&self, count: usize, rational: bool) -> Vec<f64> {
        let (a, b) = self.inner.domain();
        let count = count.max(2);
        (0..count)
            .flat_map(|i| {
                let u = a + (b - a) * i as f64 / (count - 1) as f64;
                if rational {
                    self.inner.rational_basis_at(u)
                } else {
                    self.inner.basis_at(u)
                }
            })
            .collect()
    }

    /// The de Boor construction at `u`, every level's points one after the
    /// other: `degree + 1` of them, then one fewer each level, down to one.
    #[wasm_bindgen(js_name = deBoor)]
    pub fn de_boor(&self, u: f64) -> Vec<f64> {
        self.inner.de_boor(u).iter().flat_map(|l| flat(l)).collect()
    }

    /// The same curve moved by `(dx, dy, dz)`.
    pub fn moved(&self, dx: f64, dy: f64, dz: f64) -> Result<NurbsCurve, JsError> {
        let points = self
            .inner
            .points()
            .iter()
            .map(|p| [p[0] + dx, p[1] + dy, p[2] + dz])
            .collect();
        Curve::new(
            self.inner.degree(),
            self.inner.knots().to_vec(),
            points,
            self.inner.weights().to_vec(),
        )
        .map(|inner| NurbsCurve { inner })
        .map_err(err)
    }

    /// The unit tangent at `u`.
    pub fn tangent(&self, u: f64) -> Vec<f64> {
        self.inner.tangent(u).to_vec()
    }

    /// The curvature vector at `u`: towards the centre of the osculating
    /// circle, one over its radius long.
    pub fn curvature(&self, u: f64) -> Vec<f64> {
        self.inner.curvature(u).to_vec()
    }

    /// Points along the curve and the curvature vector at each:
    /// `[x, y, z, kx, ky, kz, …]`.
    #[wasm_bindgen(js_name = curvatureComb)]
    pub fn curvature_comb(&self, count: usize) -> Vec<f64> {
        let (a, b) = self.inner.domain();
        let count = count.max(2);
        (0..count)
            .flat_map(|i| {
                let u = a + (b - a) * i as f64 / (count - 1) as f64;
                let p = self.inner.eval(u);
                let k = self.inner.curvature(u);
                [p[0], p[1], p[2], k[0], k[1], k[2]]
            })
            .collect()
    }

    #[wasm_bindgen(js_name = insertKnot)]
    pub fn insert_knot(&self, u: f64) -> Result<NurbsCurve, JsError> {
        self.inner
            .insert_knot(u)
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    pub fn elevate(&self, by: usize) -> Result<NurbsCurve, JsError> {
        self.inner
            .elevate(by)
            .map(|inner| NurbsCurve { inner })
            .map_err(err)
    }

    /// The piece before `u`.
    #[wasm_bindgen(js_name = splitBefore)]
    pub fn split_before(&self, u: f64) -> Result<NurbsCurve, JsError> {
        self.inner
            .split(u)
            .map(|(inner, _)| NurbsCurve { inner })
            .map_err(err)
    }

    /// The piece after `u`.
    #[wasm_bindgen(js_name = splitAfter)]
    pub fn split_after(&self, u: f64) -> Result<NurbsCurve, JsError> {
        self.inner
            .split(u)
            .map(|(_, inner)| NurbsCurve { inner })
            .map_err(err)
    }

    /// The nearest point to `(x, y, z)`: `[u, x, y, z, distance]`.
    pub fn project(&self, x: f64, y: f64, z: f64) -> Vec<f64> {
        let (u, p, d) = self.inner.project([x, y, z]);
        vec![u, p[0], p[1], p[2], d]
    }

    /// The nearest points of this curve and another:
    /// `[distance, s, t, ax, ay, az, bx, by, bz]`.
    #[wasm_bindgen(js_name = distanceTo)]
    pub fn distance_to(&self, other: &NurbsCurve) -> Vec<f64> {
        let c = curve_curve(&self.inner, &other.inner);
        let (a, b) = (c.on_first, c.on_second);
        vec![
            c.distance,
            c.first[0],
            c.second[0],
            a[0],
            a[1],
            a[2],
            b[0],
            b[1],
            b[2],
        ]
    }

    /// The Hausdorff distance to another curve, sampled.
    #[wasm_bindgen(js_name = hausdorffTo)]
    pub fn hausdorff_to(&self, other: &NurbsCurve, samples: usize) -> f64 {
        hausdorff(
            Shape::Curve(&self.inner),
            Shape::Curve(&other.inner),
            samples,
        )
    }
}

/// A NURBS surface. Control points and weights go in and out row by row:
/// `(i, j)` is the `i`-th along `u` and the `j`-th along `v`, at
/// `i * count_v + j`.
#[wasm_bindgen]
pub struct NurbsSurface {
    inner: Surface,
}

fn grid<T: Copy>(flat: &[T], cols: usize) -> Vec<Vec<T>> {
    flat.chunks(cols.max(1)).map(|r| r.to_vec()).collect()
}

fn surface(r: Result<Surface, nurbs::NurbsError>) -> Result<NurbsSurface, JsError> {
    r.map(|inner| NurbsSurface { inner }).map_err(err)
}

#[wasm_bindgen]
impl NurbsSurface {
    /// A surface from its degrees, knots, `count_u × count_v` control
    /// points and their weights.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        degree_u: usize,
        degree_v: usize,
        knots_u: Vec<f64>,
        knots_v: Vec<f64>,
        count_v: usize,
        points: Vec<f64>,
        weights: Vec<f64>,
    ) -> Result<NurbsSurface, JsError> {
        let points = grid(&triples(&points), count_v);
        let weights = grid(&weights, count_v);
        surface(Surface::new(
            [degree_u, degree_v],
            [knots_u, knots_v],
            points,
            weights,
        ))
    }

    pub fn sphere(radius: f64) -> Result<NurbsSurface, JsError> {
        surface(shapes::sphere([0.0; 3], [0.0, 0.0, 1.0], radius))
    }

    pub fn cylinder(radius: f64, height: f64) -> Result<NurbsSurface, JsError> {
        surface(shapes::cylinder(
            [0.0, 0.0, -height / 2.0],
            [0.0, 0.0, 1.0],
            radius,
            height,
        ))
    }

    pub fn cone(r0: f64, r1: f64, height: f64) -> Result<NurbsSurface, JsError> {
        surface(shapes::cone(
            [0.0, 0.0, -height / 2.0],
            [0.0, 0.0, 1.0],
            r0,
            r1,
            height,
        ))
    }

    pub fn torus(major: f64, minor: f64) -> Result<NurbsSurface, JsError> {
        surface(shapes::torus([0.0; 3], [0.0, 0.0, 1.0], major, minor))
    }

    /// The same surface moved by `(dx, dy, dz)`.
    pub fn moved(&self, dx: f64, dy: f64, dz: f64) -> Result<NurbsSurface, JsError> {
        let s = &self.inner;
        let points = s
            .points()
            .iter()
            .map(|r| {
                r.iter()
                    .map(|p| [p[0] + dx, p[1] + dy, p[2] + dz])
                    .collect()
            })
            .collect();
        let [ku, kv] = s.knots();
        surface(Surface::new(
            s.degree(),
            [ku.to_vec(), kv.to_vec()],
            points,
            s.weights().to_vec(),
        ))
    }

    /// `[degree_u, degree_v]`.
    pub fn degree(&self) -> Vec<usize> {
        self.inner.degree().to_vec()
    }

    /// `[count_u, count_v]`.
    pub fn counts(&self) -> Vec<usize> {
        vec![self.inner.points().len(), self.inner.points()[0].len()]
    }

    #[wasm_bindgen(js_name = knotsU)]
    pub fn knots_u(&self) -> Vec<f64> {
        self.inner.knots()[0].to_vec()
    }

    #[wasm_bindgen(js_name = knotsV)]
    pub fn knots_v(&self) -> Vec<f64> {
        self.inner.knots()[1].to_vec()
    }

    pub fn points(&self) -> Vec<f64> {
        self.inner.points().iter().flat_map(|r| flat(r)).collect()
    }

    pub fn weights(&self) -> Vec<f64> {
        self.inner.weights().iter().flatten().copied().collect()
    }

    /// `[u0, u1, v0, v1]`.
    pub fn domain(&self) -> Vec<f64> {
        let [(a, b), (c, d)] = self.inner.domain();
        vec![a, b, c, d]
    }

    #[wasm_bindgen(js_name = withPoint)]
    pub fn with_point(
        &self,
        i: usize,
        j: usize,
        x: f64,
        y: f64,
        z: f64,
    ) -> Result<NurbsSurface, JsError> {
        surface(self.inner.with_point(i, j, [x, y, z]))
    }

    #[wasm_bindgen(js_name = withWeight)]
    pub fn with_weight(&self, i: usize, j: usize, w: f64) -> Result<NurbsSurface, JsError> {
        surface(self.inner.with_weight(i, j, w))
    }

    /// Other knots along `u` (`direction` 0) or `v` (1).
    #[wasm_bindgen(js_name = withKnots)]
    pub fn with_knots(&self, direction: usize, knots: Vec<f64>) -> Result<NurbsSurface, JsError> {
        surface(self.inner.with_knots(direction, knots))
    }

    pub fn eval(&self, u: f64, v: f64) -> Vec<f64> {
        self.inner.eval(u, v).to_vec()
    }

    /// The point, `∂u` and `∂v` at `(u, v)`: nine numbers.
    pub fn frame(&self, u: f64, v: f64) -> Vec<f64> {
        let d = self.inner.derivatives(u, v, 1);
        [d[0][0], d[1][0], d[0][1]].concat()
    }

    pub fn normal(&self, u: f64, v: f64) -> Vec<f64> {
        self.inner.normal(u, v).to_vec()
    }

    /// Points on a grid of `count_u × count_v` evenly spaced parameters,
    /// row by row along `u`.
    pub fn sample(&self, count_u: usize, count_v: usize) -> Vec<f64> {
        self.inner
            .sample([count_u, count_v])
            .iter()
            .flat_map(|r| flat(r))
            .collect()
    }

    /// The curve of constant `v`, running along `u`.
    #[wasm_bindgen(js_name = isoU)]
    pub fn iso_u(&self, v: f64) -> NurbsCurve {
        NurbsCurve {
            inner: self.inner.iso_u(v),
        }
    }

    /// The curve of constant `u`, running along `v`.
    #[wasm_bindgen(js_name = isoV)]
    pub fn iso_v(&self, u: f64) -> NurbsCurve {
        NurbsCurve {
            inner: self.inner.iso_v(u),
        }
    }

    #[wasm_bindgen(js_name = insertKnotU)]
    pub fn insert_knot_u(&self, u: f64) -> Result<NurbsSurface, JsError> {
        surface(self.inner.insert_knot_u(u))
    }

    #[wasm_bindgen(js_name = insertKnotV)]
    pub fn insert_knot_v(&self, v: f64) -> Result<NurbsSurface, JsError> {
        surface(self.inner.insert_knot_v(v))
    }

    #[wasm_bindgen(js_name = elevateU)]
    pub fn elevate_u(&self, by: usize) -> Result<NurbsSurface, JsError> {
        surface(self.inner.elevate_u(by))
    }

    #[wasm_bindgen(js_name = elevateV)]
    pub fn elevate_v(&self, by: usize) -> Result<NurbsSurface, JsError> {
        surface(self.inner.elevate_v(by))
    }

    /// The nearest point to `(x, y, z)`: `[u, v, x, y, z, distance]`.
    pub fn project(&self, x: f64, y: f64, z: f64) -> Vec<f64> {
        let ([u, v], p, d) = self.inner.project([x, y, z]);
        vec![u, v, p[0], p[1], p[2], d]
    }

    /// The nearest points of this surface and another:
    /// `[distance, u, v, u', v', ax, ay, az, bx, by, bz]`.
    #[wasm_bindgen(js_name = distanceTo)]
    pub fn distance_to(&self, other: &NurbsSurface) -> Vec<f64> {
        let c = surface_surface(&self.inner, &other.inner);
        [
            vec![c.distance],
            c.first,
            c.second,
            c.on_first.to_vec(),
            c.on_second.to_vec(),
        ]
        .concat()
    }

    /// The nearest points of this surface and a curve:
    /// `[distance, u, v, t, ax, ay, az, bx, by, bz]`, `a` on the surface.
    #[wasm_bindgen(js_name = distanceToCurve)]
    pub fn distance_to_curve(&self, curve: &NurbsCurve) -> Vec<f64> {
        let c = curve_surface(&curve.inner, &self.inner);
        [
            vec![c.distance],
            c.second,
            c.first,
            c.on_second.to_vec(),
            c.on_first.to_vec(),
        ]
        .concat()
    }

    /// The Hausdorff distance to another surface, from `samples` points
    /// along each parameter of each.
    #[wasm_bindgen(js_name = hausdorffTo)]
    pub fn hausdorff_to(&self, other: &NurbsSurface, samples: usize) -> f64 {
        hausdorff(
            Shape::Surface(&self.inner),
            Shape::Surface(&other.inner),
            samples,
        )
    }
}
