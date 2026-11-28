//! The `nurbs` crate for a browser: a curve as an object, numbers in and
//! out as flat arrays — `[x, y, z, x, y, z, …]` for points — so nothing
//! has to be serialised on either side.

use nurbs::distance::{curve_curve, hausdorff};
use nurbs::{shapes, Curve, Shape};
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
