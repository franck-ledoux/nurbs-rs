//! # nurbs
//!
//! Non-uniform rational B-spline curves, surfaces and volumes: evaluation
//! and derivatives, knot insertion and splitting, degree elevation, the
//! exact conics and quadrics, projection of a point, distances between
//! curves and surfaces, least-squares fits, and the Coons patch of four
//! curves and the transfinite volume of six surfaces.
//!
//! ## The same bits everywhere
//!
//! Nothing here calls a maths library: only the four operations and square
//! roots, which IEEE 754 rounds the same way on every platform. A curve
//! evaluated natively and in WebAssembly comes out bit for bit the same,
//! which is what lets a program built on this — a mesher whose page and
//! terminal must agree — replay a session exactly. The searches (projection,
//! distances) start from fixed samplings and run a fixed iteration, so they
//! are deterministic too.
//!
//! ## What is where
//!
//! - [`basis`] — the B-spline basis functions and their derivatives.
//! - [`Curve`] — a rational curve in space; a plane curve is one with z = 0.
//! - [`Surface`] — a rational tensor-product surface; [`Surface::coons`],
//!   the patch of four boundary curves.
//! - [`Volume`] — a rational trivariate volume; [`Volume::tfi`], the
//!   volume of six boundary surfaces.
//! - [`Curve::fit`] and [`Surface::refit_interior`] — least squares, on
//!   knots given.
//! - [`shapes`] — lines, Bézier curves, circular arcs and circles, and the
//!   surfaces made by extruding and revolving: cylinders, cones, spheres,
//!   tori — all exact.
//! - [`distance`] — the nearest points of two curves, of a curve and a
//!   surface, and of two surfaces; and the Hausdorff distance, sampled.
//!
//! The algorithms are, for the most part, those of Piegl and Tiller's *The
//! NURBS Book*; where they are not, the module says what they are instead.

// Coordinates by index — `for k in 0..3 { p[k] … }` — are how the formulas
// are written, and an iterator chain over three components says it worse.
#![allow(clippy::needless_range_loop)]

pub mod basis;
mod construct;
mod curve;
pub mod distance;
mod fit;
mod linalg;
pub mod shapes;
mod spline;
mod surface;
mod vector;
mod volume;

pub use curve::{merged_knots, Curve};
pub use distance::{Closest, Shape};
pub use spline::{union as knot_union, Spline};
pub use surface::Surface;
pub use volume::Volume;

use std::fmt;

/// What can go wrong building or changing a curve or a surface.
#[derive(Clone, Debug, PartialEq)]
pub enum NurbsError {
    /// Degree nought, or more control points' worth of degree than there
    /// are control points.
    Degree { degree: usize, points: usize },
    /// The knot vector is not the length the degree and the control points
    /// require.
    KnotCount { expected: usize, found: usize },
    /// A knot smaller than the one before it, or not a finite number.
    KnotOrder(usize),
    /// A weight that is not a positive finite number.
    Weight(usize),
    /// A control point that is not finite.
    Point(usize),
    /// The ends of the knot vector are not repeated degree + 1 times: what
    /// the operations that need a clamped curve refuse.
    NotClamped,
    /// A parameter outside the domain, or at an end where it cannot be.
    Parameter(f64),
    /// A knot already as many times as it can be, asked for once more.
    Multiplicity { knot: f64, multiplicity: usize },
    /// A knot inside the domain more times than the degree: the curve
    /// would come apart there.
    Repeated {
        knot: f64,
        multiplicity: usize,
        degree: usize,
    },
    /// A linear system with no solution, which an operation needed.
    Singular,
    /// Boundaries that have to meet — the corners of a Coons patch, the
    /// edges of a volume's faces — and do not, by this much.
    Apart { what: &'static str, gap: f64 },
    /// Shapes that have to share a degree and knots, and do not.
    Incompatible(&'static str),
}

impl fmt::Display for NurbsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            NurbsError::Degree { degree, points } => write!(
                f,
                "a curve of degree {degree} needs at least {} control points, and has {points}",
                degree + 1
            ),
            NurbsError::KnotCount { expected, found } => {
                write!(f, "{expected} knots were needed, and {found} were given")
            }
            NurbsError::KnotOrder(i) => write!(f, "knot {i} is smaller than the one before it"),
            NurbsError::Weight(i) => write!(f, "weight {i} is not a positive number"),
            NurbsError::Point(i) => write!(f, "control point {i} is not finite"),
            NurbsError::NotClamped => write!(
                f,
                "the knot vector has to be clamped: each end repeated degree + 1 times"
            ),
            NurbsError::Parameter(u) => write!(f, "{u} is not a parameter this can take"),
            NurbsError::Multiplicity { knot, multiplicity } => write!(
                f,
                "the knot {knot} is already there {multiplicity} times, as many as it can be"
            ),
            NurbsError::Repeated {
                knot,
                multiplicity,
                degree,
            } => write!(
                f,
                "the knot {knot} would be there {multiplicity} times, and a curve of degree \
                 {degree} comes apart past {degree}"
            ),
            NurbsError::Singular => write!(f, "a linear system had no solution"),
            NurbsError::Apart { what, gap } => {
                write!(f, "{what} have to meet, and are {gap:e} apart")
            }
            NurbsError::Incompatible(what) => {
                write!(f, "{what} have to share their degree and knots, and do not")
            }
        }
    }
}

impl std::error::Error for NurbsError {}
