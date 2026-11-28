//! Least-squares fitting: a curve through sampled points, and a surface's
//! interior onto sampled points, on a knot vector given.
//!
//! Both solve the normal equations of a linear least-squares problem, by
//! Gaussian elimination with partial pivoting — only the four operations,
//! as everywhere in the crate.
//!
//! **A fit passes near points, it is not projected onto them.** A B-spline
//! does not go through its interior control points, so control points put
//! on a shape leave the curve short of it; points are sampled on the shape
//! first and the control points that bring the curve through them solved
//! for.

use crate::basis::all_basis;
use crate::linalg::solve;
use crate::vector::{add, scale, sub, V3};
use crate::{Curve, NurbsError, Surface};

impl Curve {
    /// The non-rational curve of `degree` on `knots` (clamped, on [0, 1])
    /// nearest `points` in the least-squares sense, the `k`-th point taken
    /// at parameter `params[k]` — its first and last points the curve's
    /// ends, exactly.
    ///
    /// With `tangents`, the curve also leaves its start along the first and
    /// arrives at its end along the second: the second control point is
    /// kept on the line from the first along `tangents[0]`, the one before
    /// last on the line to the last along `tangents[1]`, how far along each
    /// left to the fit. Only where there are four control points or more;
    /// with fewer, there is nothing between the ends' to hold the two
    /// directions apart, and they are not imposed.
    pub fn fit(
        degree: usize,
        knots: Vec<f64>,
        params: &[f64],
        points: &[V3],
        tangents: Option<[V3; 2]>,
    ) -> Result<Curve, NurbsError> {
        let count = knots.len().saturating_sub(degree + 1);
        if count < degree + 1 || count < 2 {
            return Err(NurbsError::Degree {
                degree,
                points: count,
            });
        }
        if params.len() != points.len() || points.len() < 2 {
            return Err(NurbsError::KnotCount {
                expected: points.len(),
                found: params.len(),
            });
        }
        let n = count - 1;
        let (first, last) = (points[0], points[points.len() - 1]);
        let directed = tangents.filter(|_| count >= 4);
        // Each control point as a constant and a combination of unknowns:
        // `free` vector unknowns, three numbers each, then the two scalars
        // along the tangents.
        let free: Vec<usize> = match directed {
            Some(_) => (2..n - 1).collect(),
            None => (1..n).collect(),
        };
        let scalars = if directed.is_some() { 2 } else { 0 };
        let unknowns = 3 * free.len() + scalars;
        if unknowns == 0 {
            return Curve::new(degree, knots, vec![first, last], vec![1.0, 1.0]);
        }
        // Row for coordinate `c` of sample `s`: coefficients over the
        // unknowns, and what the fixed control points already contribute.
        let mut normal = vec![vec![0.0; unknowns]; unknowns];
        let mut rhs = vec![vec![0.0]; unknowns];
        for (&u, x) in params.iter().zip(points) {
            let basis = all_basis(n, degree, u.clamp(0.0, 1.0), &knots);
            for c in 0..3 {
                let mut row = vec![0.0; unknowns];
                let mut fixed = basis[0] * first[c] + basis[n] * last[c];
                for (k, &i) in free.iter().enumerate() {
                    row[3 * k + c] = basis[i];
                }
                if let Some([t0, t1]) = directed {
                    // P1 = first + α t0; P(n−1) = last − β t1.
                    fixed += basis[1] * first[c] + basis[n - 1] * last[c];
                    row[3 * free.len()] = basis[1] * t0[c];
                    row[3 * free.len() + 1] = -basis[n - 1] * t1[c];
                }
                let target = x[c] - fixed;
                for a in 0..unknowns {
                    if row[a] == 0.0 {
                        continue;
                    }
                    rhs[a][0] += row[a] * target;
                    for b in 0..unknowns {
                        normal[a][b] += row[a] * row[b];
                    }
                }
            }
        }
        let z = solve(normal, rhs).ok_or(NurbsError::Singular)?;
        let mut control = vec![[0.0; 3]; count];
        control[0] = first;
        control[n] = last;
        for (k, &i) in free.iter().enumerate() {
            control[i] = [z[3 * k][0], z[3 * k + 1][0], z[3 * k + 2][0]];
        }
        if let Some([t0, t1]) = directed {
            let (alpha, beta) = (z[3 * free.len()][0], z[3 * free.len() + 1][0]);
            control[1] = add(first, scale(t0, alpha));
            control[n - 1] = sub(last, scale(t1, beta));
        }
        Curve::new(degree, knots, control, vec![1.0; count])
    }
}

impl Surface {
    /// The same surface with its interior control points — all but the
    /// first and last row and column — moved so that it passes as near
    /// `points` as it can, the `k`-th at parameters `params[k]`; its
    /// boundary and every weight kept as they are.
    ///
    /// The boundary kept, the four boundary curves are kept, and with them
    /// whatever the surface shares across them. The weights kept, the
    /// surface is linear in what moves, and the fit a linear least-squares
    /// problem. A surface with no interior control points comes back as it
    /// is.
    pub fn refit_interior(
        &self,
        params: &[[f64; 2]],
        points: &[V3],
    ) -> Result<Surface, NurbsError> {
        let [p, q] = self.degree();
        let (nu, nv) = (self.points().len(), self.points()[0].len());
        if nu < 3 || nv < 3 {
            return Ok(self.clone());
        }
        if params.len() != points.len() {
            return Err(NurbsError::KnotCount {
                expected: points.len(),
                found: params.len(),
            });
        }
        let [ku, kv] = self.knots();
        let w = self.weights();
        let interior: Vec<(usize, usize)> = (1..nu - 1)
            .flat_map(|i| (1..nv - 1).map(move |j| (i, j)))
            .collect();
        let index = |i: usize, j: usize| (i - 1) * (nv - 2) + (j - 1);
        let k = interior.len();
        let mut normal = vec![vec![0.0; k]; k];
        let mut rhs = vec![vec![0.0; 3]; k];
        for (uv, x) in params.iter().zip(points) {
            let bu = all_basis(nu - 1, p, uv[0], ku);
            let bv = all_basis(nv - 1, q, uv[1], kv);
            let mut total = 0.0;
            for i in 0..nu {
                for j in 0..nv {
                    total += bu[i] * bv[j] * w[i][j];
                }
            }
            // The rational basis, and what the fixed control points give.
            let r = |i: usize, j: usize| bu[i] * bv[j] * w[i][j] / total;
            let mut fixed = [0.0; 3];
            for i in 0..nu {
                for j in 0..nv {
                    if i == 0 || j == 0 || i == nu - 1 || j == nv - 1 {
                        let rij = r(i, j);
                        if rij != 0.0 {
                            for c in 0..3 {
                                fixed[c] += rij * self.points()[i][j][c];
                            }
                        }
                    }
                }
            }
            let row: Vec<(usize, f64)> = interior
                .iter()
                .map(|&(i, j)| (index(i, j), r(i, j)))
                .filter(|(_, v)| *v != 0.0)
                .collect();
            for &(a, ra) in &row {
                for c in 0..3 {
                    rhs[a][c] += ra * (x[c] - fixed[c]);
                }
                for &(b, rb) in &row {
                    normal[a][b] += ra * rb;
                }
            }
        }
        let z = solve(normal, rhs).ok_or(NurbsError::Singular)?;
        let mut grid = self.points().to_vec();
        for &(i, j) in &interior {
            let row = &z[index(i, j)];
            grid[i][j] = [row[0], row[1], row[2]];
        }
        Surface::new([p, q], [ku.to_vec(), kv.to_vec()], grid, w.to_vec())
    }
}
