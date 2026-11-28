//! A dense linear solve, for the systems an interpolation and a search need:
//! a few hundred unknowns at most.

/// Solve `a x = b` for each column of `b`, by Gaussian elimination with
/// partial pivoting. `a` is `n × n`, row by row; `b` is `n` rows of `m`.
/// `None` when `a` is singular to working precision.
pub(crate) fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<Vec<f64>>) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let scale = a
        .iter()
        .flatten()
        .fold(0.0f64, |m, x| m.max(x.abs()))
        .max(1e-300);
    for col in 0..n {
        // The largest pivot below, the first of equals: a fixed choice, so
        // the same system is solved the same way everywhere.
        let mut pivot = col;
        for row in col + 1..n {
            if a[row][col].abs() > a[pivot][col].abs() {
                pivot = row;
            }
        }
        if a[pivot][col].abs() <= 1e-14 * scale {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..n {
            let f = a[row][col] / a[col][col];
            if f == 0.0 {
                continue;
            }
            for k in col..n {
                a[row][k] -= f * a[col][k];
            }
            for k in 0..b[row].len() {
                b[row][k] -= f * b[col][k];
            }
        }
    }
    for col in (0..n).rev() {
        for k in 0..b[col].len() {
            let mut s = b[col][k];
            for j in col + 1..n {
                s -= a[col][j] * b[j][k];
            }
            b[col][k] = s / a[col][col];
        }
    }
    Some(b)
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_small_system_is_solved_and_a_singular_one_refused() {
        let a = vec![
            vec![0.0, 2.0, 1.0],
            vec![1.0, 1.0, 0.0],
            vec![2.0, 0.0, 3.0],
        ];
        let x = [1.0, -2.0, 3.0];
        let b: Vec<Vec<f64>> = a
            .iter()
            .map(|row| vec![row.iter().zip(x).map(|(r, x)| r * x).sum()])
            .collect();
        let got = super::solve(a, b).unwrap();
        for k in 0..3 {
            assert!((got[k][0] - x[k]).abs() < 1e-14);
        }
        let singular = vec![vec![1.0, 2.0], vec![2.0, 4.0]];
        assert!(super::solve(singular, vec![vec![1.0], vec![2.0]]).is_none());
    }
}
