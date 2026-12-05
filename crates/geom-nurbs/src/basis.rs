//! B-spline 基函数：find span、基函数、基函数导数。
//!
//! 实现 de Boor《A Practical Guide》的 A2.2/A2.3 算法（公开数学定义），
//! 不依赖任何 CAD 内核源码。结点向量是**完整**向量（长度 = 控制点数 + p + 1），
//! 与 `geom_core::NurbsCurve` / `NurbsSurface` 一致。

/// 找到参数 `u` 所在的结点区间下标 `i`，满足 `U[i] <= u < U[i+1]`。
///
/// 参数域右端点特殊处理：`u == U[n+1]` 返回 `n`（最后一个控制点下标），
/// 这样边界求值仍然落在合法的 span 内。
pub(crate) fn find_span(n: usize, p: usize, u: f64, knots: &[f64]) -> usize {
    if n == 0 {
        return 0;
    }
    if u >= knots[n + 1] {
        return n;
    }
    if u <= knots[p] {
        return p;
    }
    let mut low = p;
    let mut high = n + 1;
    let mut mid = (low + high) / 2;
    // 标准二分；加最大迭代次数防御异常结点向量。
    for _ in 0..(knots.len() * 2 + 8) {
        if u < knots[mid] {
            high = mid;
        } else if u >= knots[mid + 1] {
            low = mid;
        } else {
            return mid;
        }
        mid = (low + high) / 2;
        if mid == low || mid == high {
            return mid;
        }
    }
    mid
}

/// 第 `span` 个区间上的 `p + 1` 个非零基函数 `N_{span-p}..N_{span}`。
///
/// `basis` 长度必须为 `p + 1`。
pub(crate) fn basis_functions(span: usize, u: f64, p: usize, knots: &[f64], basis: &mut [f64]) {
    debug_assert_eq!(basis.len(), p + 1);
    basis.fill(0.0);
    basis[0] = 1.0;
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            let denominator = right[r + 1] + left[j - r];
            let temp = if denominator == 0.0 {
                0.0
            } else {
                basis[r] / denominator
            };
            basis[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        basis[j] = saved;
    }
}

/// 基函数及其 0..=`order` 阶导数。
///
/// 返回 `(order + 1) × (p + 1)` 矩阵：`ders[k][i]` 是 `N_{span-p+i}^{(k)}(u)`。
pub(crate) fn basis_derivatives(
    span: usize,
    u: f64,
    p: usize,
    order: usize,
    knots: &[f64],
) -> Vec<Vec<f64>> {
    let mut ders = vec![vec![0.0; p + 1]; order + 1];
    // k > p 的导数恒为 0，算法只算到 p 阶，其余行保持 0。
    let effective = order.min(p);
    if effective == 0 {
        basis_functions(span, u, p, knots, &mut ders[0]);
        return ders;
    }

    // ndu[j][r] 存 A2.3 的 ndu；a 是两行滚动缓冲。
    let mut ndu = vec![vec![0.0; p + 1]; p + 1];
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    ndu[0][0] = 1.0;
    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j][r] = right[r + 1] + left[j - r];
            let temp = if ndu[j][r] == 0.0 {
                0.0
            } else {
                ndu[r][j - 1] / ndu[j][r]
            };
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }
    for j in 0..=p {
        ders[0][j] = ndu[j][p];
    }

    let mut a = vec![vec![0.0; p + 1]; 2];
    for r in 0..=p {
        let mut s1 = 0usize;
        let mut s2 = 1usize;
        a[0][0] = 1.0;
        for k in 1..=effective {
            let mut d = 0.0;
            let rk = r as isize - k as isize;
            let pk = p - k;
            if r >= k {
                a[s2][0] = a[s1][0] / ndu[pk + 1][rk as usize];
                d = a[s2][0] * ndu[rk as usize][pk];
            }
            let j1 = if rk >= -1 { 1 } else { -rk };
            let j2 = if (r as isize) - 1 <= pk as isize {
                k as isize - 1
            } else {
                (p - r) as isize
            };
            for j in j1..=j2 {
                let rkj = (rk + j) as usize;
                a[s2][j as usize] = (a[s1][j as usize] - a[s1][j as usize - 1]) / ndu[pk + 1][rkj];
                d += a[s2][j as usize] * ndu[rkj][pk];
            }
            if r <= pk {
                a[s2][k] = -a[s1][k - 1] / ndu[pk + 1][r];
                d += a[s2][k] * ndu[r][pk];
            }
            ders[k][r] = d;
            std::mem::swap(&mut s1, &mut s2);
        }
    }

    // 乘上阶乘因子 p!/(p-k)!。
    let mut factor = p as f64;
    for (k, row) in ders.iter_mut().enumerate().take(effective + 1).skip(1) {
        for value in row.iter_mut() {
            *value *= factor;
        }
        // 下一阶乘因子：p!/(p-k)!，例如 p=2 时一阶乘 2、二阶乘 2。
        factor *= (p - k) as f64;
    }
    ders
}

/// 结点 `u` 在结点向量中的重数。
pub(crate) fn multiplicity(knots: &[f64], u: f64) -> usize {
    knots.iter().filter(|knot| **knot == u).count()
}

/// 参数域内的非零结点区间（按升序）。
pub(crate) fn nonzero_spans(knots: &[f64], degree: usize, control_count: usize) -> Vec<(f64, f64)> {
    if control_count < degree + 1 || knots.len() < control_count + degree + 1 {
        return Vec::new();
    }
    let lower = knots[degree];
    let upper = knots[control_count];
    let mut spans = Vec::new();
    for window in knots.windows(2) {
        let (a, b) = (window[0], window[1]);
        if a < b && a >= lower && b <= upper {
            spans.push((a, b));
        }
    }
    spans
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quadratic_bezier_basis_partition_of_unity() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        for step in 0..=20 {
            let u = step as f64 / 20.0;
            let span = find_span(2, 2, u, &knots);
            let mut basis = [0.0; 3];
            basis_functions(span, u, 2, &knots, &mut basis);
            let sum: f64 = basis.iter().sum();
            assert!((sum - 1.0).abs() < 1e-15, "u={u} sum={sum}");
        }
    }

    #[test]
    fn quadratic_bezier_derivatives_match_polynomials() {
        // 单段二次 Bezier：N0=(1-u)^2, N1=2u(1-u), N2=u^2。
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let u = 0.3;
        let span = find_span(2, 2, u, &knots);
        let ders = basis_derivatives(span, u, 2, 2, &knots);
        let expected = [
            [(1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u],
            [-2.0 * (1.0 - u), 2.0 - 4.0 * u, 2.0 * u],
            [2.0, -4.0, 2.0],
        ];
        for k in 0..=2 {
            for i in 0..=2 {
                assert!(
                    (ders[k][i] - expected[k][i]).abs() < 1e-14,
                    "k={k} i={i}: {} != {}",
                    ders[k][i],
                    expected[k][i]
                );
            }
        }
    }

    #[test]
    fn finds_boundary_spans() {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        assert_eq!(find_span(2, 2, 0.0, &knots), 2);
        assert_eq!(find_span(2, 2, 1.0, &knots), 2);
        assert_eq!(nonzero_spans(&knots, 2, 3), vec![(0.0, 1.0)]);
    }
}
