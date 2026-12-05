//! Gauss-Legendre 积分（节点/权重运行时计算，不依赖查表）。
//!
//! 用于弧长与曲面面积：被积函数（速度、`|S_u × S_v|`）在结点区间内光滑，
//! 逐区间 Gauss 积分通常十几个节点就到机器精度；自适应版本用 8/16 点
//! 两档结果差做误差估计。

/// 返回 `n` 点 Gauss-Legendre 的 `(节点, 权重)`，积分区间为 `[-1, 1]`。
pub(crate) fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let mut nodes = Vec::with_capacity(n);
    for i in 0..n {
        // Chebyshev 初值 + Newton 迭代求 Legendre 多项式根。
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..64 {
            let (p_n, p_n_minus_1) = legendre(n, x);
            let derivative = n as f64 * (x * p_n - p_n_minus_1) / (x * x - 1.0);
            let delta = p_n / derivative;
            x -= delta;
            if delta.abs() < 1e-16 {
                break;
            }
        }
        let (p_n, p_n_minus_1) = legendre(n, x);
        let derivative = n as f64 * (x * p_n - p_n_minus_1) / (x * x - 1.0);
        let weight = 2.0 / ((1.0 - x * x) * derivative * derivative);
        nodes.push((x, weight));
    }
    nodes
}

/// `P_n(x)` 与 `P_{n-1}(x)`。
fn legendre(n: usize, x: f64) -> (f64, f64) {
    if n == 0 {
        return (1.0, 1.0);
    }
    let mut p_prev = 1.0;
    let mut p_current = x;
    for k in 2..=n {
        let p_next = ((2 * k - 1) as f64 * x * p_current - (k - 1) as f64 * p_prev) / k as f64;
        p_prev = p_current;
        p_current = p_next;
    }
    (p_current, p_prev)
}

/// 在 `[a, b]` 上用 `nodes` 积分 `f`。
pub(crate) fn integrate<F: FnMut(f64) -> f64>(
    nodes: &[(f64, f64)],
    a: f64,
    b: f64,
    mut f: F,
) -> f64 {
    let half = 0.5 * (b - a);
    let center = 0.5 * (a + b);
    nodes
        .iter()
        .map(|(node, weight)| weight * f(center + half * node))
        .sum::<f64>()
        * half
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integrates_polynomials_exactly() {
        for n in [2usize, 4, 8, 16] {
            let nodes = gauss_legendre(n);
            // 2n-1 次以下多项式精确；取偶数次避免奇函数积分为 0 的干扰。
            let degree = 2 * (n - 1);
            let exact = 2.0 / (degree as f64 + 1.0);
            let value = integrate(&nodes, -1.0, 1.0, |x| x.powi(degree as i32));
            assert!(
                (value - exact).abs() < 1e-13,
                "n={n} degree={degree}: {value} != {exact}"
            );
        }
    }

    #[test]
    fn integrates_sine() {
        let nodes = gauss_legendre(16);
        let value = integrate(&nodes, 0.0, std::f64::consts::PI, f64::sin);
        assert!((value - 2.0).abs() < 1e-14);
    }
}
