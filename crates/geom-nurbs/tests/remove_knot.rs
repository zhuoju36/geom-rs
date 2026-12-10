//! `remove_knot` 契约测试（bio `removeGeoCurveKnot` 的内核侧）。
//!
//! 覆盖：
//! - 可删除内部单重结点：控制点减少、几何保持一致、`remove → insert` 往返；
//! - 重数 > 1 的结点按 `times` 删除；
//! - 首尾/端点/越界/`times` 非法等错误；
//! - 承重结点（不可删除）报错而不是返回近似曲线；
//! - 有理曲线在齐次空间删除。

use geom_core::{NurbsCurve, Point3};
use geom_nurbs::{evaluate, insert_knot, insert_knot_times, remove_knot};

fn points(values: &[[f64; 3]]) -> Vec<Point3> {
    values
        .iter()
        .map(|value| Point3::from_array(*value))
        .collect()
}

/// 三次 clamped 曲线：5 控制点 + 一个内部单重结点 0.25。
fn base_cubic() -> NurbsCurve {
    NurbsCurve {
        reversed: false,
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0, 1.0],
        control_points: points(&[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 1.0, 0.0],
            [4.0, 0.0, 0.0],
        ]),
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    }
}

/// 有理三次曲线：同一个结点结构，权重不全为 1。
fn base_rational_cubic() -> NurbsCurve {
    let mut curve = base_cubic();
    curve.rational = true;
    curve.weights = vec![1.0, 1.0, 2.0, 1.0, 1.0];
    curve
}

/// 两个结点向量之间的最大几何偏差（稠密采样）。
fn max_deviation(left: &NurbsCurve, right: &NurbsCurve, samples: usize) -> f64 {
    let domain = geom_nurbs::curve_domain(left).unwrap();
    let mut maximum = 0.0_f64;
    for step in 0..=samples {
        let parameter = domain[0] + (domain[1] - domain[0]) * (step as f64 / samples as f64);
        let a = evaluate(left, parameter).unwrap();
        let b = evaluate(right, parameter).unwrap();
        maximum = maximum.max(a.distance_to(b));
    }
    maximum
}

#[test]
fn removes_single_internal_knot_and_round_trips_through_insert() {
    let base = base_cubic();
    // 0.5 原本不是结点 ⇒ 曲线在该处是同一段三次多项式，插入后必然可删。
    let inserted = insert_knot(&base, 0.5).expect("插入应成功");
    assert_eq!(inserted.control_points.len(), base.control_points.len() + 1);

    // distinct 结点：0（×4）、0.25、0.5、1（×4）⇒ 0.5 是第 3 个。
    let removed = remove_knot(&inserted, 3, 1).expect("删除内部单重结点应成功");
    assert_eq!(removed.control_points.len(), base.control_points.len());
    assert!(max_deviation(&inserted, &removed, 512) <= 1e-9);
    for (left, right) in removed
        .control_points
        .iter()
        .zip(base.control_points.iter())
    {
        assert!(left.distance_to(*right) <= 1e-9);
    }

    let reinserted = insert_knot(&removed, 0.5).expect("重新插入应成功");
    assert!(max_deviation(&inserted, &reinserted, 512) <= 1e-9);
}

#[test]
fn removes_multiple_copies_with_times() {
    let base = base_cubic();
    let doubled = insert_knot_times(&base, 0.5, 2).expect("插入两次应成功");
    assert_eq!(doubled.control_points.len(), base.control_points.len() + 2);

    // distinct 结点值不变：0、0.25、0.5、1 ⇒ 0.5 仍是第 3 个。
    let removed = remove_knot(&doubled, 3, 2).expect("删除两重结点应成功");
    assert_eq!(removed.control_points.len(), base.control_points.len());
    assert!(max_deviation(&doubled, &removed, 512) <= 1e-9);
}

#[test]
fn rational_curve_round_trips() {
    let base = base_rational_cubic();
    let inserted = insert_knot(&base, 0.5).expect("有理曲线插入应成功");
    let removed = remove_knot(&inserted, 3, 1).expect("有理曲线删除应成功");
    assert!(max_deviation(&inserted, &removed, 512) <= 1e-9);
    assert!(removed.rational);
    assert_eq!(removed.weights.len(), removed.control_points.len());
}

#[test]
fn rejects_invalid_index_and_times() {
    let base = base_cubic();
    let inserted = insert_knot(&base, 0.5).unwrap();

    assert_eq!(remove_knot(&inserted, 0, 1).unwrap_err().code, "knot.index");
    assert_eq!(remove_knot(&inserted, 9, 1).unwrap_err().code, "knot.index");
    assert_eq!(remove_knot(&inserted, 3, 0).unwrap_err().code, "knot.times");
    assert_eq!(
        remove_knot(&inserted, 3, 2).unwrap_err().code,
        "knot.multiplicity"
    );
}

#[test]
fn rejects_first_and_last_knots() {
    let base = base_cubic();
    let inserted = insert_knot(&base, 0.5).unwrap();
    // distinct 结点：1 = 起点 0、4 = 终点 1。
    assert_eq!(
        remove_knot(&inserted, 1, 1).unwrap_err().code,
        "knot.endpoint"
    );
    assert_eq!(
        remove_knot(&inserted, 4, 1).unwrap_err().code,
        "knot.endpoint"
    );
}

#[test]
fn rejects_auxiliary_end_knots_of_non_clamped_curve() {
    // 非 clamped：参数域 = [U[2], U[4]] = [2, 4]，U[0]..U[1] 与 U[5]..U[6]
    // 都在域外，属于辅助端点结点。
    let curve = NurbsCurve {
        reversed: false,
        degree: 2,
        knots: vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        control_points: points(&[
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
        ]),
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert_eq!(remove_knot(&curve, 2, 1).unwrap_err().code, "knot.endpoint");
    assert_eq!(remove_knot(&curve, 6, 1).unwrap_err().code, "knot.endpoint");
}

#[test]
fn load_bearing_knot_reports_error_instead_of_bad_curve() {
    // 任意取极点的三次曲线：0.5 是承重结点（曲线在这里只有 C^0 级别），
    // 删除后无法保持几何 ⇒ 必须报错，不能返回近似曲线。
    let curve = NurbsCurve {
        reversed: false,
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
        control_points: points(&[
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, -1.0, 0.0],
            [3.0, 3.0, 0.0],
            [4.0, 0.0, 0.0],
            [5.0, 2.0, 0.0],
            [6.0, 0.0, 0.0],
        ]),
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    let before = evaluate(&curve, 0.5).unwrap();
    // distinct 结点：0、0.25、0.5、0.75、1 ⇒ 0.5 是第 3 个。
    let error = remove_knot(&curve, 3, 1).unwrap_err();
    assert_eq!(error.code, "solid-operation-failed");
    // 原曲线不变。
    assert_eq!(evaluate(&curve, 0.5).unwrap(), before);
}

#[test]
fn rejects_degree_zero_and_periodic_curves() {
    let degenerate = NurbsCurve {
        reversed: false,
        degree: 0,
        knots: vec![0.0, 1.0],
        control_points: points(&[[0.0, 0.0, 0.0]]),
        weights: Vec::new(),
        rational: false,
        closed: false,
        periodic: false,
    };
    assert_eq!(
        remove_knot(&degenerate, 1, 1).unwrap_err().code,
        "curve.degree"
    );

    let mut periodic = base_cubic();
    periodic.periodic = true;
    assert_eq!(
        remove_knot(&periodic, 2, 1).unwrap_err().code,
        "knot.periodic"
    );
}
