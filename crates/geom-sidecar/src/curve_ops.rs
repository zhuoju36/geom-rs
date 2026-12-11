//! `geom-sidecar --model` 的曲线 op 族（协议 §1 / §2 / §3 / §8）。
//!
//! 会话表是 `curve-N → (曲线几何, 契约 kind)`。契约 `kind` 是**几何族标签**，
//! 与 [`geom_core::Curve`] 的变体不是一一对应：
//!
//! - `circle` 存为整圈 [`ArcCurve`]（`0 → 2π`），`arc` 存为三点圆弧；
//! - `ellipse` 存为 [`EllipseCurve`]；
//! - `spline` / `nurbs` 存为 [`NurbsCurve`]；
//! - `split` / `trim` 出来的段沿用**源曲线族**标签（契约 §3 明确要求），
//!   即使底层几何是 `Line`/`Arc` 子段。
//!
//! 参数口径（契约 §2）：对外一律给**归一化参数 `[0,1]`**（相对曲线自然域
//! 线性归一，闭合曲线 0 与 1 是同一点），内部用自然域（角度 / 结点域）。
//! 长/盒一律走精确弧长 [`arc_length_any`]（椭圆是参数积分）与紧包围盒
//! [`curve_bounds`]（NURBS 不用控制点凸包）。
//!
//! 相位约定（契约没规定，这里固定；报告里写进「已知限制」）：
//!
//! - `circle`：`x_axis = plane_basis(normal).u`、`start_angle = 0`、
//!   `end_angle = 2π`——从 `u` 轴起、绕 `normal` 逆时针扫一整圈；
//!   `normal = +Z` 时 `plane_basis` 给 `u = +X`（数值验证见测试）。
//! - `ellipse`：bio 的 `rotation = 0` 表示长轴沿**全局 X 在法平面上的投影**
//!   （投影退化时用全局 Y），再绕 `normal` 旋转 `rotation`：
//!   `x_axis = Rodrigues(normalize(project(globalX, normal)), normal, rotation)`；
//!   `normal = +Z, rotation = 0` → `x_axis = +X`。
//!
//! 这些约定只影响圆/椭圆的**参数起点与长轴相位**，不影响几何本身。

use std::collections::HashMap;
use std::f64::consts::TAU;

use geom_core::{plane_basis, ArcCurve, Box3, Curve, EllipseCurve, NurbsCurve, Point3, Vec3};
use geom_nurbs::{
    any_domain, arc_from_three_points, arc_length_any, curve_bounds, curve_domain,
    curve_self_intersections, derivatives_any, divide_curve_by_count, divide_curve_by_distance,
    evaluate_any, insert_knot_times, interpolate_points, intersect_curves, sample_curve_by_chord,
    to_nurbs, IntersectionOptions, SelfIntersectOptions,
};
use geom_ops::{
    offset_curve, split_curve_with_domains, trim_curve_with_domains, OffsetSide, TrimMode,
};
use serde_json::{json, Map, Value};

use crate::model::{
    array3_from, error_response, field, number_from, optional_array3, positive, required_array3,
    required_number, required_string, INVALID_PARAMETER, OPERATION_FAILED, UNSUPPORTED_KIND,
};

const CURVE_NOT_FOUND: &str = "curve-not-found";

/// 曲线会话表里的一个条目：几何 + 契约 kind 标签。
pub(crate) struct CurveEntry {
    pub(crate) curve: Curve,
    pub(crate) kind: &'static str,
}

/// 曲线会话表（`curve-N → 曲线`，id 从 1 递增）。
#[derive(Default)]
pub(crate) struct CurveTable {
    entries: HashMap<String, CurveEntry>,
    next: u64,
}

impl CurveTable {
    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }

    /// 登记一条新曲线，分配 `curve-N`。
    fn allocate(&mut self, curve: Curve, kind: &'static str) -> String {
        self.next += 1;
        let id = format!("curve-{}", self.next);
        self.entries.insert(id.clone(), CurveEntry { curve, kind });
        id
    }

    fn get(&self, id: &str) -> Option<&CurveEntry> {
        self.entries.get(id)
    }

    /// 同一 id 重建：只有调用方已经构造并校验过新几何才调用。
    fn replace(&mut self, id: &str, curve: Curve) {
        if let Some(entry) = self.entries.get_mut(id) {
            entry.curve = curve;
        }
    }

    pub(crate) fn remove(&mut self, id: &str) -> bool {
        self.entries.remove(id).is_some()
    }

    pub(crate) fn contains_key(&self, id: &str) -> bool {
        self.entries.contains_key(id)
    }
}

pub(crate) fn tessellate_curve_op(
    table: &CurveTable,
    object: &Map<String, Value>,
    op: &str,
) -> Value {
    let mut response = tessellate(table, object);
    if let Some(map) = response.as_object_mut() {
        map.insert("op".to_string(), Value::String(op.to_string()));
    }
    response
}

/// 曲线 op 的分派入口；未知 `curve.*` → `invalid-parameter`（与契约 §1 一致）。
pub(crate) fn dispatch(table: &mut CurveTable, op: &str, object: &Map<String, Value>) -> Value {
    match op {
        "curve.create" => create(table, object),
        "curve.nurbs_create" => nurbs_create(table, object),
        "curve.control_points" => control_points(table, object),
        "curve.set_poles" => set_poles(table, object),
        "curve.set_weights" => set_weights(table, object),
        "curve.insert_knot" => insert_knot(table, object),
        "curve.remove_knot" => remove_knot(table, object),
        "curve.dispose" => dispose(table, object),
        "curve.tessellate" => tessellate(table, object),
        "curve.project" => project(table, object),
        "curve.intersect" => intersect(table, object),
        "curve.self_intersect" => self_intersect(table, object),
        "curve.divide" => divide(table, object),
        "curve.split" => split(table, object),
        "curve.trim" => trim(table, object),
        "curve.offset" => offset(table, object),
        other => error_response(
            other,
            INVALID_PARAMETER,
            format!(
                "未知 curve op：{other:?}（支持 curve.create/nurbs_create/control_points/\
                 set_poles/set_weights/insert_knot/remove_knot/dispose/tessellate/project/\
                 intersect/self_intersect/divide/split/trim/offset）"
            ),
        ),
    }
}

/* ───────────────────────── 通用工具 ───────────────────────── */

fn invalid(op: &str, message: impl Into<String>) -> Value {
    error_response(op, INVALID_PARAMETER, message)
}

fn failed(op: &str, message: impl Into<String>) -> Value {
    error_response(op, OPERATION_FAILED, message)
}

fn not_found(op: &str, id: &str) -> Value {
    error_response(op, CURVE_NOT_FOUND, format!("curve {id:?} 不存在或已释放"))
}

fn nurbs_message(error: geom_nurbs::NurbsError) -> String {
    format!("{}: {}", error.code, error.message)
}

fn ops_message(error: geom_ops::OpsError) -> String {
    format!("{}: {}", error.code, error.message)
}

/// 模型尺度：曲线紧包围盒对角线（至少 1，避免除以 0）。
fn curve_scale(curve: &Curve) -> f64 {
    curve_bounds(curve)
        .map(|bounds| bounds.size().length().max(1.0))
        .unwrap_or(1.0)
}

/// 弧长 / 采样用的绝对容差。
fn measure_tolerance(curve: &Curve) -> f64 {
    1e-12 * curve_scale(curve)
}

/// 端点/接缝重合判定容差（距离）。
fn endpoint_tolerance(curve: &Curve) -> f64 {
    1e-9 * curve_scale(curve)
}

/// 曲线是否闭合：周期标志，或首末点距离 ≤ `tolerance`。
fn is_closed(curve: &Curve, tolerance: f64) -> bool {
    if curve.is_periodic() {
        return true;
    }
    match (curve.natural_start(), curve.natural_end()) {
        (Some(start), Some(end)) => start.distance_to(end) <= tolerance,
        _ => false,
    }
}

fn bounds_json(bounds: Box3) -> Value {
    json!({
        "min": bounds.min.to_array(),
        "max": bounds.max.to_array(),
    })
}

/// `curve.create` / `curve.nurbs_create` / `set_*` / `split` / `trim` / `offset`
/// 共用的 info 字段：id / kind / length / bounds / closed。
fn info_fields(entry: &CurveEntry) -> Result<(f64, Box3, bool), String> {
    let tolerance = measure_tolerance(&entry.curve);
    let length = arc_length_any(&entry.curve, tolerance).map_err(nurbs_message)?;
    if !length.is_finite() {
        return Err(format!("曲线弧长不是有限数（{length}）"));
    }
    let bounds =
        curve_bounds(&entry.curve).ok_or_else(|| "曲线结构非法，无法求紧包围盒".to_string())?;
    let closed = is_closed(&entry.curve, endpoint_tolerance(&entry.curve));
    Ok((length, bounds, closed))
}

fn info_response(op: &str, id: &str, entry: &CurveEntry) -> Value {
    match info_fields(entry) {
        Ok((length, bounds, closed)) => json!({
            "ok": true,
            "op": op,
            "id": id,
            "kind": entry.kind,
            "length": length,
            "bounds": bounds_json(bounds),
            "closed": closed,
        }),
        Err(message) => failed(op, message),
    }
}

/// 查表：`id` 缺失 → `invalid-parameter`；不存在/已释放 → `curve-not-found`。
fn lookup<'a>(
    table: &'a CurveTable,
    object: &Map<String, Value>,
    names: &[&str],
    op: &str,
) -> Result<(&'a CurveEntry, String), Value> {
    let id = match required_string(
        object,
        names,
        &format!("{op} 需要非空字符串 id 字段 {names:?}"),
    ) {
        Ok(id) => id,
        Err(message) => return Err(invalid(op, message)),
    };
    match table.get(&id) {
        Some(entry) => Ok((entry, id)),
        None => Err(not_found(op, &id)),
    }
}

fn integer_from(value: &Value, name: &str) -> Result<usize, String> {
    let number = number_from(value, name)?;
    if number < 0.0 || number.fract() != 0.0 || number > u32::MAX as f64 {
        return Err(format!("{name} 必须是非负整数，实际 {number}"));
    }
    Ok(number as usize)
}

fn number_array(value: &Value, name: &str) -> Result<Vec<f64>, String> {
    let Some(items) = value.as_array() else {
        return Err(format!("{name} 必须是数值数组"));
    };
    items.iter().map(|item| number_from(item, name)).collect()
}

fn integer_array(value: &Value, name: &str) -> Result<Vec<usize>, String> {
    let Some(items) = value.as_array() else {
        return Err(format!("{name} 必须是正整数数组"));
    };
    items.iter().map(|item| integer_from(item, name)).collect()
}

fn point_array(value: &Value, name: &str) -> Result<Vec<Point3>, String> {
    let Some(items) = value.as_array() else {
        return Err(format!("{name} 必须是 [[x,y,z], ...] 点列"));
    };
    let mut points = Vec::with_capacity(items.len());
    for (index, item) in items.iter().enumerate() {
        let vector = array3_from(item, &format!("{name}[{index}]"))?;
        points.push(Point3::from_array(vector.to_array()));
    }
    Ok(points)
}

/// 完整结点向量 → （distinct 结点, 重数）。
fn distinct_knots(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let mut values: Vec<f64> = Vec::new();
    let mut multiplicities: Vec<usize> = Vec::new();
    for &knot in knots {
        match values.last() {
            Some(&last) if last == knot => {
                if let Some(count) = multiplicities.last_mut() {
                    *count += 1;
                }
            }
            _ => {
                values.push(knot);
                multiplicities.push(1);
            }
        }
    }
    (values, multiplicities)
}

fn cp_json(nurbs: &NurbsCurve) -> Value {
    let (knots, multiplicities) = distinct_knots(&nurbs.knots);
    let weights = if nurbs.rational {
        json!(nurbs.weights)
    } else {
        Value::Null
    };
    json!({
        "degree": nurbs.degree,
        "rational": nurbs.rational,
        "periodic": nurbs.periodic,
        "poles": nurbs.control_points.iter().map(|point| point.to_array()).collect::<Vec<_>>(),
        "weights": weights,
        "knots": knots,
        "multiplicities": multiplicities,
    })
}

/// 只接受 spline / nurbs（底层几何必须是 `NurbsCurve`）。
fn editable_nurbs<'a>(curve: &'a Curve, op: &str, name: &str) -> Result<&'a NurbsCurve, Value> {
    match curve {
        Curve::Nurbs(nurbs) => Ok(nurbs),
        other => Err(invalid(
            op,
            format!(
                "{name} 只支持 spline/nurbs 曲线；{} 族没有自有控制点/权重/结点",
                other.kind()
            ),
        )),
    }
}

/// 归一化参数 → 自然参数（按曲线自然域线性归一）。
fn natural_parameter(domain: [f64; 2], parameter: f64) -> f64 {
    domain[0] + (domain[1] - domain[0]) * parameter
}

/* ───────────────────────── curve.create ───────────────────────── */

fn create(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.create";
    let spec = match object.get("spec") {
        Some(Value::Object(spec)) => spec,
        Some(_) => return invalid(OP, "spec 必须是 JSON 对象"),
        None => return invalid(OP, "curve.create 需要 spec 对象"),
    };
    let kind = match spec.get("kind").and_then(Value::as_str) {
        Some(kind) => kind,
        None => return invalid(OP, "spec 需要字符串 kind"),
    };
    let built = match kind {
        "circle" => create_circle(spec),
        "arc" => create_arc(spec),
        "ellipse" => create_ellipse(spec),
        "spline" => create_spline(spec),
        other => {
            return error_response(
                OP,
                UNSUPPORTED_KIND,
                format!("不支持的曲线 kind：{other:?}（支持 circle/arc/ellipse/spline）"),
            )
        }
    };
    let (curve, label) = match built {
        Ok(built) => built,
        Err(message) => return invalid(OP, message),
    };
    let id = table.allocate(curve, label);
    match table.get(&id) {
        Some(entry) => info_response(OP, &id, entry),
        None => failed(OP, "曲线登记失败"),
    }
}

fn create_circle(spec: &Map<String, Value>) -> Result<(Curve, &'static str), String> {
    let center = optional_array3(spec, &["center"], Point3::ORIGIN.to_vec3())?;
    let normal = optional_array3(spec, &["normal"], Vec3::Z)?;
    let radius = positive(required_number(spec, &["radius"])?, "radius")?;
    let Some(normal) = normal.normalized() else {
        return Err("normal 不能是零向量".to_string());
    };
    let Some((x_axis, _)) = plane_basis(normal) else {
        return Err("normal 无法确定法平面基底".to_string());
    };
    let arc = ArcCurve {
        reversed: false,
        center: Point3::from_array(center.to_array()),
        radius,
        normal,
        x_axis,
        start_angle: 0.0,
        end_angle: TAU,
    };
    Ok((Curve::Arc(arc), "circle"))
}

fn create_arc(spec: &Map<String, Value>) -> Result<(Curve, &'static str), String> {
    let start = required_array3(spec, &["start"])?;
    let through = required_array3(spec, &["through"])?;
    let end = required_array3(spec, &["end"])?;
    let arc = arc_from_three_points(
        Point3::from_array(start.to_array()),
        Point3::from_array(through.to_array()),
        Point3::from_array(end.to_array()),
    )
    .map_err(|error| format!("{}: {}", error.code, error.message))?;
    Ok((Curve::Arc(arc), "arc"))
}

/// 绕单位轴 `axis` 旋转 `angle`（Rodrigues）。
fn rotate_about_axis(vector: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (sine, cosine) = angle.sin_cos();
    vector * cosine + axis.cross(vector) * sine + axis * (axis.dot(vector) * (1.0 - cosine))
}

/// bio `rotation = 0` 的基准轴：全局 X 在法平面上的投影（退化时用全局 Y）。
fn ellipse_reference_axis(normal: Vec3) -> Vec3 {
    let projected = Vec3::X - normal * normal.dot(Vec3::X);
    if let Some(unit) = projected.normalized() {
        return unit;
    }
    let fallback = Vec3::Y - normal * normal.dot(Vec3::Y);
    fallback
        .normalized()
        .expect("单位法向不可能同时平行于全局 X 与 Y")
}

fn create_ellipse(spec: &Map<String, Value>) -> Result<(Curve, &'static str), String> {
    let center = optional_array3(spec, &["center"], Point3::ORIGIN.to_vec3())?;
    let normal = optional_array3(spec, &["normal"], Vec3::Z)?;
    let Some(normal) = normal.normalized() else {
        return Err("normal 不能是零向量".to_string());
    };
    let major = positive(
        required_number(spec, &["majorRadius", "major_radius"])?,
        "majorRadius",
    )?;
    let minor = positive(
        required_number(spec, &["minorRadius", "minor_radius"])?,
        "minorRadius",
    )?;
    if major < minor {
        return Err(format!(
            "majorRadius 必须 >= minorRadius（实际 {major} < {minor}）"
        ));
    }
    let rotation = match field(spec, &["rotation"]) {
        Some(value) => number_from(value, "rotation")?,
        None => 0.0,
    };
    let x_axis = rotate_about_axis(ellipse_reference_axis(normal), normal, rotation);
    let Some(x_axis) = x_axis.normalized() else {
        return Err("ellipse 的 x_axis 退化".to_string());
    };
    let ellipse = EllipseCurve {
        reversed: false,
        center: Point3::from_array(center.to_array()),
        normal,
        x_axis,
        major_radius: major,
        minor_radius: minor,
        start_angle: 0.0,
        end_angle: TAU,
    };
    Ok((Curve::Ellipse(ellipse), "ellipse"))
}

fn create_spline(spec: &Map<String, Value>) -> Result<(Curve, &'static str), String> {
    let Some(value) = field(spec, &["fitPoints", "fit_points"]) else {
        return Err("spline 需要 fitPoints 点列".to_string());
    };
    let points = point_array(value, "fitPoints")?;
    let closed = match field(spec, &["closed"]) {
        Some(Value::Bool(closed)) => *closed,
        Some(_) => return Err("closed 必须是布尔值".to_string()),
        None => false,
    };
    let nurbs = interpolate_points(&points, closed)
        .map_err(|error| format!("{}: {}", error.code, error.message))?;
    Ok((Curve::Nurbs(nurbs), "spline"))
}

/* ───────────────────────── curve.nurbs_create ───────────────────────── */

fn nurbs_create(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.nurbs_create";
    let spec = match object.get("spec") {
        Some(Value::Object(spec)) => spec,
        Some(_) => return invalid(OP, "spec 必须是 JSON 对象"),
        None => return invalid(OP, "curve.nurbs_create 需要 spec 对象"),
    };
    let nurbs = match build_nurbs(spec) {
        Ok(nurbs) => nurbs,
        Err(message) => return invalid(OP, message),
    };
    let id = table.allocate(Curve::Nurbs(nurbs), "nurbs");
    match table.get(&id) {
        Some(entry) => info_response(OP, &id, entry),
        None => failed(OP, "曲线登记失败"),
    }
}

fn build_nurbs(spec: &Map<String, Value>) -> Result<NurbsCurve, String> {
    let degree = integer_from(
        field(spec, &["degree"]).ok_or_else(|| "缺少参数 degree".to_string())?,
        "degree",
    )?;
    if !(1..=25).contains(&degree) {
        return Err(format!("degree 必须在 1..=25 内，实际 {degree}"));
    }
    let poles = match field(spec, &["poles"]) {
        Some(value) => point_array(value, "poles")?,
        None => return Err("缺少参数 poles".to_string()),
    };
    if poles.len() < degree + 1 {
        return Err(format!(
            "poles 数量 {} 必须 >= degree + 1 = {}",
            poles.len(),
            degree + 1
        ));
    }
    let knots = match field(spec, &["knots"]) {
        Some(value) => number_array(value, "knots")?,
        None => return Err("缺少参数 knots".to_string()),
    };
    let multiplicities = match field(spec, &["multiplicities"]) {
        Some(value) => integer_array(value, "multiplicities")?,
        None => return Err("缺少参数 multiplicities".to_string()),
    };
    if knots.len() != multiplicities.len() {
        return Err(format!(
            "knots 长度 {} 与 multiplicities 长度 {} 必须相等",
            knots.len(),
            multiplicities.len()
        ));
    }
    if knots.len() < 2 {
        return Err(format!(
            "knots 与 multiplicities 至少各 2 项，实际 {}",
            knots.len()
        ));
    }
    if let Some(index) = knots.windows(2).position(|window| window[0] >= window[1]) {
        return Err(format!(
            "knots 必须严格升序，第 {index} 项 {} 不小于第 {} 项 {}",
            knots[index],
            index + 1,
            knots[index + 1]
        ));
    }
    if let Some(index) = multiplicities.iter().position(|count| *count == 0) {
        return Err(format!("multiplicities[{index}] 必须 >= 1"));
    }
    let periodic = match field(spec, &["periodic"]) {
        Some(Value::Bool(periodic)) => *periodic,
        Some(_) => return Err("periodic 必须是布尔值".to_string()),
        None => false,
    };
    let total: usize = multiplicities.iter().sum();
    if periodic {
        if multiplicities[0] != multiplicities[multiplicities.len() - 1] {
            return Err(format!(
                "周期曲线首尾重数必须相等，实际 {} != {}",
                multiplicities[0],
                multiplicities[multiplicities.len() - 1]
            ));
        }
        if total - multiplicities[0] != poles.len() {
            return Err(format!(
                "周期曲线要求 sum(multiplicities) - multiplicities[0] == poles 数量：{} - {} != {}",
                total,
                multiplicities[0],
                poles.len()
            ));
        }
    } else if total != poles.len() + degree + 1 {
        return Err(format!(
            "非周期曲线要求 sum(multiplicities) == poles + degree + 1：{} != {} + {} + 1",
            total,
            poles.len(),
            degree
        ));
    }
    let weights = match field(spec, &["weights"]) {
        Some(value) => {
            let weights = number_array(value, "weights")?;
            if weights.len() != poles.len() {
                return Err(format!(
                    "weights 长度 {} 必须等于 poles 数量 {}",
                    weights.len(),
                    poles.len()
                ));
            }
            if let Some(index) = weights
                .iter()
                .position(|weight| !weight.is_finite() || *weight <= 0.0)
            {
                return Err(format!("weights[{index}] 必须是有限正数"));
            }
            Some(weights)
        }
        None => None,
    };
    let mut expanded = Vec::with_capacity(total);
    for (knot, count) in knots.iter().zip(&multiplicities) {
        expanded.extend(std::iter::repeat(*knot).take(*count));
    }
    let rational = weights.is_some();
    let nurbs = NurbsCurve {
        reversed: false,
        degree,
        knots: expanded,
        control_points: poles,
        weights: weights.unwrap_or_default(),
        rational,
        closed: periodic,
        periodic,
    };
    // 结构自检（结点数 / 单调 / 权重 / 参数域长度）。
    geom_nurbs::curve_domain(&nurbs).map_err(nurbs_message)?;
    Ok(nurbs)
}

/* ───────────────────────── curve.control_points ───────────────────────── */

fn control_points(table: &CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.control_points";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    match &entry.curve {
        Curve::Nurbs(nurbs) => json!({
            "ok": true,
            "op": OP,
            "id": id,
            "cp": cp_json(nurbs),
        }),
        _ => json!({
            "ok": true,
            "op": OP,
            "id": id,
            "cp": Value::Null,
        }),
    }
}

/* ───────────────────────── 同一 id 重建（set_poles / set_weights） ───────────────────────── */

fn set_poles(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.set_poles";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let nurbs = match editable_nurbs(&entry.curve, OP, "set_poles") {
        Ok(nurbs) => nurbs,
        Err(response) => return response,
    };
    let edits = match object.get("edits").map(Value::as_array) {
        Some(Some(edits)) if !edits.is_empty() => edits,
        Some(Some(_)) => return invalid(OP, "edits 不能为空"),
        Some(None) => return invalid(OP, "edits 必须是数组"),
        None => return invalid(OP, "curve.set_poles 需要 edits 数组"),
    };
    // 先在副本上全部改成功，再替换表项：失败时旧曲线保持可用。
    let mut updated = nurbs.clone();
    for (position, edit) in edits.iter().enumerate() {
        let Some(edit) = edit.as_object() else {
            return invalid(OP, format!("edits[{position}] 必须是对象 {{index, point}}"));
        };
        let index = match field(edit, &["index"]) {
            Some(value) => match integer_from(value, "index") {
                Ok(index) => index,
                Err(message) => return invalid(OP, message),
            },
            None => return invalid(OP, format!("edits[{position}] 缺少 index")),
        };
        if index >= updated.control_points.len() {
            return invalid(
                OP,
                format!(
                    "edits[{position}].index = {index} 超出控制点范围 0..{}",
                    updated.control_points.len()
                ),
            );
        }
        let point = match field(edit, &["point"]) {
            Some(value) => match array3_from(value, "point") {
                Ok(point) => point,
                Err(message) => return invalid(OP, message),
            },
            None => return invalid(OP, format!("edits[{position}] 缺少 point")),
        };
        updated.control_points[index] = Point3::from_array(point.to_array());
    }
    if let Err(error) = geom_nurbs::curve_domain(&updated) {
        return failed(OP, format!("重建失败：{}", nurbs_message(error)));
    }
    table.replace(&id, Curve::Nurbs(updated));
    match table.get(&id) {
        Some(entry) => info_response(OP, &id, entry),
        None => failed(OP, "曲线登记丢失"),
    }
}

fn set_weights(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.set_weights";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let nurbs = match editable_nurbs(&entry.curve, OP, "set_weights") {
        Ok(nurbs) => nurbs,
        Err(response) => return response,
    };
    if !nurbs.rational {
        return invalid(OP, "set_weights 只支持有理曲线；该曲线是非有理 NURBS");
    }
    let edits = match object.get("edits").map(Value::as_array) {
        Some(Some(edits)) if !edits.is_empty() => edits,
        Some(Some(_)) => return invalid(OP, "edits 不能为空"),
        Some(None) => return invalid(OP, "edits 必须是数组"),
        None => return invalid(OP, "curve.set_weights 需要 edits 数组"),
    };
    let mut updated = nurbs.clone();
    for (position, edit) in edits.iter().enumerate() {
        let Some(edit) = edit.as_object() else {
            return invalid(
                OP,
                format!("edits[{position}] 必须是对象 {{index, weight}}"),
            );
        };
        let index = match field(edit, &["index"]) {
            Some(value) => match integer_from(value, "index") {
                Ok(index) => index,
                Err(message) => return invalid(OP, message),
            },
            None => return invalid(OP, format!("edits[{position}] 缺少 index")),
        };
        if index >= updated.weights.len() {
            return invalid(
                OP,
                format!(
                    "edits[{position}].index = {index} 超出权重范围 0..{}",
                    updated.weights.len()
                ),
            );
        }
        let weight = match field(edit, &["weight"]) {
            Some(value) => match number_from(value, "weight") {
                Ok(weight) => weight,
                Err(message) => return invalid(OP, message),
            },
            None => return invalid(OP, format!("edits[{position}] 缺少 weight")),
        };
        if weight <= 0.0 {
            return invalid(
                OP,
                format!("edits[{position}].weight 必须 > 0，实际 {weight}"),
            );
        }
        updated.weights[index] = weight;
    }
    if let Err(error) = geom_nurbs::curve_domain(&updated) {
        return failed(OP, format!("重建失败：{}", nurbs_message(error)));
    }
    table.replace(&id, Curve::Nurbs(updated));
    match table.get(&id) {
        Some(entry) => info_response(OP, &id, entry),
        None => failed(OP, "曲线登记丢失"),
    }
}

/* ───────────────────────── curve.insert_knot ───────────────────────── */

fn insert_knot(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.insert_knot";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let nurbs = match editable_nurbs(&entry.curve, OP, "insert_knot") {
        Ok(nurbs) => nurbs,
        Err(response) => return response,
    };
    let parameter = match field(object, &["u"]) {
        Some(value) => match number_from(value, "u") {
            Ok(value) => value,
            Err(message) => return invalid(OP, message),
        },
        None => return invalid(OP, "curve.insert_knot 需要数值 u"),
    };
    let times = match field(object, &["times"]) {
        Some(value) => match integer_from(value, "times") {
            Ok(0) => return invalid(OP, "times 必须是正整数"),
            Ok(times) => times,
            Err(message) => return invalid(OP, message),
        },
        None => 1,
    };
    if times > nurbs.degree {
        return invalid(
            OP,
            format!("times = {times} 必须 <= degree = {}", nurbs.degree),
        );
    }
    let Some(&first) = nurbs.knots.first() else {
        return failed(OP, "曲线没有结点");
    };
    let Some(&last) = nurbs.knots.last() else {
        return failed(OP, "曲线没有结点");
    };
    if !(parameter > first && parameter < last) {
        return invalid(
            OP,
            format!("u = {parameter} 必须严格位于结点域 ({first}, {last}) 内部"),
        );
    }
    let updated = match insert_knot_times(nurbs, parameter, times) {
        Ok(updated) => updated,
        Err(error) => return failed(OP, format!("结点插入失败：{}", nurbs_message(error))),
    };
    table.replace(&id, Curve::Nurbs(updated));
    knot_edit_response(OP, &id, table)
}

/// `curve.insert_knot` / `curve.remove_knot` 的共用响应：完整控制点 + 重算 info。
fn knot_edit_response(op: &str, id: &str, table: &CurveTable) -> Value {
    let Some(entry) = table.get(id) else {
        return failed(op, "曲线登记丢失");
    };
    let cp = match &entry.curve {
        Curve::Nurbs(nurbs) => cp_json(nurbs),
        _ => return failed(op, "结点编辑后曲线不是 NURBS，内部状态不一致"),
    };
    match info_fields(entry) {
        Ok((length, bounds, closed)) => json!({
            "ok": true,
            "op": op,
            "id": id,
            "cp": cp,
            "info": {
                "id": id,
                "kind": entry.kind,
                "length": length,
                "bounds": bounds_json(bounds),
                "closed": closed,
            },
        }),
        Err(message) => failed(op, message),
    }
}

/* ───────────────────────── curve.remove_knot ───────────────────────── */

fn remove_knot(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.remove_knot";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let nurbs = match editable_nurbs(&entry.curve, OP, "remove_knot") {
        Ok(nurbs) => nurbs,
        Err(response) => return response,
    };
    let index = match field(object, &["index"]) {
        Some(value) => match integer_from(value, "index") {
            Ok(0) => return invalid(OP, "index 必须是 1 基下标（1..NbKnots）"),
            Ok(index) => index,
            Err(message) => return invalid(OP, message),
        },
        None => {
            return invalid(
                OP,
                "curve.remove_knot 需要整数 index（1 基，按 distinct 结点计）",
            )
        }
    };
    let times = match field(object, &["times"]) {
        Some(value) => match integer_from(value, "times") {
            Ok(0) => return invalid(OP, "times 必须是正整数"),
            Ok(times) => times,
            Err(message) => return invalid(OP, message),
        },
        None => 1,
    };
    // 先算新曲线、成功才替换表项：保形失败时原曲线必须保持可用。
    let updated = match geom_nurbs::remove_knot(nurbs, index, times) {
        Ok(updated) => updated,
        // 保形失败是内核计算结论，不是参数错误；其余 `knot.*` 是参数问题。
        Err(error) if error.code == "solid-operation-failed" => {
            return failed(OP, format!("结点删除失败：{}", nurbs_message(error)))
        }
        Err(error) => return invalid(OP, format!("结点删除参数非法：{}", nurbs_message(error))),
    };
    table.replace(&id, Curve::Nurbs(updated));
    knot_edit_response(OP, &id, table)
}

/* ───────────────────────── curve.dispose ───────────────────────── */

fn dispose(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.dispose";
    let id = match required_string(object, &["id"], "curve.dispose 需要非空字符串 id") {
        Ok(id) => id,
        Err(message) => return invalid(OP, message),
    };
    let freed = table.remove(&id);
    json!({ "ok": true, "op": OP, "id": id, "freed": freed })
}

/* ───────────────────────── curve.tessellate ───────────────────────── */

fn tessellate(table: &CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.tessellate";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let options = match object.get("options") {
        Some(Value::Object(options)) => Some(options),
        Some(_) => return invalid(OP, "options 必须是 JSON 对象"),
        None => None,
    };
    let segments = match options.and_then(|options| options.get("segments")) {
        Some(value) => match integer_from(value, "segments") {
            Ok(segments) if segments >= 2 => Some(segments),
            Ok(segments) => return invalid(OP, format!("segments 必须 >= 2，实际 {segments}")),
            Err(message) => return invalid(OP, message),
        },
        None => None,
    };
    let chord = match options.and_then(|options| options.get("chord")) {
        Some(value) => match number_from(value, "chord") {
            Ok(chord) if chord > 0.0 => Some(chord),
            Ok(chord) => return invalid(OP, format!("chord 必须 > 0，实际 {chord}")),
            Err(message) => return invalid(OP, message),
        },
        None => None,
    };
    let curve = &entry.curve;
    let tolerance = measure_tolerance(curve);
    let length = match arc_length_any(curve, tolerance) {
        Ok(length) => length,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let closed = is_closed(curve, endpoint_tolerance(curve));
    // `segments` 优先于 `chord`（契约 §3）；都没给时用族缺省段数：
    // 圆/椭圆/样条 64 段、弧 32 段。
    let segments = segments.or_else(|| {
        if chord.is_none() {
            Some(default_segments(entry.kind))
        } else {
            None
        }
    });
    let (points, closed) = match segments {
        Some(segments) => match sample_by_segments(curve, segments, closed) {
            Ok(points) => (points, closed),
            Err(message) => return failed(OP, message),
        },
        None => match sample_curve_by_chord(curve, chord.unwrap_or_default()) {
            Ok(points) => (points, closed),
            Err(error) => return failed(OP, nurbs_message(error)),
        },
    };
    json!({
        "ok": true,
        "op": OP,
        "id": id,
        "points": points.iter().map(|point| point.to_array()).collect::<Vec<_>>(),
        "closed": closed,
        "length": length,
    })
}

/// 族缺省的 `segments`（契约 §3：圆/椭圆/样条 64 段、弧 32 段）。
fn default_segments(kind: &str) -> usize {
    match kind {
        "arc" => 32,
        _ => 64,
    }
}

/// 按段数在自然域上均匀取点：开放曲线含两个端点（`segments + 1` 个点），
/// 闭合曲线 `closed:true` 且不重复首点（`segments` 个点）。
fn sample_by_segments(curve: &Curve, segments: usize, closed: bool) -> Result<Vec<Point3>, String> {
    let domain = any_domain(curve).ok_or_else(|| "曲线自然参数域非法".to_string())?;
    let span = domain[1] - domain[0];
    if !span.is_finite() || span == 0.0 {
        return Err(format!("曲线参数域长度非法（{span}）"));
    }
    let count = if closed { segments } else { segments + 1 };
    let mut points = Vec::with_capacity(count);
    for index in 0..count {
        let parameter = domain[0] + span * index as f64 / segments as f64;
        points.push(evaluate_any(curve, parameter).map_err(nurbs_message)?);
    }
    Ok(points)
}

/* ───────────────────────── curve.project ───────────────────────── */

fn project(table: &CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.project";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let target = match field(object, &["point"]) {
        Some(value) => match array3_from(value, "point") {
            Ok(point) => Point3::from_array(point.to_array()),
            Err(message) => return invalid(OP, message),
        },
        None => return invalid(OP, "curve.project 需要 point"),
    };
    match project_point(&entry.curve, target) {
        Ok((point, distance, parameter)) => json!({
            "ok": true,
            "op": OP,
            "id": id,
            "projection": {
                "point": point.to_array(),
                "distance": distance,
                "parameter": parameter,
            },
        }),
        Err(message) => failed(OP, message),
    }
}

/// 任意曲线的最近点投影：按自然域均匀采样定初值，再用
/// `(C(t) - P)·C'(t) = 0` 的 Newton 迭代精化；返回曲线上的点、距离与
/// **归一化参数**。
fn project_point(curve: &Curve, target: Point3) -> Result<(Point3, f64, f64), String> {
    if !target.is_finite() {
        return Err("投影目标点必须是有限数".to_string());
    }
    let domain = any_domain(curve).ok_or_else(|| "曲线自然参数域非法，无法投影".to_string())?;
    let span = domain[1] - domain[0];
    if !span.is_finite() || span == 0.0 {
        return Err(format!("曲线参数域长度非法（{span}）"));
    }
    let low = domain[0].min(domain[1]);
    let high = domain[0].max(domain[1]);
    const SAMPLES: usize = 64;
    let mut samples = Vec::with_capacity(SAMPLES + 1);
    for index in 0..=SAMPLES {
        let parameter = low + (high - low) * index as f64 / SAMPLES as f64;
        let point = evaluate_any(curve, parameter).map_err(nurbs_message)?;
        samples.push((parameter, point.distance_to(target)));
    }
    let mut candidates = Vec::new();
    for index in 0..samples.len() {
        let current = samples[index].1;
        let left = index
            .checked_sub(1)
            .map(|previous| samples[previous].1)
            .unwrap_or(f64::INFINITY);
        let right = samples
            .get(index + 1)
            .map(|next| next.1)
            .unwrap_or(f64::INFINITY);
        if current <= left && current <= right {
            candidates.push(samples[index].0);
        }
    }
    let mut best: Option<(f64, Point3, f64)> = None;
    for candidate in candidates {
        let parameter = refine_projection(curve, target, candidate, low, high)?;
        let point = evaluate_any(curve, parameter).map_err(nurbs_message)?;
        let distance = point.distance_to(target);
        if best.map_or(true, |(_, _, best_distance)| distance < best_distance) {
            best = Some((parameter, point, distance));
        }
    }
    let (parameter, point, distance) =
        best.ok_or_else(|| "曲线没有可投影的参数区间".to_string())?;
    Ok((point, distance, (parameter - domain[0]) / span))
}

fn refine_projection(
    curve: &Curve,
    target: Point3,
    start: f64,
    low: f64,
    high: f64,
) -> Result<f64, String> {
    let scale = (high - low).abs().max(1.0);
    let mut parameter = start;
    for _ in 0..64 {
        let values = derivatives_any(curve, parameter, 2).map_err(nurbs_message)?;
        let difference = values[0] - target.to_vec3();
        let numerator = difference.dot(values[1]);
        let denominator = values[1].dot(values[1]) + difference.dot(values[2]);
        if !denominator.is_finite() || denominator.abs() < 1e-18 {
            break;
        }
        let mut next = parameter - numerator / denominator;
        if !next.is_finite() {
            break;
        }
        next = next.clamp(low, high);
        let step = (next - parameter).abs();
        parameter = next;
        if step <= 1e-15 * scale {
            break;
        }
    }
    Ok(parameter)
}

/* ───────────────────────── curve.intersect ───────────────────────── */

fn intersect(table: &CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.intersect";
    let (first_entry, _) = match lookup(table, object, &["a"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let (second_entry, _) = match lookup(table, object, &["b"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let first = &first_entry.curve;
    let second = &second_entry.curve;
    let scale = curve_scale(first).max(curve_scale(second));
    match curves_coincide(first, second, scale) {
        Ok(true) => {
            return failed(
                OP,
                "两条曲线在一段区间上重合，交集不是有限点集（不返回有限个点冒充）",
            )
        }
        Ok(false) => {}
        Err(message) => return failed(OP, message),
    }
    let first_nurbs = match to_nurbs(first) {
        Ok(nurbs) => nurbs,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let second_nurbs = match to_nurbs(second) {
        Ok(nurbs) => nurbs,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let options = IntersectionOptions {
        tolerance: 1e-9 * scale,
        parameter_tolerance: 1e-12,
        polyline_chord_tolerance: 1e-3 * scale,
        max_iterations: 64,
    };
    let hits = match intersect_curves(&first_nurbs, &second_nurbs, options) {
        Ok(hits) => hits,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let mut intersections: Vec<(f64, Point3, Value)> = Vec::with_capacity(hits.len());
    for hit in hits {
        let (point_a, _, parameter_a) = match project_point(first, hit.point_a) {
            Ok(projection) => projection,
            Err(message) => return failed(OP, message),
        };
        let (point_b, _, parameter_b) = match project_point(second, hit.point_b) {
            Ok(projection) => projection,
            Err(message) => return failed(OP, message),
        };
        intersections.push((
            parameter_a,
            point_a,
            json!({
                "point": point_a.to_array(),
                "parameterA": parameter_a,
                "parameterB": parameter_b,
                "separation": point_a.distance_to(point_b),
            }),
        ));
    }
    // 交点按 A 的参数升序（契约 §3）。
    intersections.sort_by(|left, right| {
        left.0
            .partial_cmp(&right.0)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    // 去重（内核只按参数容差去重，这里做几何去重）：
    // - 闭合曲线接缝处同一个几何点会以参数 0 与 1 各出现一次 → 同一点；
    // - 相切（内部/外部相切）时 Newton 会在切点邻域报出多个近似命中，
    //   它们在参数空间也是聚簇的 → 按「点距离 ≤ 1e-6·尺度」或
    //   「两条曲线的归一化参数都相距 ≤ 1e-6」判为同一点。
    let point_tolerance = 1e-6 * scale;
    const PARAMETER_TOLERANCE: f64 = 1e-6;
    let mut kept: Vec<(Point3, f64, f64)> = Vec::with_capacity(intersections.len());
    let mut values = Vec::with_capacity(intersections.len());
    for (parameter_a, point, value) in intersections {
        let parameter_b = number_of(&value, "parameterB");
        let duplicate = kept.iter().any(|(kept_point, kept_a, kept_b)| {
            kept_point.distance_to(point) <= point_tolerance
                || ((kept_a - parameter_a).abs() <= PARAMETER_TOLERANCE
                    && (kept_b - parameter_b).abs() <= PARAMETER_TOLERANCE)
        });
        if duplicate {
            continue;
        }
        kept.push((point, parameter_a, parameter_b));
        values.push(value);
    }
    json!({
        "ok": true,
        "op": OP,
        "intersections": values,
    })
}

/// 从响应 JSON 里取一个数值字段（只用于 `curve.intersect` 的去重）。
fn number_of(value: &Value, name: &str) -> f64 {
    value.get(name).and_then(Value::as_f64).unwrap_or(f64::NAN)
}

/* ───────────────────────── curve.self_intersect（协议 §12 / P5） ───────────────────────── */

/// `curve.self_intersect`：一条曲线的零维自交点（P5）。
///
/// 内核 [`curve_self_intersections`] 返回的参数在 `to_nurbs(curve)` 的**自然
/// 参数域**里（例如圆弧转 NURBS 后是 `[0, 段数]`，不是角度域），而 sidecar
/// 对外的曲线参数口径统一是归一化 `[0,1]`（协议 §2，`curve.intersect` 的
/// `parameterA/parameterB` 也是归一化后的值）。这里按同一 `to_nurbs` 参数域
/// 线性归一，保证两处字段口径一致。
///
/// 错误：id 不存在 → `curve-not-found`；`tolerance` 非有限/≤0 →
/// `invalid-parameter`；内核结构错误 → `operation-failed`（message 透传）。
fn self_intersect(table: &CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.self_intersect";
    let (entry, _) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let tolerance = match field(object, &["tolerance"]) {
        Some(value) => match number_from(value, "tolerance") {
            Ok(tolerance) => tolerance,
            Err(message) => return invalid(OP, message),
        },
        None => 1e-9,
    };
    if tolerance <= 0.0 {
        return invalid(OP, format!("tolerance 必须是有限正数，实际为 {tolerance}"));
    }
    // 归一化基准必须与内核一致：内核在 `to_nurbs(curve)` 上求参数。
    let nurbs = match to_nurbs(&entry.curve) {
        Ok(nurbs) => nurbs,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let domain = match curve_domain(&nurbs) {
        Ok(domain) => domain,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let span = domain[1] - domain[0];
    if !span.is_finite() || span <= 0.0 {
        return failed(OP, format!("曲线参数域长度非法（{span}）"));
    }
    let report = match curve_self_intersections(&entry.curve, &SelfIntersectOptions { tolerance }) {
        Ok(report) => report,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let points: Vec<Value> = report
        .points
        .iter()
        .map(|point| {
            json!({
                "point": point.point.to_array(),
                "parameterA": (point.parameter_a - domain[0]) / span,
                "parameterB": (point.parameter_b - domain[0]) / span,
                "transverse": point.transverse,
            })
        })
        .collect();
    let curves: Vec<Value> = report
        .curves
        .iter()
        .map(crate::model::intersection_curve_json)
        .collect();
    json!({
        "ok": true,
        "op": OP,
        "points": points,
        "curves": curves,
        "warnings": report.warnings,
    })
}

/// 曲线 A 是否在一段**连续参数区间**上与 B 重合（用于 `curve.intersect`）。
///
/// 在 A 上均匀取 17 个归一化参数点，逐点投到 B；连续 3 个点都落在
/// `1e-6 × 尺度` 内即判定重合——相切只会在切点邻域命中 1 个点，
/// 而部分重合（例如整圆 vs 同圆上的半弧）至少连续命中 3 个。
fn curves_coincide(first: &Curve, second: &Curve, scale: f64) -> Result<bool, String> {
    let tolerance = 1e-6 * scale;
    let domain = any_domain(first).ok_or_else(|| "曲线自然参数域非法".to_string())?;
    let span = domain[1] - domain[0];
    if !span.is_finite() || span == 0.0 {
        return Err(format!("曲线参数域长度非法（{span}）"));
    }
    const SAMPLES: usize = 16;
    let mut run = 0usize;
    for index in 0..=SAMPLES {
        let parameter = domain[0] + span * index as f64 / SAMPLES as f64;
        let point = evaluate_any(first, parameter).map_err(nurbs_message)?;
        let (_, distance, _) = project_point(second, point)?;
        if distance <= tolerance {
            run += 1;
            if run >= 3 {
                return Ok(true);
            }
        } else {
            run = 0;
        }
    }
    Ok(false)
}

/* ───────────────────────── curve.divide ───────────────────────── */

fn divide(table: &CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.divide";
    let (entry, id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let segments = object.get("segments");
    let distance = object.get("distance");
    match (segments, distance) {
        (Some(_), Some(_)) => invalid(OP, "segments 与 distance 只能给一个"),
        (None, None) => invalid(OP, "curve.divide 需要 segments 或 distance 之一"),
        (Some(value), None) => match integer_from(value, "segments") {
            Ok(segments) if segments >= 2 => divide_by_count(&entry.curve, &id, segments),
            Ok(segments) => invalid(OP, format!("segments 必须 >= 2，实际 {segments}")),
            Err(message) => invalid(OP, message),
        },
        (None, Some(value)) => match number_from(value, "distance") {
            Ok(distance) if distance > 0.0 => divide_by_distance(&entry.curve, &id, distance),
            Ok(distance) => invalid(OP, format!("distance 必须 > 0，实际 {distance}")),
            Err(message) => invalid(OP, message),
        },
    }
}

fn divide_by_count(curve: &Curve, id: &str, segments: usize) -> Value {
    const OP: &str = "curve.divide";
    let tolerance = measure_tolerance(curve);
    let length = match arc_length_any(curve, tolerance) {
        Ok(length) => length,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let points = match divide_curve_by_count(curve, segments, tolerance) {
        Ok(points) => points,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    // 闭合曲线返回 `segments` 个点（接缝只出现一次），开放曲线返回
    // `segments - 1` 个内部分点——与契约 §3 的 points 口径一致。
    let closed = points.len() == segments;
    let mut items = Vec::with_capacity(points.len());
    for (index, point) in points.iter().enumerate() {
        let parameter = if closed && index == 0 {
            // 接缝点：归一化参数就是 0（0 与 1 是同一点）。
            0.0
        } else {
            match project_point(curve, *point) {
                Ok((_, _, parameter)) => parameter,
                Err(message) => return failed(OP, message),
            }
        };
        items.push(json!({ "point": point.to_array(), "parameter": parameter }));
    }
    json!({
        "ok": true,
        "op": OP,
        "id": id,
        "points": items,
        "segments": segments,
        "length": length,
        "remainder": 0.0,
        "closed": closed,
    })
}

fn divide_by_distance(curve: &Curve, id: &str, distance: f64) -> Value {
    const OP: &str = "curve.divide";
    let tolerance = measure_tolerance(curve);
    let length = match arc_length_any(curve, tolerance) {
        Ok(length) => length,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let closed = is_closed(curve, endpoint_tolerance(curve));
    let (points, remainder) = match divide_curve_by_distance(curve, distance, tolerance) {
        Ok(result) => result,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let domain = match any_domain(curve) {
        Some(domain) => domain,
        None => return failed(OP, "曲线自然参数域非法"),
    };
    let start = match evaluate_any(curve, domain[0]) {
        Ok(point) => point,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let end = match evaluate_any(curve, domain[1]) {
        Ok(point) => point,
        Err(error) => return failed(OP, nurbs_message(error)),
    };
    let endpoint_tolerance = endpoint_tolerance(curve);
    let mut items = Vec::with_capacity(points.len());
    for point in points {
        // points 只含内部分点：去掉起点（弧长 0）以及与端点/接缝重合的重复点。
        if point.distance_to(start) <= endpoint_tolerance
            || point.distance_to(end) <= endpoint_tolerance
        {
            continue;
        }
        let parameter = match project_point(curve, point) {
            Ok((_, _, parameter)) => parameter,
            Err(message) => return failed(OP, message),
        };
        items.push(json!({ "point": point.to_array(), "parameter": parameter }));
    }
    json!({
        "ok": true,
        "op": OP,
        "id": id,
        "points": items,
        // 契约 §3：`segments` 回显段数，distance 模式回显间距。
        "segments": distance,
        "length": length,
        "remainder": remainder,
        "closed": closed,
    })
}

/* ───────────────────────── curve.split ───────────────────────── */

fn split(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.split";
    let (entry, source_id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let parameters = match object.get("parameters") {
        Some(Value::Array(items)) => items,
        Some(_) => return invalid(OP, "parameters 必须是数值数组"),
        None => return invalid(OP, "curve.split 需要 parameters 数组"),
    };
    if parameters.is_empty() {
        return invalid(OP, "parameters 不能为空");
    }
    let mut cuts: Vec<f64> = Vec::with_capacity(parameters.len());
    let mut previous = 0.0;
    for item in parameters {
        let parameter = match number_from(item, "parameters") {
            Ok(parameter) => parameter,
            Err(message) => return invalid(OP, message),
        };
        if !(parameter > 0.0 && parameter < 1.0) {
            return invalid(
                OP,
                format!("parameters 的每个值必须严格在 (0,1) 内，实际 {parameter}"),
            );
        }
        if parameter <= previous {
            return invalid(
                OP,
                format!("parameters 必须严格升序：{parameter} 未大于 {previous}"),
            );
        }
        previous = parameter;
        cuts.push(parameter);
    }
    let source_curve = entry.curve.clone();
    let source_kind = entry.kind;
    let domain = match any_domain(&source_curve) {
        Some(domain) => domain,
        None => return failed(OP, "源曲线自然参数域非法"),
    };
    let span = domain[1] - domain[0];
    if !span.is_finite() || span == 0.0 {
        return failed(OP, format!("源曲线参数域长度非法（{span}）"));
    }
    // 先在内存里切完所有段，全部成功后才登记（失败不留半成品）。
    let mut pieces: Vec<(Curve, [f64; 2])> = Vec::with_capacity(cuts.len() + 1);
    let mut rest = source_curve;
    let mut lower = 0.0;
    for &upper in &cuts {
        let natural = natural_parameter(domain, upper);
        let split = match split_curve_with_domains(&rest, natural) {
            Ok(split) => split,
            Err(error) => return failed(OP, ops_message(error)),
        };
        pieces.push((split.0.curve, [lower, upper]));
        rest = split.1.curve;
        lower = upper;
    }
    pieces.push((rest, [lower, 1.0]));
    let mut segments = Vec::with_capacity(pieces.len());
    for (curve, range) in pieces {
        let id = table.allocate(curve, source_kind);
        let Some(entry) = table.get(&id) else {
            return failed(OP, "分裂段登记失败");
        };
        let (length, bounds, _) = match info_fields(entry) {
            Ok(fields) => fields,
            Err(message) => return failed(OP, message),
        };
        segments.push(json!({
            "id": id,
            "kind": source_kind,
            "length": length,
            "bounds": bounds_json(bounds),
            "parameterRange": [range[0], range[1]],
        }));
    }
    json!({
        "ok": true,
        "op": OP,
        "id": source_id,
        "segments": segments,
    })
}

/* ───────────────────────── curve.trim ───────────────────────── */

fn trim(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.trim";
    let (entry, source_id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let start = match field(object, &["start"]) {
        Some(value) => match number_from(value, "start") {
            Ok(start) => start,
            Err(message) => return invalid(OP, message),
        },
        None => return invalid(OP, "curve.trim 需要 start"),
    };
    let end = match field(object, &["end"]) {
        Some(value) => match number_from(value, "end") {
            Ok(end) => end,
            Err(message) => return invalid(OP, message),
        },
        None => return invalid(OP, "curve.trim 需要 end"),
    };
    if !(0.0..=1.0).contains(&start) || !(0.0..=1.0).contains(&end) {
        return invalid(
            OP,
            format!("start/end 必须落在 [0,1] 内，实际 [{start}, {end}]"),
        );
    }
    if start >= end {
        return invalid(
            OP,
            format!("start 必须严格小于 end（不跨接缝），实际 [{start}, {end}]"),
        );
    }
    let source_curve = entry.curve.clone();
    let source_kind = entry.kind;
    let domain = match any_domain(&source_curve) {
        Some(domain) => domain,
        None => return failed(OP, "源曲线自然参数域非法"),
    };
    let span = domain[1] - domain[0];
    if !span.is_finite() || span == 0.0 {
        return failed(OP, format!("源曲线参数域长度非法（{span}）"));
    }
    let trimmed = trim_curve_with_domains(
        &source_curve,
        natural_parameter(domain, start),
        natural_parameter(domain, end),
        TrimMode::Keep,
    );
    let mut trimmed = match trimmed {
        Ok(trimmed) => trimmed,
        Err(error) => return failed(OP, ops_message(error)),
    };
    if trimmed.len() != 1 {
        return failed(
            OP,
            format!(
                "trim 结果应为单段，实际 {} 段（跨接缝的 trim 不在本轮协议内）",
                trimmed.len()
            ),
        );
    }
    let id = table.allocate(trimmed.remove(0).curve, source_kind);
    let Some(entry) = table.get(&id) else {
        return failed(OP, "trim 段登记失败");
    };
    let (length, bounds, _) = match info_fields(entry) {
        Ok(fields) => fields,
        Err(message) => return failed(OP, message),
    };
    json!({
        "ok": true,
        "op": OP,
        "id": source_id,
        "segment": {
            "id": id,
            "kind": source_kind,
            "length": length,
            "bounds": bounds_json(bounds),
            "parameterRange": [start, end],
        },
    })
}

/* ───────────────────────── curve.offset ───────────────────────── */

fn offset(table: &mut CurveTable, object: &Map<String, Value>) -> Value {
    const OP: &str = "curve.offset";
    let (entry, source_id) = match lookup(table, object, &["id"], OP) {
        Ok(found) => found,
        Err(response) => return response,
    };
    let distance = match field(object, &["distance"]) {
        Some(value) => match number_from(value, "distance") {
            Ok(distance) => distance,
            Err(message) => return invalid(OP, message),
        },
        None => return invalid(OP, "curve.offset 需要 distance"),
    };
    if distance == 0.0 {
        return invalid(OP, "distance 不能为 0（带符号：正 = 外侧）");
    }
    if matches!(entry.kind, "spline" | "nurbs") {
        return invalid(
            OP,
            "spline/nurbs 曲线族不支持 offset（平行曲线不是 NURBS，本轮不做拟合近似）",
        );
    }
    let source_curve = entry.curve.clone();
    let source_kind = entry.kind;
    let closed = is_closed(&source_curve, endpoint_tolerance(&source_curve));
    // 契约：正 = 外侧。闭合曲线绕自身法向逆时针时左法向指向内侧，因此
    // 外侧是 Right；开放曲线没有「内外」，正 = 左法向（沿前进方向看左侧）。
    let side = match (distance > 0.0, closed) {
        (true, true) => OffsetSide::Right,
        (true, false) => OffsetSide::Left,
        (false, true) => OffsetSide::Left,
        (false, false) => OffsetSide::Right,
    };
    let report = match offset_curve(&source_curve, side, distance.abs()) {
        Ok(report) => report,
        Err(error) => return failed(OP, ops_message(error)),
    };
    let new_kind = offset_kind(source_kind, &report.curve);
    let id = table.allocate(report.curve, new_kind);
    let Some(entry) = table.get(&id) else {
        return failed(OP, "偏移曲线登记失败");
    };
    // 契约 §3：offset 的响应就是新曲线的 info，源曲线由请求方自己知道。
    let _ = source_id;
    info_response(OP, &id, entry)
}

/// 偏移结果的 kind 标签：解析族保型（Arc 仍是圆/弧），退回拟合则报 `nurbs`。
fn offset_kind(source_kind: &'static str, curve: &Curve) -> &'static str {
    match curve {
        Curve::Arc(_) => match source_kind {
            "circle" | "arc" | "ellipse" => source_kind,
            _ => "nurbs",
        },
        Curve::Ellipse(_) => "ellipse",
        Curve::Line(_) => "segment",
        Curve::Polyline(_) => "polyline",
        Curve::PolyCurve(_) => "polycurve",
        Curve::Nurbs(_) => "nurbs",
    }
}

/* ───────────────────────── 测试：JSON 往返调 `Session::handle` ───────────────────────── */

#[cfg(test)]
mod tests {
    use std::f64::consts::{PI, TAU};

    use serde_json::Value;

    use crate::model::Session;

    fn call(session: &mut Session, request: &str) -> Value {
        let request: Value = serde_json::from_str(request).expect("测试请求必须是合法 JSON 对象");
        session.handle(&request)
    }

    fn number(value: &Value, name: &str) -> f64 {
        value
            .get(name)
            .and_then(Value::as_f64)
            .unwrap_or_else(|| panic!("字段 {name} 不是数值：{value}"))
    }

    fn code(value: &Value) -> &str {
        value
            .get("code")
            .and_then(Value::as_str)
            .unwrap_or_else(|| panic!("响应没有 code：{value}"))
    }

    fn close(actual: f64, expected: f64, tolerance: f64, what: &str) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{what}：实际 {actual}，期望 {expected}（容差 {tolerance}）"
        );
    }

    fn array3_value(value: &Value) -> [f64; 3] {
        let items = value
            .as_array()
            .unwrap_or_else(|| panic!("不是长度 3 的数值数组：{value}"));
        assert_eq!(items.len(), 3, "必须是长度 3 的数组：{value}");
        [
            items[0].as_f64().unwrap(),
            items[1].as_f64().unwrap(),
            items[2].as_f64().unwrap(),
        ]
    }

    fn array3(value: &Value, name: &str) -> [f64; 3] {
        let nested = value
            .get(name)
            .unwrap_or_else(|| panic!("字段 {name} 不存在：{value}"));
        array3_value(nested)
    }

    fn create_circle(session: &mut Session, radius: f64) -> Value {
        call(
            session,
            &format!(
                r#"{{"op":"curve.create","spec":{{"kind":"circle","center":[0,0,0],"normal":[0,0,1],"radius":{radius}}}}}"#
            ),
        )
    }

    fn create_spline(session: &mut Session) -> Value {
        call(
            session,
            r#"{"op":"curve.create","spec":{"kind":"spline","fitPoints":[[0,0,0],[1,1,0],[2,0,0],[3,1,0],[4,0,0]],"closed":false}}"#,
        )
    }

    /// 三点圆弧：起点 (1,0,0)、经过 (0,1,0)、终点 (-1,0,0)，半径 1、扫角 π。
    fn create_arc(session: &mut Session) -> Value {
        call(
            session,
            r#"{"op":"curve.create","spec":{"kind":"arc","start":[1,0,0],"through":[0,1,0],"end":[-1,0,0]}}"#,
        )
    }

    /// `curve.create` → `4 × degree 3` NURBS（控制点 y 远大于曲线实际 y）。
    fn create_tight_nurbs(session: &mut Session) -> Value {
        call(
            session,
            r#"{"op":"curve.nurbs_create","spec":{"degree":3,"poles":[[0,0,0],[10,10,0],[10,-10,0],[20,0,0]],"knots":[0,1],"multiplicities":[4,4]}}"#,
        )
    }

    /// 椭圆周长的独立数值积分（Simpson，20 万区间；只用于测试对拍）。
    fn ellipse_perimeter(major: f64, minor: f64) -> f64 {
        let integrand =
            |angle: f64| ((major * angle.sin()).powi(2) + (minor * angle.cos()).powi(2)).sqrt();
        const INTERVALS: usize = 200_000;
        let step = TAU / INTERVALS as f64;
        let mut sum = integrand(0.0) + integrand(TAU);
        for index in 1..INTERVALS {
            let weight = if index % 2 == 1 { 4.0 } else { 2.0 };
            sum += weight * integrand(index as f64 * step);
        }
        sum * step / 3.0
    }

    #[test]
    fn circle_info_matches_analytic_length_and_tessellation() {
        let mut session = Session::default();
        let created = create_circle(&mut session, 2.0);
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        assert_eq!(created["id"], "curve-1");
        assert_eq!(created["kind"], "circle");
        assert_eq!(created["closed"], Value::Bool(true));
        // 精确弧长 = 2πr，不允许折线近似（≤1e-9）。
        close(
            number(&created, "length"),
            2.0 * TAU * 2.0 / 2.0,
            1e-9,
            "circle length",
        );
        let bounds = &created["bounds"];
        assert_eq!(array3(bounds, "min"), [-2.0, -2.0, 0.0]);
        assert_eq!(array3(bounds, "max"), [2.0, 2.0, 0.0]);

        // segments 优先，闭合曲线 64 段 → 64 个点、closed:true、不重复首点。
        let tessellated = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-1","options":{"segments":64}}"#,
        );
        assert_eq!(tessellated["ok"], Value::Bool(true), "{tessellated}");
        assert_eq!(tessellated["closed"], Value::Bool(true));
        let points = tessellated["points"].as_array().unwrap();
        assert_eq!(points.len(), 64, "闭合曲线 segments=64 应给 64 个点");
        let first = array3_value(&points[0]);
        let second = array3_value(&points[1]);
        let last = array3_value(&points[63]);
        assert!((first[0] - 2.0).abs() <= 1e-12 && first[1].abs() <= 1e-12);
        assert!(
            (first[0] - last[0]).abs() > 1e-3,
            "闭合曲线不应重复首点：{first:?} vs {last:?}"
        );
        assert!(second[1] > 0.0, "参数应从 +X 起逆时针生长");

        // 缺省（不给 options）同样走 64 段。
        let defaulted = call(&mut session, r#"{"op":"curve.tessellate","id":"curve-1"}"#);
        assert_eq!(defaulted["points"].as_array().unwrap().len(), 64);
    }

    #[test]
    fn create_validation_errors_use_stable_codes() {
        let mut session = Session::default();
        let zero_radius = create_circle(&mut session, 0.0);
        assert_eq!(code(&zero_radius), "invalid-parameter");
        assert_eq!(zero_radius["op"], "curve.create");
        assert_eq!(session.handle(&Value::Null)["ok"], Value::Bool(false));

        let zero_normal = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"circle","center":[0,0,0],"normal":[0,0,0],"radius":1}}"#,
        );
        assert_eq!(code(&zero_normal), "invalid-parameter");

        let unknown_kind = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"acorn"}}"#,
        );
        assert_eq!(code(&unknown_kind), "unsupported-kind");

        let collinear = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"arc","start":[0,0,0],"through":[1,0,0],"end":[2,0,0]}}"#,
        );
        assert_eq!(code(&collinear), "invalid-parameter");

        let one_point_spline = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"spline","fitPoints":[[0,0,0]]}}"#,
        );
        assert_eq!(code(&one_point_spline), "invalid-parameter");

        let bad_ellipse = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"ellipse","center":[0,0,0],"normal":[0,0,1],"majorRadius":1,"minorRadius":3}}"#,
        );
        assert_eq!(code(&bad_ellipse), "invalid-parameter");

        // 未知 curve.* op → invalid-parameter（进程存活）。
        let unknown_op = call(&mut session, r#"{"op":"curve.foo","id":"curve-1"}"#);
        assert_eq!(code(&unknown_op), "invalid-parameter");
        assert_eq!(unknown_op["op"], "curve.foo");

        // 无效请求不应污染会话表。
        assert_eq!(call(&mut session, r#"{"op":"status"}"#)["curves"], 0);
    }

    #[test]
    fn three_point_arc_has_no_control_points_and_projects_to_half() {
        let mut session = Session::default();
        let created = create_arc(&mut session);
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        assert_eq!(created["kind"], "arc");
        assert_eq!(created["closed"], Value::Bool(false));
        // 半圆：πr。
        close(number(&created, "length"), PI, 1e-9, "arc length");

        // 圆/弧/椭圆没有自有控制点 → cp:null。
        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        assert_eq!(cp["ok"], Value::Bool(true));
        assert_eq!(cp["cp"], Value::Null);

        // 经过点（弧中点）的归一化参数必须是 0.5。
        let projection = call(
            &mut session,
            r#"{"op":"curve.project","id":"curve-1","point":[0,1,0]}"#,
        );
        assert_eq!(projection["ok"], Value::Bool(true), "{projection}");
        let projected = &projection["projection"];
        close(
            number(projected, "parameter"),
            0.5,
            1e-9,
            "arc midpoint parameter",
        );
        close(
            number(projected, "distance"),
            0.0,
            1e-9,
            "arc midpoint distance",
        );
        let point = array3(projected, "point");
        assert!((point[0]).abs() <= 1e-9 && (point[1] - 1.0).abs() <= 1e-9);

        // 起点/终点对应的归一化参数是 0 / 1。
        let start = call(
            &mut session,
            r#"{"op":"curve.project","id":"curve-1","point":[1,0,0]}"#,
        );
        close(
            number(&start["projection"], "parameter"),
            0.0,
            1e-9,
            "arc start parameter",
        );
        let end = call(
            &mut session,
            r#"{"op":"curve.project","id":"curve-1","point":[-1,0,0]}"#,
        );
        close(
            number(&end["projection"], "parameter"),
            1.0,
            1e-9,
            "arc end parameter",
        );

        let missing_point = call(&mut session, r#"{"op":"curve.project","id":"curve-1"}"#);
        assert_eq!(code(&missing_point), "invalid-parameter");
        let not_found = call(
            &mut session,
            r#"{"op":"curve.project","id":"curve-9","point":[0,0,0]}"#,
        );
        assert_eq!(code(&not_found), "curve-not-found");
        let bad_cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-9"}"#,
        );
        assert_eq!(code(&bad_cp), "curve-not-found");
    }

    #[test]
    fn ellipse_length_is_parametric_integral_and_rotation_maps_to_global_x() {
        let mut session = Session::default();
        // rotation = 0：长轴沿全局 X 在法平面上的投影（normal = +Z → +X）。
        let aligned = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"ellipse","center":[0,0,0],"normal":[0,0,1],"majorRadius":3,"minorRadius":1,"rotation":0}}"#,
        );
        assert_eq!(aligned["ok"], Value::Bool(true), "{aligned}");
        assert_eq!(aligned["kind"], "ellipse");
        assert_eq!(aligned["closed"], Value::Bool(true));
        let bounds = &aligned["bounds"];
        assert_eq!(array3(bounds, "min"), [-3.0, -1.0, 0.0]);
        assert_eq!(array3(bounds, "max"), [3.0, 1.0, 0.0]);
        // 参数积分口径（不是控制点折线）：与独立 Simpson 积分对拍。
        close(
            number(&aligned, "length"),
            ellipse_perimeter(3.0, 1.0),
            1e-8,
            "ellipse perimeter",
        );
        // rotation = 0 时长轴起点在 +X（3,0,0）→ 归一化参数 0。
        let start = call(
            &mut session,
            r#"{"op":"curve.project","id":"curve-1","point":[3,0,0]}"#,
        );
        close(
            number(&start["projection"], "parameter"),
            0.0,
            1e-9,
            "ellipse start parameter",
        );
        close(
            number(&start["projection"], "distance"),
            0.0,
            1e-9,
            "ellipse start distance",
        );

        // rotation = π/2 → 长轴转到 +Y：包围盒 (x,y) = (±1, ±3)。
        let rotated = call(
            &mut session,
            &format!(
                r#"{{"op":"curve.create","spec":{{"kind":"ellipse","center":[0,0,0],"normal":[0,0,1],"majorRadius":3,"minorRadius":1,"rotation":{}}}}}"#,
                std::f64::consts::FRAC_PI_2
            ),
        );
        assert_eq!(rotated["ok"], Value::Bool(true), "{rotated}");
        let bounds = &rotated["bounds"];
        let min = array3(bounds, "min");
        let max = array3(bounds, "max");
        close(min[0], -1.0, 1e-9, "rotated ellipse min x");
        close(max[0], 1.0, 1e-9, "rotated ellipse max x");
        close(min[1], -3.0, 1e-9, "rotated ellipse min y");
        close(max[1], 3.0, 1e-9, "rotated ellipse max y");
        // 长短轴相等（退化成圆）时周长就是 2πr。
        let circular = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"ellipse","center":[0,0,0],"normal":[0,0,1],"majorRadius":2,"minorRadius":2}}"#,
        );
        close(
            number(&circular, "length"),
            4.0 * PI,
            1e-9,
            "circular ellipse length",
        );

        // 法向非单位也要归一化（|normal| = 2 仍是同一个圆）。
        let scaled_normal = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"circle","center":[0,0,0],"normal":[0,0,2],"radius":1}}"#,
        );
        close(
            number(&scaled_normal, "length"),
            TAU,
            1e-9,
            "non-unit normal circle",
        );
        let zero_normal = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"ellipse","normal":[0,0,0],"majorRadius":2,"minorRadius":1}}"#,
        );
        assert_eq!(code(&zero_normal), "invalid-parameter");
    }

    #[test]
    fn split_and_trim_preserve_source_and_report_parameter_ranges() {
        let mut session = Session::default();
        let created = create_circle(&mut session, 2.0);
        let source_length = number(&created, "length");

        let split = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[0.25,0.5]}"#,
        );
        assert_eq!(split["ok"], Value::Bool(true), "{split}");
        let segments = split["segments"].as_array().unwrap();
        assert_eq!(segments.len(), 3);
        let expected_ranges = [[0.0, 0.25], [0.25, 0.5], [0.5, 1.0]];
        let mut total = 0.0;
        for (segment, expected) in segments.iter().zip(expected_ranges) {
            assert_eq!(segment["kind"], "circle", "段必须报源曲线族");
            let range = segment["parameterRange"].as_array().unwrap();
            assert_eq!(range[0].as_f64().unwrap(), expected[0]);
            assert_eq!(range[1].as_f64().unwrap(), expected[1]);
            total += number(segment, "length");
        }
        close(total, source_length, 1e-9, "split 段长之和 = 原长");
        assert_eq!(segments[0]["id"], "curve-2");
        assert_eq!(segments[2]["id"], "curve-4");
        // 源曲线保留、仍可用。
        let source = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-1","options":{"segments":8}}"#,
        );
        assert_eq!(source["ok"], Value::Bool(true));
        close(
            number(&source, "length"),
            source_length,
            1e-9,
            "源曲线长度不变",
        );

        let trim = call(
            &mut session,
            r#"{"op":"curve.trim","id":"curve-1","start":0.25,"end":0.75}"#,
        );
        assert_eq!(trim["ok"], Value::Bool(true), "{trim}");
        let segment = &trim["segment"];
        assert_eq!(segment["kind"], "circle");
        let range = segment["parameterRange"].as_array().unwrap();
        assert_eq!(range[0].as_f64().unwrap(), 0.25);
        assert_eq!(range[1].as_f64().unwrap(), 0.75);
        close(
            number(segment, "length"),
            source_length * 0.5,
            1e-9,
            "trim 半圈长度",
        );

        // 参数非法 / id 不存在 / 不跨接缝。
        let unordered = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[0.5,0.25]}"#,
        );
        assert_eq!(code(&unordered), "invalid-parameter");
        let at_boundary = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[0.0]}"#,
        );
        assert_eq!(code(&at_boundary), "invalid-parameter");
        let empty = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[]}"#,
        );
        assert_eq!(code(&empty), "invalid-parameter");
        let missing = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-99","parameters":[0.5]}"#,
        );
        assert_eq!(code(&missing), "curve-not-found");
        let wrap_trim = call(
            &mut session,
            r#"{"op":"curve.trim","id":"curve-1","start":0.75,"end":0.25}"#,
        );
        assert_eq!(code(&wrap_trim), "invalid-parameter");
        let trim_missing = call(
            &mut session,
            r#"{"op":"curve.trim","id":"curve-99","start":0.25,"end":0.75}"#,
        );
        assert_eq!(code(&trim_missing), "curve-not-found");
    }

    #[test]
    fn divide_full_circle_has_equal_chords_and_distance_remainder() {
        let mut session = Session::default();
        let created = create_circle(&mut session, 1.0);
        let length = number(&created, "length");
        // 半径 1 的整圆：2π。
        close(length, TAU, 1e-9, "unit circle length");

        let divided = call(
            &mut session,
            r#"{"op":"curve.divide","id":"curve-1","segments":8}"#,
        );
        assert_eq!(divided["ok"], Value::Bool(true), "{divided}");
        assert_eq!(divided["closed"], Value::Bool(true));
        assert_eq!(divided["segments"], 8);
        assert_eq!(number(&divided, "remainder"), 0.0);
        close(number(&divided, "length"), length, 1e-9, "divide length");
        let points = divided["points"].as_array().unwrap();
        assert_eq!(points.len(), 8, "闭合曲线按段数等分应给 segments 个点");
        // 接缝点参数为 0；其余点参数 = i/8；相邻弦长一致。
        close(
            number(&points[0], "parameter"),
            0.0,
            1e-12,
            "seam parameter",
        );
        let mut chords = Vec::new();
        let mut previous = array3(&points[0], "point");
        for point in &points[1..] {
            let current = array3(point, "point");
            chords.push(
                ((current[0] - previous[0]).powi(2)
                    + (current[1] - previous[1]).powi(2)
                    + (current[2] - previous[2]).powi(2))
                .sqrt(),
            );
            previous = current;
        }
        let first_chord = chords[0];
        for (index, chord) in chords.iter().enumerate() {
            close(*chord, first_chord, 1e-9, "相邻等分弦长");
            assert!(*chord > 0.1, "第 {index} 段弦长退化：{chord}");
        }
        // 8 段整圆：弦长 = 2·sin(π/8)。
        close(first_chord, 2.0 * (PI / 8.0).sin(), 1e-9, "八分之一弦长");

        // distance 模式：points 只含内部分点（去掉弧长 0 的起点），
        // remainder = 总长 - floor(总长/间距)·间距，segments 回显间距。
        let by_distance = call(
            &mut session,
            r#"{"op":"curve.divide","id":"curve-1","distance":0.5}"#,
        );
        assert_eq!(by_distance["ok"], Value::Bool(true), "{by_distance}");
        close(
            number(&by_distance, "segments"),
            0.5,
            1e-12,
            "distance 回显",
        );
        let expected_remainder = length - (length / 0.5).floor() * 0.5;
        close(
            number(&by_distance, "remainder"),
            expected_remainder,
            1e-9,
            "distance remainder",
        );
        let points = by_distance["points"].as_array().unwrap();
        assert_eq!(points.len(), 12, "弧长 2π、间距 0.5 → 12 个内部分点");
        let first = array3(&points[0], "point");
        // 弧长 0.5 处：单位圆上角度 0.5 rad。
        close(
            (first[0] * first[0] + first[1] * first[1]).sqrt(),
            1.0,
            1e-9,
            "首点在单位圆上",
        );
        assert!(
            first[0] < 0.99 && first[1] > 0.4,
            "distance 模式首点应在弧长 d 处，而不是接缝：{first:?}"
        );
        for point in points {
            let parameter = number(point, "parameter");
            assert!(
                parameter > 0.0 && parameter < 1.0,
                "内部分点的归一化参数必须在 (0,1)：{parameter}"
            );
        }

        // 恰一个 segments/distance；segments >= 2。
        let both = call(
            &mut session,
            r#"{"op":"curve.divide","id":"curve-1","segments":8,"distance":0.5}"#,
        );
        assert_eq!(code(&both), "invalid-parameter");
        let neither = call(&mut session, r#"{"op":"curve.divide","id":"curve-1"}"#);
        assert_eq!(code(&neither), "invalid-parameter");
        let too_few = call(
            &mut session,
            r#"{"op":"curve.divide","id":"curve-1","segments":1}"#,
        );
        assert_eq!(code(&too_few), "invalid-parameter");
        let missing = call(
            &mut session,
            r#"{"op":"curve.divide","id":"curve-99","segments":8}"#,
        );
        assert_eq!(code(&missing), "curve-not-found");
    }

    #[test]
    fn nurbs_create_control_points_set_poles_and_insert_knot_round_trip() {
        let mut session = Session::default();
        let created = create_tight_nurbs(&mut session);
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        assert_eq!(created["kind"], "nurbs");

        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        assert_eq!(cp["ok"], Value::Bool(true), "{cp}");
        let cp = &cp["cp"];
        assert_eq!(cp["degree"], 3);
        assert_eq!(cp["rational"], Value::Bool(false));
        assert_eq!(cp["periodic"], Value::Bool(false));
        assert_eq!(cp["poles"].as_array().unwrap().len(), 4);
        assert_eq!(cp["weights"], Value::Null);
        // 结点给的是 distinct + 重数（不是完整结点向量）。
        assert_eq!(cp["knots"], serde_json::json!([0.0, 1.0]));
        assert_eq!(cp["multiplicities"], serde_json::json!([4, 4]));

        // set_poles：同一 id 重建，控制点变化、曲线仍可用。
        let edited = call(
            &mut session,
            r#"{"op":"curve.set_poles","id":"curve-1","edits":[{"index":0,"point":[-1,0,0]}]}"#,
        );
        assert_eq!(edited["ok"], Value::Bool(true), "{edited}");
        assert_eq!(edited["id"], "curve-1");
        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        assert_eq!(cp["cp"]["poles"][0], serde_json::json!([-1.0, 0.0, 0.0]));

        // insert_knot：times 缺省 1，cp 的 distinct 结点多出一个（重数 1）。
        let inserted = call(
            &mut session,
            r#"{"op":"curve.insert_knot","id":"curve-1","u":0.5}"#,
        );
        assert_eq!(inserted["ok"], Value::Bool(true), "{inserted}");
        let cp = &inserted["cp"];
        assert_eq!(cp["poles"].as_array().unwrap().len(), 5);
        assert_eq!(cp["knots"], serde_json::json!([0.0, 0.5, 1.0]));
        assert_eq!(cp["multiplicities"], serde_json::json!([4, 1, 4]));
        assert_eq!(inserted["info"]["id"], "curve-1");
        assert_eq!(inserted["info"]["kind"], "nurbs");
        // 几何不变：插入结点前后长度一致（≤1e-9）。
        close(
            number(&inserted["info"], "length"),
            number(&edited, "length"),
            1e-9,
            "结点插入不改变弧长",
        );

        // set_weights 只对有理曲线；重建失败保持旧曲线可用。
        let non_rational = call(
            &mut session,
            r#"{"op":"curve.set_weights","id":"curve-1","edits":[{"index":0,"weight":2}]}"#,
        );
        assert_eq!(code(&non_rational), "invalid-parameter");
        let out_of_range = call(
            &mut session,
            r#"{"op":"curve.set_poles","id":"curve-1","edits":[{"index":9,"point":[0,0,0]}]}"#,
        );
        assert_eq!(code(&out_of_range), "invalid-parameter");
        let still_there = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        assert_eq!(
            still_there["ok"],
            Value::Bool(true),
            "失败的编辑不能破坏旧曲线"
        );
        assert_eq!(still_there["cp"]["poles"].as_array().unwrap().len(), 5);

        let outside_knots = call(
            &mut session,
            r#"{"op":"curve.insert_knot","id":"curve-1","u":5.0}"#,
        );
        assert_eq!(code(&outside_knots), "invalid-parameter");

        // 有理 NURBS：weights 往返 + set_weights 生效。
        let rational = call(
            &mut session,
            r#"{"op":"curve.nurbs_create","spec":{"degree":2,"poles":[[3,0,0],[3,3,0],[0,3,0],[0,0,0]],"weights":[1,0.7071067811865476,1,1],"knots":[0,1,2],"multiplicities":[3,1,3]}}"#,
        );
        assert_eq!(rational["ok"], Value::Bool(true), "{rational}");
        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-2"}"#,
        );
        assert_eq!(cp["cp"]["rational"], Value::Bool(true));
        assert_eq!(
            cp["cp"]["weights"].as_array().unwrap().len(),
            4,
            "weights 必须按 4 个控制点返回"
        );
        let reweighted = call(
            &mut session,
            r#"{"op":"curve.set_weights","id":"curve-2","edits":[{"index":1,"weight":0.5}]}"#,
        );
        assert_eq!(reweighted["ok"], Value::Bool(true), "{reweighted}");
        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-2"}"#,
        );
        close(
            cp["cp"]["weights"][1].as_f64().unwrap(),
            0.5,
            1e-12,
            "权重更新",
        );
        let bad_weight = call(
            &mut session,
            r#"{"op":"curve.set_weights","id":"curve-2","edits":[{"index":1,"weight":0}]}"#,
        );
        assert_eq!(code(&bad_weight), "invalid-parameter");

        // 非 spline/nurbs 曲线：编辑 op 一律 invalid-parameter。
        create_circle(&mut session, 1.0);
        let circle_id = "curve-3";
        for op in ["curve.set_poles", "curve.set_weights", "curve.insert_knot"] {
            let response = call(
                &mut session,
                &format!(r#"{{"op":"{op}","id":"{circle_id}","edits":[],"u":0.5}}"#),
            );
            assert_eq!(code(&response), "invalid-parameter", "{op} 应拒绝解析曲线");
        }
    }

    #[test]
    fn nurbs_create_validation_rejects_broken_specs() {
        let mut session = Session::default();
        let cases = [
            // degree 越界。
            r#"{"op":"curve.nurbs_create","spec":{"degree":0,"poles":[[0,0,0],[1,0,0]],"knots":[0,1],"multiplicities":[2,2]}}"#,
            // 控制点不足以支撑 degree。
            r#"{"op":"curve.nurbs_create","spec":{"degree":3,"poles":[[0,0,0],[1,0,0],[2,0,0]],"knots":[0,1],"multiplicities":[4,4]}}"#,
            // knots 非严格升序。
            r#"{"op":"curve.nurbs_create","spec":{"degree":1,"poles":[[0,0,0],[1,0,0],[2,0,0]],"knots":[1,0,2],"multiplicities":[2,1,2]}}"#,
            // 非周期重数总和不匹配（6 != 4 + 2 + 1）。
            r#"{"op":"curve.nurbs_create","spec":{"degree":2,"poles":[[0,0,0],[1,0,0],[2,0,0],[3,0,0]],"knots":[0,1,2],"multiplicities":[3,1,2]}}"#,
            // weights 长度不匹配。
            r#"{"op":"curve.nurbs_create","spec":{"degree":1,"poles":[[0,0,0],[1,0,0]],"weights":[1,1,1],"knots":[0,1],"multiplicities":[2,2]}}"#,
            // 周期首尾重数不等。
            r#"{"op":"curve.nurbs_create","spec":{"degree":2,"poles":[[0,0,0],[1,0,0],[1,1,0]],"knots":[0,1,2],"multiplicities":[3,1,2],"periodic":true}}"#,
            // 缺 spec。
            r#"{"op":"curve.nurbs_create"}"#,
        ];
        for request in cases {
            let response = call(&mut session, request);
            assert_eq!(
                code(&response),
                "invalid-parameter",
                "请求应被拒绝：{request} → {response}"
            );
        }
        assert_eq!(call(&mut session, r#"{"op":"status"}"#)["curves"], 0);
    }

    #[test]
    fn nurbs_bounds_are_tight_not_control_point_hull() {
        let mut session = Session::default();
        let created = create_tight_nurbs(&mut session);
        let bounds = &created["bounds"];
        let min = array3(bounds, "min");
        let max = array3(bounds, "max");
        // 控制点盒 y ∈ [-10, 10]；三次 Bézier 的实际极值 y = ±10·√3/6 ≈ ±2.8868。
        assert!(
            max[1] < 5.0,
            "bounds 必须明显小于控制点盒（max y = {}）",
            max[1]
        );
        assert!(max[1] > 2.5, "紧盒不能过小（max y = {}）", max[1]);
        close(max[1], 10.0 * 3.0_f64.sqrt() / 6.0, 1e-6, "紧盒 max y");
        close(min[1], -10.0 * 3.0_f64.sqrt() / 6.0, 1e-6, "紧盒 min y");
        close(min[0], 0.0, 1e-9, "紧盒 min x");
        close(max[0], 20.0, 1e-9, "紧盒 max x");
    }

    #[test]
    fn intersect_sorts_by_parameter_and_rejects_overlap() {
        let mut session = Session::default();
        create_circle(&mut session, 1.0);
        call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"circle","center":[1,0,0],"normal":[0,0,1],"radius":1}}"#,
        );
        let intersected = call(
            &mut session,
            r#"{"op":"curve.intersect","a":"curve-1","b":"curve-2"}"#,
        );
        assert_eq!(intersected["ok"], Value::Bool(true), "{intersected}");
        let intersections = intersected["intersections"].as_array().unwrap();
        assert_eq!(intersections.len(), 2, "两圆应有两个交点");
        let first = &intersections[0];
        let second = &intersections[1];
        let parameter_a = number(first, "parameterA");
        let next_parameter_a = number(second, "parameterA");
        assert!(
            parameter_a < next_parameter_a,
            "交点必须按 A 的参数升序：{parameter_a} < {next_parameter_a}"
        );
        close(parameter_a, 1.0 / 6.0, 1e-9, "第一个交点参数 A");
        close(next_parameter_a, 5.0 / 6.0, 1e-9, "第二个交点参数 A");
        // 交点在两条曲线上（距离圆心都是 1），残差很小。
        for intersection in intersections {
            let point = array3(intersection, "point");
            close(
                (point[0] * point[0] + point[1] * point[1]).sqrt(),
                1.0,
                1e-9,
                "交点在圆 A 上",
            );
            close(
                ((point[0] - 1.0).powi(2) + point[1] * point[1]).sqrt(),
                1.0,
                1e-9,
                "交点在圆 B 上",
            );
            assert!(number(intersection, "separation") <= 1e-9);
        }

        // 同一条曲线（区间重合）→ operation-failed，不返回有限个点。
        let overlapping = call(
            &mut session,
            r#"{"op":"curve.intersect","a":"curve-1","b":"curve-1"}"#,
        );
        assert_eq!(code(&overlapping), "operation-failed");
        let missing = call(
            &mut session,
            r#"{"op":"curve.intersect","a":"curve-1","b":"curve-9"}"#,
        );
        assert_eq!(code(&missing), "curve-not-found");
        let no_b = call(&mut session, r#"{"op":"curve.intersect","a":"curve-1"}"#);
        assert_eq!(code(&no_b), "invalid-parameter");

        // 同心圆：没有交点 → 空数组（不是错误）。
        call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"circle","center":[0,0,0],"normal":[0,0,1],"radius":2}}"#,
        );
        let disjoint = call(
            &mut session,
            r#"{"op":"curve.intersect","a":"curve-1","b":"curve-3"}"#,
        );
        assert_eq!(disjoint["ok"], Value::Bool(true), "{disjoint}");
        assert!(disjoint["intersections"].as_array().unwrap().is_empty());

        // 内切圆（半径 2 的 curve-3 与半径 1、圆心 (1,0) 的 curve-2，圆心距
        // 1 = 半径差）只有一个几何交点：相切邻域的多个近似命中必须去重成
        // 一个点（不能返回 2–3 个同位置的点）。
        let tangent = call(
            &mut session,
            r#"{"op":"curve.intersect","a":"curve-3","b":"curve-2"}"#,
        );
        assert_eq!(tangent["ok"], Value::Bool(true), "{tangent}");
        let intersections = tangent["intersections"].as_array().unwrap();
        assert_eq!(intersections.len(), 1, "相切只应有一个交点：{tangent}");
        let point = array3(&intersections[0], "point");
        close(point[0], 2.0, 1e-6, "内切点 x");
        close(point[1], 0.0, 1e-6, "内切点 y");
    }

    #[test]
    fn offset_positive_is_outward_and_source_is_kept() {
        let mut session = Session::default();
        let created = create_circle(&mut session, 2.0);
        let source_length = number(&created, "length");
        let outward = call(
            &mut session,
            r#"{"op":"curve.offset","id":"curve-1","distance":0.5}"#,
        );
        assert_eq!(outward["ok"], Value::Bool(true), "{outward}");
        assert_eq!(outward["kind"], "circle");
        assert_eq!(outward["id"], "curve-2");
        assert_eq!(outward["closed"], Value::Bool(true));
        // 外侧 +0.5 → 半径 2.5。
        close(
            number(&outward, "length"),
            2.0 * PI * 2.5,
            1e-9,
            "外侧偏移周长",
        );
        let bounds = &outward["bounds"];
        close(array3(bounds, "max")[0], 2.5, 1e-9, "外侧偏移包围盒");
        // 负号 = 内侧。
        let inward = call(
            &mut session,
            r#"{"op":"curve.offset","id":"curve-1","distance":-0.5}"#,
        );
        assert_eq!(inward["ok"], Value::Bool(true), "{inward}");
        close(
            number(&inward, "length"),
            2.0 * PI * 1.5,
            1e-9,
            "内侧偏移周长",
        );
        // 源曲线保留。
        let source = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-1","options":{"segments":8}}"#,
        );
        close(
            number(&source, "length"),
            source_length,
            1e-9,
            "偏移不改变源曲线",
        );

        // 不支持偏移的族 → invalid-parameter；零距离 → invalid-parameter。
        create_tight_nurbs(&mut session);
        let nurbs_offset = call(
            &mut session,
            r#"{"op":"curve.offset","id":"curve-4","distance":0.5}"#,
        );
        assert_eq!(code(&nurbs_offset), "invalid-parameter");
        let zero = call(
            &mut session,
            r#"{"op":"curve.offset","id":"curve-1","distance":0}"#,
        );
        assert_eq!(code(&zero), "invalid-parameter");
        let missing = call(
            &mut session,
            r#"{"op":"curve.offset","id":"curve-99","distance":0.5}"#,
        );
        assert_eq!(code(&missing), "curve-not-found");
    }

    #[test]
    fn spline_creation_is_closed_spline_periodic_and_dispose_is_idempotent() {
        let mut session = Session::default();
        let open = create_spline(&mut session);
        assert_eq!(open["ok"], Value::Bool(true), "{open}");
        assert_eq!(open["kind"], "spline");
        assert_eq!(open["closed"], Value::Bool(false));
        // 5 个插值点 → 三次、5 个控制点（过点插值可以精确经过每个 fitPoint）。
        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        assert_eq!(cp["cp"]["degree"], 3);
        assert_eq!(cp["cp"]["poles"].as_array().unwrap().len(), 5);
        // 经过点：project 到 fitPoint 的距离 ≈ 0，参数是弦长参数化。
        for (index, expected) in [(0, 0.0), (4, 1.0)] {
            let fit_point = if index == 0 {
                [0.0, 0.0, 0.0]
            } else {
                [4.0, 0.0, 0.0]
            };
            let projection = call(
                &mut session,
                &format!(
                    r#"{{"op":"curve.project","id":"curve-1","point":[{},{},{}]}}"#,
                    fit_point[0], fit_point[1], fit_point[2]
                ),
            );
            close(
                number(&projection["projection"], "distance"),
                0.0,
                1e-12,
                "spline 必须精确经过 fitPoint",
            );
            close(
                number(&projection["projection"], "parameter"),
                expected,
                1e-9,
                "fitPoint 的归一化参数",
            );
        }

        // 闭合插值：周期 B 样条，open/closed 由 closed 字段决定。
        let closed = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"spline","fitPoints":[[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]],"closed":true}}"#,
        );
        assert_eq!(closed["ok"], Value::Bool(true), "{closed}");
        assert_eq!(closed["closed"], Value::Bool(true));
        let cp = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-2"}"#,
        );
        assert_eq!(cp["cp"]["periodic"], Value::Bool(true));
        let first = array3_value(&cp["cp"]["poles"][0]);
        let last_control = cp["cp"]["poles"].as_array().unwrap().len();
        let tail = array3_value(&cp["cp"]["poles"][last_control - 1]);
        assert!(
            (first[0] - tail[0]).abs() > 1e-6 || (first[1] - tail[1]).abs() > 1e-6,
            "周期样条的控制点列不应重复首点"
        );

        // dispose 幂等；释放后其它 op → curve-not-found。
        let freed = call(&mut session, r#"{"op":"curve.dispose","id":"curve-2"}"#);
        assert_eq!(freed["ok"], Value::Bool(true));
        assert_eq!(freed["freed"], Value::Bool(true));
        let again = call(&mut session, r#"{"op":"curve.dispose","id":"curve-2"}"#);
        assert_eq!(again["ok"], Value::Bool(true));
        assert_eq!(again["freed"], Value::Bool(false));
        let gone = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-2"}"#,
        );
        assert_eq!(code(&gone), "curve-not-found");
        // dispose 缺 id → invalid-parameter（对不存在 id 幂等，不算错误）。
        let missing_id = call(&mut session, r#"{"op":"curve.dispose"}"#);
        assert_eq!(code(&missing_id), "invalid-parameter");
        // status 报曲线数。
        let status = call(&mut session, r#"{"op":"status"}"#);
        assert_eq!(status["curves"], 1);
        // 闭合样条可以继续 split/trim/divide（参数域保持）。
        let split = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[0.5]}"#,
        );
        assert_eq!(split["ok"], Value::Bool(true), "{split}");
        let segments = split["segments"].as_array().unwrap();
        assert_eq!(segments.len(), 2);
    }

    #[test]
    fn tessellate_arc_defaults_to_32_segments_and_contains_endpoints() {
        let mut session = Session::default();
        create_arc(&mut session);
        let tessellated = call(&mut session, r#"{"op":"curve.tessellate","id":"curve-1"}"#);
        let points = tessellated["points"].as_array().unwrap();
        assert_eq!(points.len(), 33, "开放弧缺省 32 段 → 33 个点（含两端点）");
        assert_eq!(tessellated["closed"], Value::Bool(false));
        let first = array3_value(&points[0]);
        let last = array3_value(&points[32]);
        close(first[0], 1.0, 1e-12, "弧首点");
        close(last[0], -1.0, 1e-12, "弧末点");

        // chord 模式（不给 segments）走自适应弦高采样，闭合曲线不重复首点。
        create_circle(&mut session, 1.0);
        let chorded = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-2","options":{"chord":0.05}}"#,
        );
        assert_eq!(chorded["ok"], Value::Bool(true), "{chorded}");
        assert_eq!(chorded["closed"], Value::Bool(true));
        let points = chorded["points"].as_array().unwrap();
        assert!(points.len() > 4, "弦高 0.05 应给出足够密的折线");
        let first = array3_value(&points[0]);
        let last = array3_value(&points[points.len() - 1]);
        let gap = ((first[0] - last[0]).powi(2) + (first[1] - last[1]).powi(2)).sqrt();
        assert!(gap > 1e-3, "闭合曲线不应重复首点（gap = {gap}）");

        // 错误：segments 过小、chord 非正、id 不存在。
        let bad_segments = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-2","options":{"segments":1}}"#,
        );
        assert_eq!(code(&bad_segments), "invalid-parameter");
        let bad_chord = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-2","options":{"chord":0}}"#,
        );
        assert_eq!(code(&bad_chord), "invalid-parameter");
        let missing = call(&mut session, r#"{"op":"curve.tessellate","id":"curve-9"}"#);
        assert_eq!(code(&missing), "curve-not-found");
        // segments 优先于 chord：同时给时按 segments 出点。
        let both = call(
            &mut session,
            r#"{"op":"curve.tessellate","id":"curve-2","options":{"segments":8,"chord":0.001}}"#,
        );
        assert_eq!(both["points"].as_array().unwrap().len(), 8);
    }

    #[test]
    fn split_segments_can_be_edited_and_keep_source_family() {
        let mut session = Session::default();
        create_spline(&mut session);
        let split = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[0.5]}"#,
        );
        assert_eq!(split["ok"], Value::Bool(true), "{split}");
        let segment_id = split["segments"][0]["id"].as_str().unwrap().to_string();
        assert_eq!(split["segments"][0]["kind"], "spline");
        // 段的 kind 是源曲线族，但底层是 NURBS → 有自有控制点。
        let cp = call(
            &mut session,
            &format!(r#"{{"op":"curve.control_points","id":"{segment_id}"}}"#),
        );
        assert_eq!(cp["ok"], Value::Bool(true), "{cp}");
        assert!(cp["cp"].is_object(), "spline 段应返回控制点");
        // 段可以继续 set_poles / insert_knot（参数域是段的自然域）。
        let domain = cp["cp"]["knots"].as_array().unwrap();
        let last_knot = domain[domain.len() - 1].as_f64().unwrap();
        let insert = call(
            &mut session,
            &format!(
                r#"{{"op":"curve.insert_knot","id":"{segment_id}","u":{}}}"#,
                last_knot * 0.5
            ),
        );
        assert_eq!(insert["ok"], Value::Bool(true), "{insert}");
    }

    #[test]
    fn split_sum_matches_source_length_for_nurbs() {
        let mut session = Session::default();
        let created = create_spline(&mut session);
        let source_length = number(&created, "length");
        let split = call(
            &mut session,
            r#"{"op":"curve.split","id":"curve-1","parameters":[0.125,0.375,0.625,0.875]}"#,
        );
        assert_eq!(split["ok"], Value::Bool(true), "{split}");
        let segments = split["segments"].as_array().unwrap();
        assert_eq!(segments.len(), 5);
        let mut total = 0.0;
        let mut previous = 0.0;
        for segment in segments {
            let range = segment["parameterRange"].as_array().unwrap();
            close(
                range[0].as_f64().unwrap(),
                previous,
                1e-12,
                "parameterRange 下界",
            );
            previous = range[1].as_f64().unwrap();
            total += number(segment, "length");
        }
        close(previous, 1.0, 1e-12, "parameterRange 收在 1");
        close(total, source_length, 1e-9, "split 段长之和 = 原长");
    }

    #[test]
    fn arc_three_point_clockwise_sweep_still_reports_natural_length() {
        let mut session = Session::default();
        // 起点 → 经过点在 +Y 方向、终点在 -X：法向/扫角由内核选取。
        let created = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"arc","start":[1,0,0],"through":[0,-1,0],"end":[0,1,0]}}"#,
        );
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        let length = number(&created, "length");
        assert!(length > 3.0, "大弧长度应大于 π：{length}");
        // 经过点投影到弧上距离 ≈ 0。
        let projection = call(
            &mut session,
            r#"{"op":"curve.project","id":"curve-1","point":[0,-1,0]}"#,
        );
        close(
            number(&projection["projection"], "distance"),
            0.0,
            1e-9,
            "大弧经过点投影",
        );
        assert_eq!(created["kind"], "arc");
    }

    #[test]
    fn remove_knot_round_trip_and_error_paths() {
        let mut session = Session::default();
        let created = create_spline(&mut session);
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        let source_length = number(&created, "length");
        let before = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        let poles_before = before["cp"]["poles"].as_array().unwrap().len();

        // 插入 0.5 处的结点（原曲线已有 0.5 结点，重数 1 → 2），再按 distinct
        // 下标删掉这一次插入。
        let inserted = call(
            &mut session,
            r#"{"op":"curve.insert_knot","id":"curve-1","u":0.5}"#,
        );
        assert_eq!(inserted["ok"], Value::Bool(true), "{inserted}");
        let poles_after_insert = inserted["cp"]["poles"].as_array().unwrap().len();
        assert_eq!(poles_after_insert, poles_before + 1);
        let index = inserted["cp"]["knots"]
            .as_array()
            .unwrap()
            .iter()
            .position(|knot| knot.as_f64() == Some(0.5))
            .expect("distinct 结点里应有 0.5")
            + 1;

        let removed = call(
            &mut session,
            &format!(r#"{{"op":"curve.remove_knot","id":"curve-1","index":{index},"times":1}}"#),
        );
        assert_eq!(removed["ok"], Value::Bool(true), "{removed}");
        assert_eq!(removed["op"], "curve.remove_knot");
        assert_eq!(
            removed["cp"]["poles"].as_array().unwrap().len(),
            poles_before,
            "删除后极点应少 1"
        );
        close(
            number(&removed["info"], "length"),
            source_length,
            1e-9,
            "remove_knot 后 length",
        );
        assert_eq!(removed["info"]["kind"], "spline");

        // 1) id 不存在 → curve-not-found。
        let missing = call(
            &mut session,
            r#"{"op":"curve.remove_knot","id":"curve-99","index":2}"#,
        );
        assert_eq!(code(&missing), "curve-not-found");
        // 2) 首尾（端点）结点 → invalid-parameter。
        let endpoint = call(
            &mut session,
            r#"{"op":"curve.remove_knot","id":"curve-1","index":1}"#,
        );
        assert_eq!(code(&endpoint), "invalid-parameter");
        assert!(
            endpoint["message"]
                .as_str()
                .unwrap_or_default()
                .contains("knot.endpoint"),
            "端点错误应带稳定码：{endpoint}"
        );
        // 3) times > 重数 → invalid-parameter。
        let too_many = call(
            &mut session,
            r#"{"op":"curve.remove_knot","id":"curve-1","index":2,"times":2}"#,
        );
        assert_eq!(code(&too_many), "invalid-parameter");
        assert!(
            too_many["message"]
                .as_str()
                .unwrap_or_default()
                .contains("knot.multiplicity"),
            "重数错误应带稳定码：{too_many}"
        );
        // 失败路径不得改表：原曲线仍可读、极点数量不变。
        let intact = call(
            &mut session,
            r#"{"op":"curve.control_points","id":"curve-1"}"#,
        );
        assert_eq!(intact["ok"], Value::Bool(true), "{intact}");
        assert_eq!(
            intact["cp"]["poles"].as_array().unwrap().len(),
            poles_before
        );

        // 4) 圆没有自有结点向量 → invalid-parameter（与 insert_knot 同口径）。
        let circle = create_circle(&mut session, 1.0);
        assert_eq!(circle["ok"], Value::Bool(true), "{circle}");
        let on_circle = call(
            &mut session,
            r#"{"op":"curve.remove_knot","id":"curve-2","index":2}"#,
        );
        assert_eq!(code(&on_circle), "invalid-parameter");
        assert!(
            on_circle["message"]
                .as_str()
                .unwrap_or_default()
                .contains("spline/nurbs"),
            "圆应被明确拒绝：{on_circle}"
        );
    }
}
