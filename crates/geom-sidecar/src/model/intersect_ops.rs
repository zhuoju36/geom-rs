//! 求交产品化 op（协议 §12）：P1 两实体交线接入 sidecar。
//!
//! 两个 op：
//!
//! - `brep.section_curves`：两个封闭实体（`body-N`）的**表面-表面交线**，
//!   直接映射内核 [`geom_adv::section_curves`]，输出协议 §12 的 `curves[]`
//!   （`points` 为 `[[x,y,z],…]`、`closed`、`approximate`、
//!   `analytic`、`provenance:[a,b]|null`）与 `warnings[]`。源 id 只接受
//!   `body-N`（`bodies` 表），不存在 → `body-not-found`。
//! - `brep.section`：把同一交线结果装配成**边-only Brep**（每条折线一条
//!   `PolylineCurve` + 顶点 + 一条 `Edge`，**不建 face / shell**），注册为
//!   新的 `brep-N`。`area` 恒 0、`faceCount` 恒 0；`valid` **由
//!   `Brep::validate` 实测决定，不伪造**。
//!
//! # 边-only Brep 的可行性（实测结论）
//!
//! `Brep::validate`（`crates/geom-core/src/validate.rs`）**接受**只有
//! `curves / edges / vertices`、没有 `faces / shells / surfaces` 的 Brep：
//!
//! - 几何段只查全局 `tolerance` 与 surfaces/curves 自身（`PolylineCurve`
//!   要求 ≥2 个有限点）；
//! - 拓扑实体段对空 `trims / loops / faces` 无校验，edges 只查 `curve` 索引、
//!   顶点索引与容差；
//! - `validate_shells` 在 `brep.shells.is_empty()` 时**提前返回**，因此
//!   `flags.closed/solid`、`shell.face-uncovered`、闭合壳边使用次数都**不会**
//!   触发；`loops_closed` 只遍历 faces，空 faces 无检查。
//!
//! 测试 `edge_only_brep_is_valid_in_kernel`（本模块）对这条结论做了断言，
//! 不是注释里的假设。
//!
//! # 错误码（协议 §12 + §1）
//!
//! - `a` / `b` 不存在 → `body-not-found`；
//! - 内核 `section.curves-open`（输入不封闭 / 缺完整拓扑）、
//!   `section.curves-empty` 等 → `operation-failed`，message 透传内核错误码；
//! - `allowNumeric=false` 且内核 `section.curves-numeric` → `unsupported-kind`
//!   （message 透传）；
//! - `tolerance` 非有限/≤0、`allowNumeric` 非布尔、缺 `a`/`b` → `invalid-parameter`。
//!
//! # 已知限制
//!
//! - 两实体**不相交**时 `brep.section_curves` 返回 `curves:[]`（正常结果）；
//!   `brep.section` 会注册一个**空 Brep**（`edgeCount=curveCount=faceCount=0`、
//!   `area=0`、`valid=true`、`bounds` 退化为原点），不自造失败。
//! - 点列精度由内核 `tolerance` 决定；数值交线（`approximate=true`）的点不保证
//!   逐点落在闭式几何上（见内核模块文档）。
//! - 装配不改 `flags`：结果 `solid=false`、`closed=false`
//!   （边-only 复合体本来就不闭合，不冒充实体）。

use std::collections::HashMap;

use geom_adv::{section_curves, AdvError, SectionCurvesOptions, SectionCurvesReport};
use geom_core::brep::{Brep, Edge, Vertex};
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::math::Point3;
use geom_ops::brep_bounds;
use serde_json::{json, Map, Value};

use super::{
    error_response, field, number_from, required_string, Session, BODY_NOT_FOUND,
    INVALID_PARAMETER, OPERATION_FAILED, UNSUPPORTED_KIND,
};

/// 协议 §12 缺省建模容差。
const DEFAULT_TOLERANCE: f64 = 1e-7;

impl Session {
    pub(crate) fn brep_section_curves(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "brep.section_curves";
        let report = match self.section_report(object, OP) {
            Ok(report) => report,
            Err(response) => return response,
        };
        let curves: Vec<Value> = report
            .curves
            .iter()
            .map(super::intersection_curve_json)
            .collect();
        json!({
            "ok": true,
            "op": OP,
            "curves": curves,
            "warnings": report.warnings,
        })
    }

    pub(crate) fn brep_section(&mut self, object: &Map<String, Value>) -> Value {
        const OP: &str = "brep.section";
        // 借用期间只算内核结果；装配/登记放在借用结束之后。
        let (report, tolerance) = {
            let (first, second, options) = match self.section_request(object, OP) {
                Ok(request) => request,
                Err(response) => return response,
            };
            match section_curves(first, second, &options) {
                Ok(report) => (report, options.tolerance),
                Err(error) => return section_error_response(OP, &error),
            }
        };
        let brep = assemble_section_brep(&report, tolerance);
        let counts = brep.counts();
        // 如实报告：valid 是 validate 的实测结果，不是常量。
        let valid = brep.validate().is_ok();
        let bounds = section_bounds_json(&brep);
        self.brep_next += 1;
        let id = format!("brep-{}", self.brep_next);
        self.breps.insert(id.clone(), brep);
        json!({
            "ok": true,
            "op": OP,
            "id": id,
            "kind": "section",
            // 边-only：没有面，面积恒 0（不是算出来的近似值）。
            "area": 0,
            "bounds": bounds,
            "faceCount": counts.faces,
            "valid": valid,
            "edgeCount": counts.edges,
            "curveCount": counts.curves,
        })
    }

    /// 解析 §12 的 `a` / `b` / `tolerance` / `allowNumeric` 并跑内核。
    ///
    /// 返回的报告是所有权数据，调用方可以随后自由 `&mut self` 登记结果。
    fn section_report(
        &self,
        object: &Map<String, Value>,
        op: &str,
    ) -> Result<SectionCurvesReport, Value> {
        let (first, second, options) = self.section_request(object, op)?;
        section_curves(first, second, &options).map_err(|error| section_error_response(op, &error))
    }

    fn section_request<'a>(
        &'a self,
        object: &Map<String, Value>,
        op: &str,
    ) -> Result<(&'a Brep, &'a Brep, SectionCurvesOptions), Value> {
        let first = self.section_body(object, "a", op)?;
        let second = self.section_body(object, "b", op)?;
        let tolerance = match field(object, &["tolerance"]) {
            Some(value) => match number_from(value, "tolerance") {
                Ok(tolerance) => tolerance,
                Err(message) => return Err(error_response(op, INVALID_PARAMETER, message)),
            },
            None => DEFAULT_TOLERANCE,
        };
        if tolerance <= 0.0 {
            return Err(error_response(
                op,
                INVALID_PARAMETER,
                format!("tolerance 必须是有限正数，实际为 {tolerance}"),
            ));
        }
        let allow_numeric = match field(object, &["allowNumeric"]) {
            Some(Value::Bool(value)) => *value,
            Some(other) => {
                return Err(error_response(
                    op,
                    INVALID_PARAMETER,
                    format!("allowNumeric 必须是布尔值，实际为 {other}"),
                ))
            }
            None => true,
        };
        Ok((
            first,
            second,
            SectionCurvesOptions {
                tolerance,
                allow_numeric,
            },
        ))
    }

    /// `a` / `b` 只按 `body-N` 表解析（协议 §12：必须是 body）。
    fn section_body<'a>(
        &'a self,
        object: &Map<String, Value>,
        name: &str,
        op: &str,
    ) -> Result<&'a Brep, Value> {
        let id = match required_string(
            object,
            &[name],
            &format!("{op} 需要非空字符串 id 字段 {name:?}"),
        ) {
            Ok(id) => id,
            Err(message) => return Err(error_response(op, INVALID_PARAMETER, message)),
        };
        self.bodies
            .get(&id)
            .ok_or_else(|| error_response(op, BODY_NOT_FOUND, format!("{id} 不存在")))
    }
}

/// 内核错误 → 协议错误码：数值解被禁 → `unsupported-kind`，其余 → `operation-failed`。
fn section_error_response(op: &str, error: &AdvError) -> Value {
    let code = if error.code == "section.curves-numeric" {
        UNSUPPORTED_KIND
    } else {
        OPERATION_FAILED
    };
    error_response(op, code, format!("{}: {}", error.code, error.message))
}

/// 把交线折线装配成边-only Brep：一条折线 → 一条曲线 + 一条边 + 端点顶点。
///
/// - 顶点按坐标**逐位**去重（内核事件端点相邻片段逐位相同），共享端点因此共享
///   顶点；
/// - 闭环折线的起点与终点是同一个顶点；
/// - 少于 2 个点的折线是退化结果，直接跳过（不产生非法曲线/边）；
/// - 不建 face / shell，`flags` 保持默认（`solid=false`、`closed=false`）。
fn assemble_section_brep(report: &SectionCurvesReport, tolerance: f64) -> Brep {
    let mut brep = Brep::new(tolerance);
    let mut vertex_table: HashMap<(u64, u64, u64), usize> = HashMap::new();
    for curve in &report.curves {
        let Some(start_point) = curve.points.first().copied() else {
            continue;
        };
        if curve.points.len() < 2 {
            continue;
        }
        let curve_index = brep.curves.len();
        brep.curves.push(Curve::Polyline(PolylineCurve {
            reversed: false,
            points: curve.points.clone(),
            closed: curve.closed,
        }));
        let start = intern_vertex(&mut brep, &mut vertex_table, start_point, tolerance);
        let end_point = if curve.closed {
            // 闭环：首末点是同一个顶点（`PolylineCurve::effective_points` 会补回
            // 首点，闭合段由曲线自己表达）。
            start_point
        } else {
            curve.points.last().copied().unwrap_or(start_point)
        };
        let end = intern_vertex(&mut brep, &mut vertex_table, end_point, tolerance);
        brep.edges.push(Edge {
            curve: curve_index,
            vertex_start: Some(start),
            vertex_end: Some(end),
            tolerance,
            domain: None,
        });
    }
    brep
}

/// 按坐标位模式登记顶点（`-0.0` 归一成 `+0.0`，避免同一坐标两个键）。
fn intern_vertex(
    brep: &mut Brep,
    table: &mut HashMap<(u64, u64, u64), usize>,
    point: Point3,
    tolerance: f64,
) -> usize {
    let key = (
        canonical_bits(point.x),
        canonical_bits(point.y),
        canonical_bits(point.z),
    );
    if let Some(index) = table.get(&key) {
        return *index;
    }
    let index = brep.vertices.len();
    brep.vertices.push(Vertex { point, tolerance });
    table.insert(key, index);
    index
}

fn canonical_bits(value: f64) -> u64 {
    if value == 0.0 {
        0.0_f64.to_bits()
    } else {
        value.to_bits()
    }
}

fn section_bounds_json(brep: &Brep) -> Value {
    let bounds = brep_bounds(brep);
    let (min, max) = if bounds.is_empty() {
        ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    } else {
        (bounds.min.to_array(), bounds.max.to_array())
    };
    json!({ "min": min, "max": max })
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    use crate::model::Session;

    fn call(session: &mut Session, request: &str) -> Value {
        let request: Value = serde_json::from_str(request).expect("测试请求必须是合法 JSON");
        session.handle(&request)
    }

    fn code(value: &Value) -> &str {
        value
            .get("code")
            .and_then(Value::as_str)
            .unwrap_or_else(|| panic!("响应没有 code：{value}"))
    }

    fn number(value: &Value, name: &str) -> f64 {
        value
            .get(name)
            .and_then(Value::as_f64)
            .unwrap_or_else(|| panic!("字段 {name} 不是数值：{value}"))
    }

    fn array3(value: &Value) -> [f64; 3] {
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

    fn create_box(session: &mut Session, id: &str, center: [f64; 3]) {
        let response = call(
            session,
            &format!(
                r#"{{"op":"create","id":"{id}","kind":"box","params":{{"center":{},"size":[1,1,1]}}}}"#,
                serde_json::to_string(&center).unwrap()
            ),
        );
        assert_eq!(response["ok"], Value::Bool(true), "造盒失败：{response}");
    }

    /// 点到盒子**表面**的距离（盒内取最近面，盒外取到实体的距离）。
    fn box_surface_distance(point: [f64; 3], center: [f64; 3]) -> f64 {
        let half = 0.5;
        let signed: [f64; 3] = [
            (point[0] - center[0]).abs() - half,
            (point[1] - center[1]).abs() - half,
            (point[2] - center[2]).abs() - half,
        ];
        let outside = signed
            .iter()
            .map(|value| value.max(0.0))
            .map(|value| value * value)
            .sum::<f64>()
            .sqrt();
        if outside > 0.0 {
            return outside;
        }
        signed
            .iter()
            .map(|value| (-value).max(0.0))
            .fold(f64::INFINITY, f64::min)
            .max(0.0)
    }

    #[test]
    fn edge_only_brep_is_valid_in_kernel() {
        // 实测结论（本模块文档的依据）：只有 curves/edges/vertices 的 Brep
        // 通过 `Brep::validate`，没有「必须有面/壳」的规则。
        let report = SectionCurvesReport {
            curves: vec![geom_nurbs::intersect_types::IntersectionCurve {
                points: vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(1.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.0),
                ],
                closed: true,
                approximate: false,
                analytic: None,
                provenance: None,
            }],
            warnings: Vec::new(),
        };
        let brep = assemble_section_brep(&report, 1e-7);
        assert_eq!(brep.counts().faces, 0);
        assert_eq!(brep.shells.len(), 0);
        assert_eq!(brep.counts().edges, 1);
        assert_eq!(brep.counts().curves, 1);
        assert_eq!(brep.counts().vertices, 1, "闭环首末共享一个顶点");
        assert!(
            brep.validate().is_ok(),
            "边-only Brep 必须通过 validate：{:?}",
            brep.validate()
        );

        // 空结果同样是合法 Brep（不相交的 section 走这里）。
        let empty = assemble_section_brep(
            &SectionCurvesReport {
                curves: Vec::new(),
                warnings: Vec::new(),
            },
            1e-7,
        );
        assert!(empty.validate().is_ok());
        assert_eq!(empty.counts().surfaces, 0);
    }

    #[test]
    fn section_curves_offset_boxes_closed_loop_on_both_surfaces() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        create_box(&mut session, "body-2", [0.5, 0.5, 0.5]);
        let response = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-1","b":"body-2"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(true), "{response}");
        assert_eq!(response["op"], "brep.section_curves");
        let curves = response["curves"].as_array().expect("curves 必须是数组");
        assert_eq!(curves.len(), 1, "两个偏心单位盒应给 1 条闭环：{response}");
        let curve = &curves[0];
        assert_eq!(curve["closed"], Value::Bool(true), "{curve}");
        assert_eq!(curve["approximate"], Value::Bool(false), "{curve}");
        // provenance 是 [第一实体面下标, 第二实体面下标] 或 null。
        assert!(
            curve["provenance"].is_null() || curve["provenance"].as_array().is_some(),
            "provenance 必须是 [a,b] 或 null：{curve}"
        );
        let points = curve["points"].as_array().expect("points 必须是数组");
        assert_eq!(points.len(), 6, "闭环六边形应有 6 个点：{curve}");
        let mut coincident = 0;
        for point in points {
            let point = array3(point);
            for center in [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]] {
                let distance = box_surface_distance(point, center);
                assert!(
                    distance <= 1e-9,
                    "点 {point:?} 到盒 {center:?} 表面距离 {distance} 超过 1e-9"
                );
            }
            assert!(point.iter().all(|value| value.is_finite()));
        }
        // 六边形相邻顶点互不重合（闭环不重复首点）。
        for index in 0..points.len() {
            let current = array3(&points[index]);
            let next = array3(&points[(index + 1) % points.len()]);
            let distance = ((current[0] - next[0]).powi(2)
                + (current[1] - next[1]).powi(2)
                + (current[2] - next[2]).powi(2))
            .sqrt();
            if distance <= 1e-12 {
                coincident += 1;
            }
        }
        assert_eq!(coincident, 0, "闭环点列不能重复首点或有重复顶点");
    }

    #[test]
    fn section_curves_disjoint_boxes_are_empty_without_warnings() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        create_box(&mut session, "body-2", [5.0, 0.0, 0.0]);
        let response = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-1","b":"body-2"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(true), "{response}");
        assert_eq!(
            response["curves"],
            serde_json::json!([]),
            "不相交应给空曲线表：{response}"
        );
        assert_eq!(
            response["warnings"],
            serde_json::json!([]),
            "不相交不应有 warnings：{response}"
        );
    }

    #[test]
    fn section_curves_open_body_reports_kernel_code() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        create_box(&mut session, "body-2", [0.5, 0.5, 0.5]);
        // 公开 op 造不出开壳实体（create/boolean/transform 都给封闭体），这里
        // 在会话内直接删一张面，让该面的边使用次数 != 2 —— 就是内核
        // `check_input_solid` 判定的「开壳/非流形输入」。
        session
            .bodies
            .get_mut("body-1")
            .expect("body-1 应存在")
            .faces
            .pop();
        let response = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-1","b":"body-2"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(false), "{response}");
        assert_eq!(code(&response), "operation-failed", "{response}");
        let message = response["message"].as_str().unwrap_or_default();
        assert!(
            message.contains("section.curves-open"),
            "message 必须带内核错误码 section.curves-open：{message}"
        );
    }

    #[test]
    fn section_curves_error_matrix() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        let missing = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-9","b":"body-1"}"#,
        );
        assert_eq!(code(&missing), "body-not-found", "{missing}");
        let missing_b = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-1","b":"body-9"}"#,
        );
        assert_eq!(code(&missing_b), "body-not-found", "{missing_b}");
        let no_a = call(&mut session, r#"{"op":"brep.section_curves","b":"body-1"}"#);
        assert_eq!(code(&no_a), "invalid-parameter", "{no_a}");
        let zero_tolerance = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-1","b":"body-1","tolerance":0}"#,
        );
        assert_eq!(
            code(&zero_tolerance),
            "invalid-parameter",
            "{zero_tolerance}"
        );
        let bad_numeric = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"body-1","b":"body-1","allowNumeric":"yes"}"#,
        );
        assert_eq!(code(&bad_numeric), "invalid-parameter", "{bad_numeric}");
    }

    #[test]
    fn section_assembles_edge_only_brep_with_zero_area() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        create_box(&mut session, "body-2", [0.5, 0.5, 0.5]);
        let response = call(
            &mut session,
            r#"{"op":"brep.section","a":"body-1","b":"body-2"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(true), "{response}");
        assert_eq!(response["op"], "brep.section");
        assert_eq!(response["id"], "brep-1");
        assert_eq!(response["kind"], "section");
        assert_eq!(number(&response, "area"), 0.0, "边-only 面积恒 0");
        assert_eq!(number(&response, "faceCount"), 0.0);
        assert_eq!(number(&response, "curveCount"), 1.0);
        assert_eq!(number(&response, "edgeCount"), 1.0);
        assert_eq!(response["valid"], Value::Bool(true), "{response}");
        // bounds 是交线（单位盒对角偏移的交线落在 [0,0.5]³ 的棱上）。
        let bounds = &response["bounds"];
        assert!(bounds["min"].is_array() && bounds["max"].is_array());
        // 结果进独立 brep-N 表：status.breps 计数 + capture 可读回。
        assert_eq!(call(&mut session, r#"{"op":"status"}"#)["breps"], 1);
        let captured = call(&mut session, r#"{"op":"brep.capture","id":"brep-1"}"#);
        assert_eq!(captured["ok"], Value::Bool(true), "{captured}");
        assert_eq!(number(&captured, "faceCount"), 0.0);
    }

    #[test]
    fn section_disjoint_registers_empty_brep() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        create_box(&mut session, "body-2", [5.0, 0.0, 0.0]);
        let response = call(
            &mut session,
            r#"{"op":"brep.section","a":"body-1","b":"body-2"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(true), "{response}");
        assert_eq!(number(&response, "area"), 0.0);
        assert_eq!(number(&response, "faceCount"), 0.0);
        assert_eq!(number(&response, "edgeCount"), 0.0);
        assert_eq!(number(&response, "curveCount"), 0.0);
        assert_eq!(response["valid"], Value::Bool(true), "{response}");
        assert_eq!(
            response["bounds"]["min"],
            serde_json::json!([0.0, 0.0, 0.0])
        );
        assert_eq!(
            response["bounds"]["max"],
            serde_json::json!([0.0, 0.0, 0.0])
        );
    }

    #[test]
    fn self_intersect_figure_eight_polyline_reports_one_point() {
        let mut session = Session::default();
        // 8 字形折线（蝴蝶结）：两条对角线在原点相交。
        let created = call(
            &mut session,
            r#"{"op":"curve.nurbs_create","spec":{"degree":1,"poles":[[-1,-1,0],[1,1,0],[1,-1,0],[-1,1,0],[-1,-1,0]],"knots":[0,0.25,0.5,0.75,1],"multiplicities":[2,1,1,1,2]}}"#,
        );
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        let response = call(
            &mut session,
            r#"{"op":"curve.self_intersect","id":"curve-1"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(true), "{response}");
        assert_eq!(response["op"], "curve.self_intersect");
        assert_eq!(response["curves"], serde_json::json!([]));
        let points = response["points"].as_array().expect("points 必须是数组");
        assert_eq!(points.len(), 1, "8 字形只有一个自交点：{response}");
        let point = &points[0];
        let parameter_a = number(point, "parameterA");
        let parameter_b = number(point, "parameterB");
        assert!(
            parameter_a < parameter_b,
            "参数必须 a < b：{parameter_a} < {parameter_b}"
        );
        assert_eq!(point["transverse"], Value::Bool(true), "{point}");
        let coordinates = array3(&point["point"]);
        for (axis, value) in coordinates.iter().enumerate() {
            assert!(
                value.abs() <= 1e-9,
                "自交点应在原点，第 {axis} 轴为 {value}"
            );
        }
        // 参数是 [0,1] 归一化（对角线中点：0.125 与 0.625）。
        assert!(
            (0.0..=1.0).contains(&parameter_a) && (0.0..=1.0).contains(&parameter_b),
            "参数必须落在 [0,1]：{parameter_a}, {parameter_b}"
        );
    }

    #[test]
    fn self_intersect_whole_circle_is_empty() {
        let mut session = Session::default();
        let created = call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"circle","center":[0,0,0],"normal":[0,0,1],"radius":2}}"#,
        );
        assert_eq!(created["ok"], Value::Bool(true), "{created}");
        let response = call(
            &mut session,
            r#"{"op":"curve.self_intersect","id":"curve-1"}"#,
        );
        assert_eq!(response["ok"], Value::Bool(true), "{response}");
        assert_eq!(
            response["points"],
            serde_json::json!([]),
            "整圆只有 0/1 接缝，不算自交：{response}"
        );
        assert_eq!(response["curves"], serde_json::json!([]));
    }

    #[test]
    fn self_intersect_error_matrix() {
        let mut session = Session::default();
        call(
            &mut session,
            r#"{"op":"curve.create","spec":{"kind":"circle","center":[0,0,0],"normal":[0,0,1],"radius":2}}"#,
        );
        let missing = call(
            &mut session,
            r#"{"op":"curve.self_intersect","id":"curve-9"}"#,
        );
        assert_eq!(code(&missing), "curve-not-found", "{missing}");
        for tolerance in ["0", "-1", "1e-400"] {
            let response = call(
                &mut session,
                &format!(
                    r#"{{"op":"curve.self_intersect","id":"curve-1","tolerance":{tolerance}}}"#
                ),
            );
            assert_eq!(
                code(&response),
                "invalid-parameter",
                "tolerance={tolerance} 应被拒绝：{response}"
            );
        }
    }

    #[test]
    fn section_ops_do_not_leak_unknown_or_brep_sources() {
        let mut session = Session::default();
        create_box(&mut session, "body-1", [0.0, 0.0, 0.0]);
        create_box(&mut session, "body-2", [0.5, 0.5, 0.5]);
        // brep-N 不是 body-N：§12 要求 a/b 必须是 body-N，按不存在处理。
        let sectioned = call(
            &mut session,
            r#"{"op":"brep.section","a":"body-1","b":"body-2"}"#,
        );
        assert_eq!(sectioned["ok"], Value::Bool(true), "{sectioned}");
        let wrong_namespace = call(
            &mut session,
            r#"{"op":"brep.section_curves","a":"brep-1","b":"body-2"}"#,
        );
        assert_eq!(
            code(&wrong_namespace),
            "body-not-found",
            "{wrong_namespace}"
        );
    }
}
