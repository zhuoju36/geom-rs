//! G-2 回归：面积入口（`solid_area` / `face_area`）依赖拓扑类校验。
//!
//! 六条必须同时成立（改写前实测 `solid_area` 在 ⑤⑥ 上仍返回 52.0）：
//! ① faces-only 旧行（无 edges/shells）仍可算面积；
//! ② 接缝环退化面走 `analytic_seam_area` 兜底仍可算面积；
//! ③ flags 不自洽（`flags.closed=false` 而 shell `closed=true`）仍可算面积；
//! ④ 开放壳 fixture 仍可算面积；
//! ⑤ 正常盒移除 `loops[0]` 一条 trim → 拒绝；
//! ⑥ `trims[0].curve_3d = Some(9999)` → 拒绝。

use std::f64::consts::TAU;
use std::fs;
use std::path::PathBuf;

use geom_core::brep::{
    Brep, Edge, Face, FaceAttributes, Loop, LoopKind, NaturalDomain, Shell, Trim, Vertex,
};
use geom_core::curve::{Curve, LineCurve, PolylineCurve};
use geom_core::surface::{CylinderSurface, PlaneSurface};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::{extrude_solid, face_area, solid_area};

/* ───────────────────────── 构造工具 ───────────────────────── */

fn point(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// xy 平面里的闭合矩形 profile（逆时针）。
fn rect_xy(width: f64, height: f64) -> Curve {
    Curve::Polyline(PolylineCurve {
        reversed: false,
        points: vec![
            point(0.0, 0.0, 0.0),
            point(width, 0.0, 0.0),
            point(width, height, 0.0),
            point(0.0, height, 0.0),
        ],
        closed: true,
    })
}

/// 2×3×4 盒：表面积 2·(2·3 + 2·4 + 3·4) = 52。
fn box_brep() -> Brep {
    let brep = extrude_solid(&rect_xy(2.0, 3.0), Vec3::new(0.0, 0.0, 4.0)).expect("盒");
    assert!((solid_area(&brep, 1e-9).unwrap() - 52.0).abs() < 1e-9);
    brep
}

/// 圆柱侧面的「接缝环」面：整块参数矩形只用一条 u 接缝线表示，UV 环面积为 0，
/// 只能由自然域解析矩形兜底（`analytic_seam_area`）。
///
/// `flags_closed` 用来覆盖「flags 不自洽但几何可算」的手建 fixture。
fn cylinder_seam_brep(radius: f64, height: f64, flags_closed: bool) -> Brep {
    let mut brep = Brep::new(1e-9);
    brep.surfaces.push(Surface::Cylinder(CylinderSurface {
        origin: Point3::ORIGIN,
        axis: Vec3::Z,
        x_axis: Vec3::X,
        radius,
    }));
    // 接缝 pcurve：u = 0 → 2π（v = 0 的直线）。没有 3D 曲线/edge，也没有
    // start/end，因此环闭合检查无法评估（与既有 `analytic_quality` fixture 一致）。
    brep.curves.push(Curve::Line(LineCurve {
        reversed: false,
        start: point(0.0, 0.0, 0.0),
        end: point(TAU, 0.0, 0.0),
    }));
    brep.trims.push(Trim {
        curve_2d: Some(0),
        curve_3d: None,
        edge: None,
        reversed: false,
        tolerance: 1e-9,
        start: None,
        end: None,
    });
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0],
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    brep.ensure_face_attributes();
    brep.face_attributes[0] = FaceAttributes {
        natural_domain: Some(NaturalDomain::new([0.0, TAU], [0.0, height])),
        trim_history: None,
    };
    brep.shells.push(Shell {
        faces: vec![0],
        closed: true,
    });
    brep.flags.closed = flags_closed;
    brep.flags.solid = flags_closed;
    brep.flags.topology_complete = true;
    brep
}

/// 开放壳 fixture：单位正方形单面 + 完整 edges/vertices + 1 个 open shell。
///
/// 对应 geom-core 测试里的 `square_brep_with_topology()`：闭合的 UV 环、
/// `topologyComplete=true`，但壳是开放的（每条边只被 1 条 trim 使用）。
fn open_shell_square_brep() -> Brep {
    let corners = [
        point(0.0, 0.0, 0.0),
        point(1.0, 0.0, 0.0),
        point(1.0, 1.0, 0.0),
        point(0.0, 1.0, 0.0),
    ];
    let mut brep = Brep::new(1e-6);
    brep.surfaces.push(Surface::Plane(PlaneSurface {
        origin: Point3::ORIGIN,
        normal: Vec3::Z,
        x_axis: Vec3::X,
    }));
    for corner in corners {
        brep.vertices.push(Vertex {
            point: corner,
            tolerance: 1e-6,
        });
    }
    for (index, corner) in corners.iter().enumerate() {
        let next = corners[(index + 1) % 4];
        // 3D 边曲线。
        let curve_3d = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: *corner,
            end: next,
        }));
        // 2D pcurve（与 3D 同坐标，便于平面解析快路）。
        let curve_2d = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: point(corner.x, corner.y, 0.0),
            end: point(next.x, next.y, 0.0),
        }));
        brep.edges.push(Edge {
            curve: curve_3d,
            vertex_start: Some(index),
            vertex_end: Some((index + 1) % 4),
            tolerance: 1e-6,
            domain: Some([0.0, 1.0]),
        });
        brep.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(curve_3d),
            edge: Some(index),
            reversed: false,
            tolerance: 1e-6,
            start: None,
            end: None,
        });
    }
    brep.loops.push(Loop {
        kind: LoopKind::Outer,
        trims: vec![0, 1, 2, 3],
    });
    brep.faces.push(Face {
        surface: 0,
        loops: vec![0],
        reversed: false,
    });
    brep.shells.push(Shell {
        faces: vec![0],
        closed: false,
    });
    brep.flags.closed = false;
    brep.flags.solid = false;
    brep.flags.topology_complete = true;
    brep
}

fn faces_only_fixture() -> Brep {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/brep-230927-951-AJN-SD-3D-ENV-faces-only.json");
    let text = fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("读不到 fixture {}: {error}", path.display()));
    geom_core::io::three_dm::import_line(text.trim())
        .expect("faces-only 旧行应能解析")
        .brep
}

/* ───────────────────────── ①-④ 继续通过 ───────────────────────── */

#[test]
fn faces_only_legacy_row_still_computes_area() {
    let brep = faces_only_fixture();
    assert!(!brep.flags.topology_complete);
    assert!(brep.edges.is_empty() && brep.shells.is_empty());
    let area = solid_area(&brep, 1e-9).expect("faces-only 旧行必须仍能算面积");
    assert!(area.is_finite() && area > 0.0, "area = {area}");
    assert!((area - 125.4893146836361).abs() < 1e-6, "area = {area}");
}

#[test]
fn seam_loop_degenerate_face_still_uses_analytic_fallback() {
    let brep = cylinder_seam_brep(1.0, 2.0, true);
    // 该面 UV 环面积必为 0，全靠 natural domain 矩形兜底：2πR·h。
    let area = solid_area(&brep, 1e-9).expect("接缝环退化面必须走兜底");
    assert!((area - TAU * 2.0).abs() < 1e-9, "area = {area}");
}

#[test]
fn inconsistent_flags_fixture_still_computes_area() {
    let brep = cylinder_seam_brep(1.0, 2.0, false);
    assert!(!brep.flags.closed && brep.shells[0].closed);
    // 拓扑类校验不看 flags/shells，面积仍可用（这是本次改动的核心张力）。
    let area = solid_area(&brep, 1e-9).expect("flags 不自洽的手建 fixture 必须仍能算面积");
    assert!((area - TAU * 2.0).abs() < 1e-9, "area = {area}");
}

#[test]
fn open_shell_fixture_still_computes_area() {
    let brep = open_shell_square_brep();
    let area = solid_area(&brep, 1e-9).expect("开放壳 fixture 必须仍能算面积");
    assert!((area - 1.0).abs() < 1e-9, "area = {area}");
    assert!((face_area(&brep, 0, 1e-9).unwrap() - 1.0).abs() < 1e-9);
}

/* ───────────────────────── ⑤-⑥ 必须被拒 ───────────────────────── */

#[test]
fn box_with_removed_trim_is_rejected() {
    // 覆盖 loops[0] 上删掉任意一条 trim。注意其中两条被删后端点仍首尾相接
    // （闭合 profile 的接缝），`loop.not-closed` 抓不到，只能靠闭合壳的边使用
    // 次数（R1 关联不变量）拒绝——两条路径都必须返回 Err。
    let trim_count = box_brep().loops[0].trims.len();
    for position in 0..trim_count {
        let mut brep = box_brep();
        brep.loops[0].trims.remove(position);
        let error = match solid_area(&brep, 1e-9) {
            Ok(area) => panic!("loops[0] 移除 trims[{position}] 后面积必须被拒，实际 Ok({area})"),
            Err(error) => error,
        };
        assert!(
            error.code == "area.topology"
                || error.code == "loop.not-closed"
                || error.code.contains("loop")
                || error.code.contains("trim")
                || error.code.contains("edge"),
            "错误码应体现拓扑问题（位置 {position}）：{}: {}",
            error.code,
            error.message
        );
    }

    // 环被删空：同样拒绝（直接算面积时先报 loop.degenerate / loop.empty）。
    let mut brep = box_brep();
    brep.loops[0].trims.clear();
    let error = solid_area(&brep, 1e-9).unwrap_err();
    assert!(
        error.code == "area.topology" || error.code.starts_with("loop."),
        "错误码应体现拓扑问题：{}: {}",
        error.code,
        error.message
    );
}

#[test]
fn box_with_out_of_range_trim_curve_is_rejected() {
    let mut brep = box_brep();
    brep.trims[0].curve_3d = Some(9999);
    let error = solid_area(&brep, 1e-9).expect_err("curve_3d 越界后面积必须被拒");
    assert!(
        error.code == "area.topology"
            || error.code == "trim.curve3d"
            || error.code.contains("index")
            || error.code.contains("trim"),
        "错误码应体现拓扑问题：{}: {}",
        error.code,
        error.message
    );
    // 面入口同样拒绝（该 trim 属于 face 0）。
    let error = face_area(&brep, 0, 1e-9).expect_err("curve_3d 越界的面面积必须被拒");
    assert!(
        error.code == "area.topology"
            || error.code.contains("trim")
            || error.code.contains("index"),
        "错误码应体现拓扑问题：{}: {}",
        error.code,
        error.message
    );
}
