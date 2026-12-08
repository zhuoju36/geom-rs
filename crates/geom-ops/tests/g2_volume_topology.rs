//! G-2 另一半回归：**体积**入口（`solid_volume`）也依赖拓扑类校验。
//!
//! 改写前实测：同一个 `shell.orientation` 非法的 Brep，`solid_area` 已经被
//! G-2 正确拒绝（`area.topology`），而 `solid_volume` **仍然返回 `Ok(3.14159…)`**。
//! 质量属性的两个入口对非法输入的处置必须一致，所以这里固化四条：
//! ① 合法拉伸长方体：体积 24、面积 52；
//! ② 只翻端盖法向 + `face.reversed`（UV 环方向没跟着翻）→ 体积/面积都拒（`*.topology`）；
//! ③ 同一夹具的错误码分别是 `volume.topology` 与 `area.topology`，消息里带首条校验错误码；
//! ④ 忠实反向（法向 + reversed + trim 一起翻）仍是合法 Brep 且体积不变
//!    —— 保证 ② 拒绝的是**真非法**，不是把合法反向误杀。

use geom_core::brep::Brep;
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::{Point3, Surface, Vec3};

use geom_ops::{extrude_solid, solid_area, solid_volume};

fn box_brep() -> Brep {
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        closed: true,
        points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 3.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
        ],
    });
    extrude_solid(&profile, Vec3::new(0.0, 0.0, 2.0)).expect("拉伸长方体")
}

/// 找 z 法向的平面端盖（顶/底）。
fn cap_face(brep: &Brep) -> usize {
    brep.faces
        .iter()
        .position(|face| {
            matches!(
                &brep.surfaces[face.surface],
                Surface::Plane(plane) if plane.normal.cross(Vec3::Z).length() <= 1e-12
            )
        })
        .expect("长方体必须有平面端盖")
}

#[test]
fn legal_box_reports_volume_and_area() {
    let brep = box_brep();
    assert!(brep.validate().is_ok(), "拉伸长方体必须合法");
    let volume = solid_volume(&brep, 1e-9).expect("合法实体体积");
    let area = solid_area(&brep, 1e-9).expect("合法实体面积");
    assert!((volume - 24.0).abs() <= 1e-12, "体积实际 {volume}");
    assert!((area - 52.0).abs() <= 1e-12, "面积实际 {area}");
}

#[test]
fn inconsistent_shell_orientation_is_rejected_by_both_quality_entries() {
    let mut brep = box_brep();
    let cap = cap_face(&brep);
    // 只翻曲面法向并把面标记为 reversed，**不动** trim/环：R1 判 `shell.orientation`。
    let surface_index = brep.faces[cap].surface;
    let Surface::Plane(plane) = &mut brep.surfaces[surface_index] else {
        unreachable!("cap_face 只返回平面端盖");
    };
    plane.normal = -plane.normal;
    brep.faces[cap].reversed = true;

    let validation = brep.validate().expect_err("该夹具必须被判为拓扑非法");
    assert_eq!(
        validation.as_slice()[0].code,
        "shell.orientation",
        "非法原因应是壳定向不一致"
    );

    let volume_error = solid_volume(&brep, 1e-9).expect_err("体积必须拒绝非法拓扑");
    assert_eq!(volume_error.code, "volume.topology");
    assert!(
        volume_error.message.contains("shell.orientation"),
        "消息里要带首条校验错误码，实际：{}",
        volume_error.message
    );

    let area_error = solid_area(&brep, 1e-9).expect_err("面积必须拒绝非法拓扑");
    assert_eq!(area_error.code, "area.topology");
    assert!(
        area_error.message.contains("shell.orientation"),
        "消息里要带首条校验错误码，实际：{}",
        area_error.message
    );
}

#[test]
fn faithful_face_reversal_stays_legal_and_keeps_volume() {
    let mut brep = box_brep();
    let cap = cap_face(&brep);
    let surface_index = brep.faces[cap].surface;
    let Surface::Plane(plane) = &mut brep.surfaces[surface_index] else {
        unreachable!("cap_face 只返回平面端盖");
    };
    plane.normal = -plane.normal;
    brep.faces[cap].reversed = !brep.faces[cap].reversed;
    for loop_index in brep.faces[cap].loops.clone() {
        brep.loops[loop_index].trims.reverse();
        for trim_index in brep.loops[loop_index].trims.clone() {
            brep.trims[trim_index].reversed = !brep.trims[trim_index].reversed;
        }
    }

    assert!(
        brep.validate().is_ok(),
        "忠实反向之后仍应合法：{:?}",
        brep.validate().err()
    );
    let volume = solid_volume(&brep, 1e-9).expect("忠实反向之后体积");
    assert!((volume - 24.0).abs() <= 1e-12, "体积实际 {volume}");
    let area = solid_area(&brep, 1e-9).expect("忠实反向之后面积");
    assert!((area - 52.0).abs() <= 1e-12, "面积实际 {area}");
}
