#!/usr/bin/env python3
"""生成 `tests/corpus/cases/**` 的解析参考算例（独立实现，不使用 geom-rs）。

- 参考值只用解析公式、mpmath 高精度积分或成熟库（OCCT/OpenNURBS）预先算出；
- 几何 spec 与 runner 的 JSON 约定一致（见 tests/corpus/README.md）；
- 重跑：`python3 tests/corpus/runners/gen_cases.py`（覆盖解析算例；OCCT 参考
  由 gen-occt-references.mjs 单独填充）。
"""
import json
import math
import os
import sys

import mpmath as mp

mp.mp.dps = 40

HERE = os.path.dirname(os.path.abspath(__file__))
CORPUS = os.path.dirname(HERE)
CASES = os.path.join(CORPUS, "cases")

FEATURES = {}


def case(feature, cid, op, params, values, rel=1e-9, absolute=0.0,
         kind="analytic", tags=("fast",), notes=""):
    key = (feature, cid)
    if key in FEATURES:
        raise SystemExit(f"duplicate case {feature}/{cid}")
    FEATURES[key] = {
        "schema": "geom-corpus/v1",
        "id": f"{feature}.{cid}",
        "feature": feature,
        "op": op,
        "params": params,
        "reference": {"kind": kind, "values": values},
        "tolerance": {"relative": rel, "absolute": absolute},
        "tags": list(tags),
        "notes": notes,
        "repro": f"cargo run -p geom-adv --example corpus_runner -- --case {feature}.{cid}",
    }


# 这些算例只在 full 跑（单例数秒，避免拖慢 CI fast 子集）。
SLOW_IDS = {
    "sew_cap.cap_extruded_cylinder_01",
    "tessellation.torus_01",
    "tessellation.sphere_01",
    "sweep.sweep1_nurbs_rail_01",
    "sweep.sweep1_circle_closed_rail_01",
    "sweep.rail_revolve_quarter_01",
    "sweep.rail_revolve_radial_scale_01",
    "boolean.sphere_box_union_01",
    "boolean.sphere_box_intersection_01",
    "pipe.stadium_rail_01",
}


def write_all():
    # 先清掉旧生成物，避免重命名/删除算例后残留过期 JSON。
    if os.path.isdir(CASES):
        for root, dirs, files in os.walk(CASES):
            # `_manual/` 是手写算例目录，生成器不清理。
            dirs[:] = [name for name in dirs if not name.startswith("_")]
            for name in files:
                if name.endswith(".json"):
                    os.remove(os.path.join(root, name))
    for value in FEATURES.values():
        if value["id"] in SLOW_IDS and "fast" in value["tags"]:
            value["tags"].remove("fast")
    for feature in sorted({feature for feature, _ in FEATURES}):
        directory = os.path.join(CASES, feature)
        os.makedirs(directory, exist_ok=True)
        for (case_feature, cid), value in sorted(FEATURES.items()):
            if case_feature != feature:
                continue
            path = os.path.join(directory, f"{cid}.json")
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(value, handle, ensure_ascii=False, indent=1)
                handle.write("\n")
    print(f"wrote {len(FEATURES)} cases under {CASES}")


# ─────────────────────────── 几何 spec ───────────────────────────

def p(x, y, z=0.0):
    return [x, y, z]


def line(start, end):
    return {"kind": "line", "start": start, "end": end}


def arc(center, radius, normal, x_axis, start_angle, end_angle):
    return {
        "kind": "arc", "center": center, "radius": radius, "normal": normal,
        "x_axis": x_axis, "start_angle": start_angle, "end_angle": end_angle,
    }


def ellipse(center, normal, x_axis, major, minor, start_angle, end_angle):
    return {
        "kind": "ellipse", "center": center, "normal": normal, "x_axis": x_axis,
        "major_radius": major, "minor_radius": minor,
        "start_angle": start_angle, "end_angle": end_angle,
    }


def polyline(points, closed=False):
    return {"kind": "polyline", "points": points, "closed": closed}


def nurbs_curve(degree, knots, points, weights=None, rational=False,
                closed=False, periodic=False):
    spec = {"kind": "nurbs", "degree": degree, "knots": knots,
            "control_points": points, "rational": rational,
            "closed": closed, "periodic": periodic}
    if weights is not None:
        spec["weights"] = weights
    return spec


def polycurve(segments):
    return {"kind": "polycurve", "segments": segments}


def plane(origin, normal, x_axis):
    return {"kind": "plane", "origin": origin, "normal": normal, "x_axis": x_axis}


def cylinder(origin, axis, x_axis, radius):
    return {"kind": "cylinder", "origin": origin, "axis": axis,
            "x_axis": x_axis, "radius": radius}


def sphere(center, radius):
    return {"kind": "sphere", "center": center, "radius": radius}


def torus(center, axis, x_axis, major, minor):
    return {"kind": "torus", "center": center, "axis": axis, "x_axis": x_axis,
            "major_radius": major, "minor_radius": minor}


def nurbs_surface(degree_u, degree_v, knots_u, knots_v, points,
                  weights=None, rational=False):
    spec = {"kind": "nurbs", "degree_u": degree_u, "degree_v": degree_v,
            "knots_u": knots_u, "knots_v": knots_v,
            "control_points": points, "rational": rational}
    if weights is not None:
        spec["weights"] = weights
    return spec


# 与 geom-rs 测试同口径的有理整圆（4 段二次，9 控制点）。
def rational_circle(radius, z=0.0):
    w = math.cos(math.pi / 4)
    points = [
        p(radius, 0, z), p(radius, radius, z), p(0, radius, z),
        p(-radius, radius, z), p(-radius, 0, z), p(-radius, -radius, z),
        p(0, -radius, z), p(radius, -radius, z), p(radius, 0, z),
    ]
    knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4]
    weights = [1, w, 1, w, 1, w, 1, w, 1]
    return nurbs_curve(2, knots, points, weights, rational=True,
                       closed=True, periodic=True)


def bezier_quadratic(p0, p1, p2):
    return nurbs_curve(2, [0, 0, 0, 1, 1, 1], [p0, p1, p2])


# ─────────────────────────── F1 NURBS 曲线 ───────────────────────────

def gen_nurbs_curve():
    f = "nurbs_curve"
    case(f, "line_eval_01", "curve_eval",
         {"curve": line(p(1, 2, 3), p(4, 6, 3)), "t": 0.25},
         {"point": p(1.75, 3.0, 3.0)}, rel=1e-12,
         notes="直线参数 1/4 处解析点。")

    case(f, "bezier_eval_01", "curve_eval",
         {"curve": bezier_quadratic(p(0, 0, 0), p(1, 2, 0), p(2, 0, 0)), "t": 0.3},
         {"point": p(0.6, 0.84, 0.0)}, rel=1e-12,
         notes="二次 Bezier B(t) 解析式。")

    # 有理整圆：测试同款 4 段二次圆，参数 t 到角度的解析映射。
    radius = 2.0
    w = math.cos(math.pi / 4)
    t = 1.5
    span = int(math.floor(t))
    tau = t - span
    x = (1 - tau) ** 2 + 2 * w * tau * (1 - tau)
    y = 2 * w * tau * (1 - tau) + tau ** 2
    d = (1 - tau) ** 2 + 2 * w * tau * (1 - tau) + tau ** 2
    theta = span * math.pi / 2 + 2 * math.atan2(y, d + x)
    case(f, "rational_circle_eval_01", "curve_eval",
         {"curve": rational_circle(radius), "t": t},
         {"point": p(radius * math.cos(theta), radius * math.sin(theta), 0.0)},
         rel=1e-11,
         notes="有理二次整圆参数→角度解析映射（与 geom-rs 测试独立实现）。")

    case(f, "line_derivatives_01", "curve_derivatives",
         {"curve": line(p(1, 2, 3), p(4, 6, 3)), "t": 0.5, "order": 2},
         {"d1": p(3.0, 4.0, 0.0), "d2": p(0.0, 0.0, 0.0)}, rel=1e-12,
         notes="直线一二阶导数。")

    t = 0.3
    d1 = p(2 * (1 - t) * 1 + 2 * t * 1, 2 * (1 - t) * 2 + 2 * t * (-2), 0.0)
    d2 = p(0.0, 2 * (0 - 2 * 2 + 0), 0.0)  # 2(P2 - 2P1 + P0)
    case(f, "bezier_derivatives_01", "curve_derivatives",
         {"curve": bezier_quadratic(p(0, 0, 0), p(1, 2, 0), p(2, 0, 0)),
          "t": t, "order": 2},
         {"d1": d1, "d2": d2}, rel=1e-12,
         notes="二次 Bezier 一二阶导数解析式。")

    case(f, "line_arc_length_01", "curve_arc_length",
         {"curve": line(p(1, 2, 3), p(4, 6, 3))},
         {"length": 5.0}, rel=1e-12,
         notes="3-4-5 直线长度。")

    case(f, "rational_circle_arc_length_01", "curve_arc_length",
         {"curve": rational_circle(2.0)},
         {"length": 4 * math.pi}, rel=1e-11,
         notes="有理整圆周长 2πr（r=2）。")

    quarter = mp.quad(lambda th: mp.sqrt(4 * mp.cos(th) ** 2 + mp.sin(th) ** 2),
                      [0, mp.pi / 2])
    case(f, "ellipse_arc_length_01", "curve_arc_length",
         {"curve": ellipse(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0, 1.0,
                           0.0, math.pi / 2)},
         {"length": float(quarter)}, rel=1e-10,
         notes="半轴 2/1 四分之一椭圆弧长，mpmath 40 位自适应积分。")

    case(f, "ellipse_closest_01", "curve_closest",
         {"curve": ellipse(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0, 1.0,
                           0.0, 2 * math.pi),
          "point": p(5, 0, 0)},
         {"parameter": 0.0, "distance": 3.0, "point": p(2, 0, 0)},
         rel=1e-10,
         notes="长轴端点最近点解析（距离 5-2）。")

    poly = polycurve([
        line(p(0, 0, 0), p(1, 0, 0)),
        arc(p(1, 0, 0), 1.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2),
    ])
    case(f, "polycurve_eval_01", "curve_eval",
         {"curve": poly, "t": 1 + math.pi / 4},
         {"point": p(1 + math.cos(math.pi / 4), math.sin(math.pi / 4), 0.0)},
         rel=1e-11,
         notes="直线+圆弧复合曲线，全局参数=1+π/4 落在圆弧中点。")

    case(f, "polycurve_arc_length_01", "curve_arc_length",
         {"curve": poly},
         {"length": 1 + math.pi / 2}, rel=1e-11,
         notes="复合曲线长度 = 直线 1 + 四分之一圆弧 π/2。")

    case(f, "polycurve_closest_01", "curve_closest",
         {"curve": poly, "point": p(0.5, -1, 0)},
         {"parameter": 0.5, "distance": 1.0, "point": p(0.5, 0, 0)},
         rel=1e-10,
         notes="目标点在直线段正下方，最近点参数 0.5。")

    case(f, "typed_line_01", "curve_typed",
         {"curve": line(p(0, 0, 0), p(1, 0, 0))},
         {"typed_kind": "line"}, rel=0.0,
         notes="直线 NURBS 精确识别回 typed line。")

    case(f, "typed_free_nurbs_01", "curve_typed",
         {"curve": nurbs_curve(3, [0, 0, 0, 0, 1, 1, 1, 1],
                               [p(0, 0, 0), p(1, 2, 0), p(2, 2, 0), p(3, 0, 0)])},
         {"typed_kind": "none"}, rel=0.0,
         notes="自由三次 NURBS 不硬转类型（typed_from_nurbs 返回 None）。")


# ─────────────────────────── F2 NURBS 曲面 ───────────────────────────

def bilinear_surface():
    return nurbs_surface(1, 1, [0, 0, 1, 1], [0, 0, 1, 1],
                         [[p(0, 0, 0), p(0, 1, 0)], [p(1, 0, 0), p(1, 1, 0)]])


def gen_nurbs_surface():
    f = "nurbs_surface"
    case(f, "plane_eval_01", "surface_eval",
         {"surface": plane(p(1, 2, 3), p(0, 0, 1), p(1, 0, 0)), "u": 2.0, "v": 3.0},
         {"point": p(3, 5, 3)}, rel=1e-12,
         notes="平面 origin+u·x+v·y。")

    case(f, "cylinder_eval_01", "surface_eval",
         {"surface": cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0),
          "u": math.pi / 2, "v": 5.0},
         {"point": p(0.0, 2.0, 5.0)}, rel=1e-12,
         notes="圆柱参数 (u=π/2, v=5) → (0, R, 5)。")

    case(f, "sphere_eval_01", "surface_eval",
         {"surface": sphere(p(1, 0, 0), 2.0), "u": math.pi / 2, "v": math.pi / 6},
         {"point": p(1.0, 2.0 * math.cos(math.pi / 6), 2.0 * math.sin(math.pi / 6))},
         rel=1e-12,
         notes="球参数 (u,v) 的解析点。")

    case(f, "torus_eval_01", "surface_eval",
         {"surface": torus(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 3.0, 1.0),
          "u": math.pi / 2, "v": 0.0},
         {"point": p(0.0, 4.0, 0.0)}, rel=1e-12,
         notes="环面 (u=π/2, v=0) 的点。")

    case(f, "bilinear_nurbs_eval_01", "surface_eval",
         {"surface": bilinear_surface(), "u": 0.25, "v": 0.5},
         {"point": p(0.25, 0.5, 0.0)}, rel=1e-12,
         notes="双线性 NURBS 面 = 单位正方形。")

    case(f, "bilinear_nurbs_partials_01", "surface_partials",
         {"surface": bilinear_surface(), "u": 0.25, "v": 0.5},
         {"point": p(0.25, 0.5, 0.0), "du": p(1, 0, 0), "dv": p(0, 1, 0),
          "normal": p(0, 0, 1)}, rel=1e-12,
         notes="双线性面偏导与法向。")

    case(f, "cylinder_partials_01", "surface_partials",
         {"surface": cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0),
          "u": math.pi / 2, "v": 5.0},
         {"point": p(0, 2, 5), "du": p(-2, 0, 0), "dv": p(0, 0, 1),
          "normal": p(0, 1, 0)}, rel=1e-12,
         notes="圆柱 (u,v) 偏导：dθ 方向 -R·x、dv 方向轴。")

    case(f, "sphere_normal_01", "surface_normal",
         {"surface": sphere(p(0, 0, 0), 2.0), "u": 0.0, "v": 0.0},
         {"normal": p(1, 0, 0)}, rel=1e-12,
         notes="球面赤道点的外法向 = 径向。")

    case(f, "plane_area_01", "surface_area",
         {"surface": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0)),
          "u_range": [0.0, 2.0], "v_range": [0.0, 3.0]},
         {"area": 6.0}, rel=1e-11,
         notes="平面矩形面积 2×3。")

    case(f, "cylinder_area_01", "surface_area",
         {"surface": cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0),
          "u_range": [0.0, 2 * math.pi], "v_range": [0.0, 4.0]},
         {"area": 2 * math.pi * 2 * 4}, rel=1e-9,
         notes="圆柱侧面 2πRh。")

    case(f, "sphere_area_01", "surface_area",
         {"surface": sphere(p(0, 0, 0), 2.0),
          "u_range": [0.0, 2 * math.pi], "v_range": [-math.pi / 2, math.pi / 2]},
         {"area": 4 * math.pi * 2 ** 2}, rel=1e-9,
         notes="球面面积 4πR²。")

    case(f, "torus_area_01", "surface_area",
         {"surface": torus(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 3.0, 1.0),
          "u_range": [0.0, 2 * math.pi], "v_range": [0.0, 2 * math.pi]},
         {"area": 4 * math.pi ** 2 * 3.0 * 1.0}, rel=1e-9,
         notes="环面面积 4π²Rr。")

    case(f, "bilinear_nurbs_area_01", "surface_area",
         {"surface": bilinear_surface(), "u_range": [0, 1], "v_range": [0, 1]},
         {"area": 1.0}, rel=1e-11,
         notes="单位双线性面面积 1。")

    case(f, "sphere_domain_01", "surface_domain",
         {"surface": sphere(p(0, 0, 0), 2.0)},
         {"u0": 0.0, "u1": 2 * math.pi,
          "v0": -math.pi / 2, "v1": math.pi / 2,
          "periodic_u": True, "periodic_v": False,
          "domain_is_natural": True},
         rel=1e-12,
         notes="球自然域 [0,2π]×[-π/2,π/2]，u 周期。")

    case(f, "cylinder_domain_01", "surface_domain",
         {"surface": cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 1.5)},
         {"periodic_u": True, "periodic_v": False, "domain_is_natural": True},
         rel=1e-12,
         notes="圆柱 v 方向无界（不比较数值域），u 周期、自然域。")

    case(f, "nurbs_domain_01", "surface_domain",
         {"surface": nurbs_surface(1, 1, [2, 2, 5, 5], [0, 0, 1, 1],
                                   [[p(0, 0, 0), p(0, 1, 0)], [p(1, 0, 0), p(1, 1, 0)]])},
         {"u0": 2.0, "u1": 5.0, "v0": 0.0, "v1": 1.0,
          "periodic_u": False, "periodic_v": False,
          "domain_is_natural": False},
         rel=1e-12,
         notes="NURBS 结点域 [U[p], U[n+1]]=[2,5] 不是规范自然域，非周期。")

    case(f, "plane_domain_01", "surface_domain",
         {"surface": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0))},
         {"periodic_u": False, "periodic_v": False, "domain_is_natural": True},
         rel=1e-12,
         notes="平面两个方向都无界；periodic=false（数值域不比较）。",
         tags=("fast", "domain"))


# ─────────────────────────── F3 曲线-曲面求交 ───────────────────────────

def gen_curve_surface():
    f = "curve_surface"
    plane_xy = plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0))

    case(f, "line_plane_transversal_01", "cs_intersection",
         {"curve": line(p(0, 0, -1), p(0, 0, 1)), "surface": plane_xy},
         {"hit_count": 1, "points": [p(0, 0, 0)], "residual": 0.0,
          "transverse_first": True, "warnings_nonempty": False},
         rel=1e-7, absolute=1e-9,
         notes="穿过 z=0 平面的竖直线，1 个横截交点。")

    case(f, "line_plane_parallel_01", "cs_intersection",
         {"curve": line(p(0, 0, 1), p(1, 0, 1)), "surface": plane_xy},
         {"hit_count": 0, "points": [], "warnings_nonempty": False},
         rel=1e-7, absolute=1e-9,
         notes="平行于平面的直线，无交点。")

    case(f, "line_plane_coincident_01", "cs_intersection",
         {"curve": line(p(0, 0, 0), p(1, 0, 0)), "surface": plane_xy},
         {"hit_count": 0, "warnings_nonempty": True},
         rel=1e-7, absolute=1e-9, kind="behavior",
         tags=("fast", "known-limitation"),
         notes="曲线整体落在曲面上：文档限制为“只枚举横截/相切点，重合不返回连续交线”，"
               "显式给 warning，不伪造交点。")

    cylinder_z = cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 1.0)
    case(f, "line_cylinder_two_hits_01", "cs_intersection",
         {"curve": line(p(-2, 0, 0), p(2, 0, 0)), "surface": cylinder_z},
         {"hit_count": 2, "points": [p(-1, 0, 0), p(1, 0, 0)],
          "transverse_first": True},
         rel=1e-6, absolute=1e-7,
         notes="沿 x 轴穿过圆柱的直线，两个横截交点。")

    case(f, "line_cylinder_no_hit_01", "cs_intersection",
         {"curve": line(p(2, 0, 0), p(2, 0, 2)), "surface": cylinder_z},
         {"hit_count": 0, "points": []},
         rel=1e-7, absolute=1e-9,
         notes="圆柱外侧的平行直线，无交点。")

    arc_circle = arc(p(0, 0, 0), 1.5, p(0, 0, 1), p(1, 0, 0), 0.0, 2 * math.pi)
    case(f, "arc_sphere_two_hits_01", "cs_intersection",
         {"curve": arc_circle, "surface": sphere(p(0.5, 0, 1), 2.0)},
         {"hit_count": 2, "points": [p(-0.5, math.sqrt(2), 0), p(-0.5, -math.sqrt(2), 0)],
          "all_converged": True},
         rel=1e-6, absolute=1e-7,
         notes="z=0 平面内整圆与球面两个横截交点（解析联立）。")

    case(f, "bezier_plane_one_hit_01", "cs_intersection",
         {"curve": bezier_quadratic(p(-1, 0, -1), p(-1, 0, 0), p(-1, 0, 1)),
          "surface": plane_xy},
         {"hit_count": 1, "points": [p(-1, 0, 0)],
          "transverse_first": True},
         rel=1e-6, absolute=1e-7,
         notes="NURBS 二次 Bezier 穿过平面（z(t)=2t-1，t=1/2）。")

    case(f, "line_sphere_two_hits_01", "cs_intersection",
         {"curve": line(p(-2, 0, 0), p(2, 0, 0)), "surface": sphere(p(0, 0, 0), 1.0)},
         {"hit_count": 2, "points": [p(-1, 0, 0), p(1, 0, 0)],
          "transverse_first": True},
         rel=1e-6, absolute=1e-7,
         notes="穿过球心的直线，两个横截交点。")

    case(f, "line_sphere_tangent_01", "cs_intersection",
         {"curve": line(p(-2, 1, 0), p(2, 1, 0)), "surface": sphere(p(0, 0, 0), 1.0)},
         {"hit_count": 1, "points": [p(0, 1, 0)],
          "transverse_first": False},
         rel=1e-5, absolute=1e-6,
         notes="与球面相切的直线：1 个相切点，transverse=false。")

    case(f, "rational_circle_cylinder_01", "cs_intersection",
         {"curve": rational_circle(1.5),
          "surface": cylinder(p(1, 0, 0), p(0, 0, 1), p(1, 0, 0), 1.0)},
         {"hit_count": 2,
          "points": [p(1.125, math.sqrt(0.984375), 0), p(1.125, -math.sqrt(0.984375), 0)]},
         rel=1e-5, absolute=1e-6,
         notes="有理整圆 × 偏心圆柱：解析联立两个交点。")


# ─────────────────────────── F4 曲面-曲面求交 ───────────────────────────

def nurbs_cylinder_surface(radius, height):
    """有理二次整圆 × 线性 v 的精确 NURBS 圆柱面。"""
    w = math.cos(math.pi / 4)
    points = []
    weights = []
    for index in range(9):
        angle = index * math.pi / 4
        r = radius if index % 2 == 0 else radius / math.cos(math.pi / 4)
        row = []
        row_weights = []
        for z in (0.0, height):
            row.append(p(r * math.cos(angle), r * math.sin(angle), z))
            row_weights.append(1.0 if index % 2 == 0 else w)
        points.append(row)
        weights.append(row_weights)
    knots_u = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4]
    return nurbs_surface(2, 1, knots_u, [0, 0, 1, 1], points,
                         weights, rational=True)


def gen_surface_surface():
    f = "surface_surface"
    case(f, "plane_plane_line_01", "ss_intersection",
         {"first": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0)),
          "second": plane(p(0, 0, 0), p(1, 0, 0), p(0, 0, 1))},
         {"supported": True, "curve_count": 1, "kind_first": "line",
          "closed_first": False, "max_distance": 0.0},
         rel=1e-8, absolute=1e-9,
         notes="两张正交平面 → 一条（无界）交线。")

    case(f, "plane_plane_parallel_01", "ss_intersection",
         {"first": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0)),
          "second": plane(p(0, 0, 1), p(0, 0, 1), p(1, 0, 0))},
         {"supported": True, "curve_count": 0},
         rel=1e-8, absolute=1e-9,
         notes="平行平面无交线。")

    case(f, "plane_plane_coincident_01", "ss_intersection",
         {"first": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0)),
          "second": plane(p(0, 0, 0), p(0, 0, -1), p(-1, 0, 0))},
         {"curve_count": 0, "warnings_nonempty": True},
         rel=1e-8, absolute=1e-9, kind="behavior",
         tags=("fast", "known-limitation"),
         notes="重合平面：不伪造交线，只给 warning（文档限制）。")

    circle_radius = math.sqrt(3.0)
    case(f, "sphere_plane_circle_01", "ss_intersection",
         {"first": sphere(p(0, 0, 0), 2.0),
          "second": plane(p(0, 0, 1), p(0, 0, 1), p(1, 0, 0))},
         {"supported": True, "curve_count": 1, "kind_first": "circle",
          "closed_first": True, "length": 2 * math.pi * circle_radius,
          "max_distance": 0.0},
         rel=1e-4, absolute=1e-6,
         notes="球 r=2 与 z=1 平面 → 半径 √3 的圆，周长 2π√3。")

    case(f, "cylinder_plane_circle_01", "ss_intersection",
         {"first": cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 1.0),
          "second": plane(p(0, 0, 2), p(0, 0, 1), p(1, 0, 0))},
         {"supported": True, "curve_count": 1, "kind_first": "circle",
          "closed_first": True, "length": 2 * math.pi,
          "max_distance": 0.0},
         rel=1e-4, absolute=1e-6,
         notes="圆柱与垂直平面 → 半径 1 的圆。")

    radius = math.sqrt(4.0 - 0.25)
    case(f, "sphere_sphere_circle_01", "ss_intersection",
         {"first": sphere(p(0, 0, 0), 2.0),
          "second": sphere(p(1, 0, 0), 2.0)},
         {"supported": True, "curve_count": 1, "kind_first": "circle",
          "closed_first": True, "length": 2 * math.pi * radius,
          "max_distance": 0.0},
         rel=1e-4, absolute=1e-6,
         notes="等半径球交圆：x=0.5 平面、半径 √3.75。")

    case(f, "nurbs_cylinder_plane_01", "ss_intersection",
         {"first": nurbs_cylinder_surface(1.0, 2.0),
          "second": plane(p(0, 0, 1), p(0, 0, 1), p(1, 0, 0))},
         {"supported": True, "curve_count": 1, "kind_first": "sampled",
          "closed_first": True, "length": 2 * math.pi,
          "max_distance": 0.0},
         rel=5e-4, absolute=1e-5,
         notes="NURBS（有理二次精确圆）圆柱面 × 平面：走数值 S-S，交线是采样表示"
               "（非解析 circle），但闭环/长度/残差对得上 2π。")

    case(f, "sphere_plane_tangent_01", "ss_intersection",
         {"first": sphere(p(0, 0, 0), 1.0),
          "second": plane(p(0, 0, 1), p(0, 0, 1), p(1, 0, 0))},
         {"curve_count": 0, "warnings_nonempty": True},
         rel=1e-8, absolute=1e-9, kind="behavior",
         tags=("fast", "known-limitation"),
         notes="球与切平面：相切点不枚举连续交线，只给 warning（文档限制）。")

    case(f, "sphere_plane_no_hit_01", "ss_intersection",
         {"first": sphere(p(0, 0, 0), 1.0),
          "second": plane(p(0, 0, 5), p(0, 0, 1), p(1, 0, 0))},
         {"supported": True, "curve_count": 0},
         rel=1e-8, absolute=1e-9,
         notes="球与远处平面无交。")


# ─────────────────────────── F5 trim/untrim/hole/split/join ───────────────────────────

UNIT_BOX = {"kind": "box", "min": [0, 0, 0], "max": [1, 1, 1]}


def rect_profile(x0, y0, x1, y1, z=0.0, closed=True):
    return polyline([p(x0, y0, z), p(x1, y0, z), p(x1, y1, z), p(x0, y1, z)],
                    closed=closed)


def gen_face_edit():
    f = "face_edit"
    unit_face = {"kind": "plane_rect", "u": 1.0, "v": 1.0}
    case(f, "trim_half_01", "trim_face",
         {"solid": unit_face,
          "curve": line(p(0, 0.5, 0), p(1, 0.5, 0)), "side": "right"},
         {"area": 0.5, "face_count": 1}, rel=1e-9,
         notes="用 y=0.5 直线把单位平面面裁一半，保留一侧面积 0.5。")

    case(f, "trim_quarter_01", "trim_face",
         {"solid": unit_face,
          "curve": line(p(0, 0, 0), p(1, 0.5, 0)), "side": "right"},
         {"area": 0.25, "face_count": 1}, rel=1e-9,
         notes="沿 y=x/2 斜切：下方三角形面积 ∫₀¹ x/2 dx = 0.25。")

    case(f, "untrim_roundtrip_01", "untrim_face",
         {"solid": unit_face,
          "curve": line(p(0, 0.5, 0), p(1, 0.5, 0)), "side": "right"},
         {"area_before": 0.5, "area_after": 1.0, "restored_from_history": True},
         rel=1e-9,
         notes="trim 一半后 untrim：从 trim 历史精确恢复自然域，面积回到 1。")

    case(f, "circle_hole_01", "add_circle_hole",
         {"solid": unit_face, "center": p(0.5, 0.5, 0), "radius": 0.2},
         {"area": 1 - math.pi * 0.04, "face_loop_count": 2}, rel=1e-9,
         notes="单位面加 r=0.2 圆孔：面积 1−πr²，内外两个环。")

    case(f, "square_hole_01", "add_hole",
         {"solid": unit_face,
          "curve": rect_profile(0.2, 0.2, 0.8, 0.8, z=0.0)},
         {"area": 1 - 0.36, "face_loop_count": 2}, rel=1e-9,
         notes="单位面加 0.6×0.6 方孔：面积 1−0.36。")

    case(f, "split_u_01", "split_face",
         {"solid": unit_face, "direction": "u", "parameter": 0.4},
         {"area_a": 0.4, "area_b": 0.6, "face_count": 2, "shares_edge": True},
         rel=1e-9,
         notes="单位面沿 u=0.4 等参线切开：两块 0.4/0.6，共享切割边。")

    case(f, "join_roundtrip_01", "join_faces",
         {"solid": unit_face, "direction": "u", "parameter": 0.4},
         {"area_before": 1.0, "area_after": 1.0, "face_count": 1}, rel=1e-9,
         notes="split 后 join 还原单位面：面积与面数回到原状。")

    case(f, "explode_01", "explode",
         {"solid": UNIT_BOX},
         {"part_count": 6, "total_area": 6.0, "all_single_face": True},
         rel=1e-9,
         notes="单位盒子炸开成 6 个单面 Brep，面积和 6。")


# ─────────────────────────── F6 extrude / revolve / loft ───────────────────────────

def rect_xz(radius, height):
    return polyline([p(0, 0, 0), p(radius, 0, 0), p(radius, 0, height),
                     p(0, 0, height)], closed=True)


def triangle_xz(radius, height):
    return polyline([p(0, 0, 0), p(radius, 0, 0), p(0, 0, height)], closed=True)


def circle_xy(radius, center=(0.0, 0.0, 0.0)):
    return arc(list(center), radius, p(0, 0, 1), p(1, 0, 0), 0.0, 2 * math.pi)


def gen_construct():
    f = "construct"
    case(f, "extrude_box_01", "extrude_solid",
         {"profile": rect_profile(0, 0, 2, 3), "vector": p(0, 0, 4)},
         {"volume": 24.0, "area": 52.0, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="2×3 矩形拉伸 4：V=24、A=2(6+8+12)=52。")

    case(f, "extrude_cylinder_01", "extrude_solid",
         {"profile": circle_xy(2.0), "vector": p(0, 0, 5)},
         {"volume": math.pi * 4 * 5,
          "area": 2 * math.pi * 2 * 5 + 2 * math.pi * 4,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="圆 r=2 拉伸 5：V=20π、A=20π+8π。")

    case(f, "extrude_open_sheet_01", "extrude_surface",
         {"profile": rect_profile(0, 0, 2, 3), "vector": p(0, 0, 4)},
         {"area": 2 * (2 + 3) * 4, "closed": False, "solid": False}, rel=1e-9,
         notes="开放拉伸曲面侧面积 = 周长×高 = 40。")

    case(f, "revolve_cylinder_01", "revolve_solid",
         {"profile": rect_xz(2.0, 5.0), "axis_origin": p(0, 0, 0),
          "axis": p(0, 0, 1), "angle": 2 * math.pi},
         {"volume": math.pi * 4 * 5,
          "area": 2 * math.pi * 2 * 5 + 2 * math.pi * 4,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="矩形绕 z 轴整周旋转：圆柱 V=πr²h、A=2πrh+2πr²。")

    case(f, "revolve_cone_01", "revolve_solid",
         {"profile": triangle_xz(2.0, 3.0), "axis_origin": p(0, 0, 0),
          "axis": p(0, 0, 1), "angle": 2 * math.pi},
         {"volume": math.pi * 4 * 3 / 3,
          "area": math.pi * 2 * math.sqrt(13) + math.pi * 4,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="直角三角形绕 z 轴：圆锥 V=πr²h/3、A=πrL+πr²（L=√13）。")

    case(f, "revolve_half_cylinder_01", "revolve_solid",
         {"profile": rect_xz(2.0, 5.0), "axis_origin": p(0, 0, 0),
          "axis": p(0, 0, 1), "angle": math.pi},
         {"volume": math.pi * 4 * 5 / 2,
          "area": math.pi * 2 * 5 + math.pi * 4 + 2 * 2 * 5,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="半周旋转 = 半圆柱：半个柱面 + 两个半圆盖 + 两个矩形盖。")

    case(f, "loft_squares_01", "loft_solid",
         {"sections": [
             rect_profile(-0.5, -0.5, 0.5, 0.5, z=0.0),
             rect_profile(-1.0, -1.0, 1.0, 1.0, z=1.0),
         ]},
         {"volume": 14.0 / 6.0,
          "area": 4 * 1.5 * math.sqrt(1.25) + 1 + 4,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-6,
         notes="边长 1→2 的两正方形放样（棱台）：V=h/6(A1+4Am+A2)=14/6，"
               "面积=4 个梯形 + 两个端盖。")

    case(f, "loft_circles_01", "loft_solid",
         {"sections": [circle_xy(1.0), circle_xy(2.0, center=(0, 0, 2))]},
         {"volume": 14 * math.pi / 3,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-2,
         notes="圆 r=1→2、间距 2 的直纹放样：解析圆台V=14π/3。loft 把 Arc 截面"
               "按 33 站均匀重采样成多边形再直纹，体积比解析圆台小 0.6%"
               "（(33/2π)·sin(2π/33) 的多边形面积比），属表示差异，1e-2 容差。")


# ─────────────────────────── F7 sweep1 / sweep2 / rail revolve ───────────────────────────

def square_xy(size=1.0, z=0.0):
    half = size / 2
    return polyline([p(-half, -half, z), p(half, -half, z), p(half, half, z),
                     p(-half, half, z)], closed=True)


def gen_sweep():
    f = "sweep"
    case(f, "sweep1_square_line_01", "sweep1",
         {"profile": square_xy(1.0), "rail": line(p(0, 0, 0), p(0, 0, 4))},
         {"volume": 4.0, "area": 18.0, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="1×1 正方形沿直线扫掠 4：V=4、A=周长×4+2 端盖=18。")

    case(f, "sweep1_circle_line_01", "sweep1",
         {"profile": circle_xy(1.0), "rail": line(p(0, 0, 0), p(0, 0, 3))},
         {"volume": 3 * math.pi, "area": 2 * math.pi * 3 + 2 * math.pi,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-6,
         notes="圆 r=1 沿直线扫掠 3：圆柱 V=3π、A=8π。")

    case(f, "sweep1_circle_closed_rail_01", "sweep1",
         {"profile": arc(p(3, 0, 0), 0.5, p(0, 1, 0), p(1, 0, 0), 0.0, 2 * math.pi),
          "rail": circle_xy(3.0)},
         {"volume": 2 * math.pi ** 2 * 3 * 0.25,
          "area": 4 * math.pi ** 2 * 3 * 0.5,
          "naked_edges": 0, "closed": True, "solid": True}, rel=2e-2,
         notes="截面圆 r=0.5 沿 R=3 闭合圆轨道：环面 V=2π²Rr²、A=4π²Rr"
               "（48 站直纹近似，2% 容差）。")

    case(f, "sweep1_nurbs_rail_01", "sweep1",
         {"profile": arc(p(3, 0, 0), 0.5, p(0, 1, 0), p(1, 0, 0), 0.0, 2 * math.pi),
          "rail": rational_circle(3.0)},
         {"volume": 2 * math.pi ** 2 * 3 * 0.25,
          "naked_edges": 0, "closed": True, "solid": True}, rel=5e-3,
         notes="NURBS（有理二次）闭合圆轨道 + 圆截面 → 环面体积解析。")

    cylinder_profile = arc(p(1, 0, 0), 1.0, p(0, 0, 1), p(1, 0, 0), 0.0, 2 * math.pi)
    case(f, "sweep2_cylinder_01", "sweep2",
         {"profile": cylinder_profile,
          "rail1": line(p(0, 0, 0), p(0, 0, 4)),
          "rail2": line(p(2, 0, 0), p(2, 0, 4))},
         {"volume": 4 * math.pi,
          "area": 2 * math.pi * 4 + 2 * math.pi,
          "naked_edges": 0, "closed": True, "solid": True}, rel=5e-3,
         notes="直径贴合两条平行轨的闭合圆截面：双轨圆柱 V=πr²L、A=2πrL+2πr²。")

    case(f, "sweep2_annulus_01", "sweep2",
         {"profile": line(p(2, 0, 0), p(4, 0, 0)),
          "rail1": circle_xy(2.0), "rail2": circle_xy(4.0)},
         {"area": math.pi * (16 - 4), "naked_edges": 2, "closed": False,
          "solid": False}, rel=2e-2,
         notes="开放截面沿两条闭合同心轨：平面环带 A=π(R²−r²)。")

    case(f, "rail_revolve_quarter_01", "rail_revolve",
         {"profile": rect_xz(1.0, 1.0),
          "rail": line(p(2, 0, 1), p(4, 0, 1)),
          "axis_origin": p(0, 0, 0), "axis": p(0, 0, 1),
          "angle": math.pi / 2, "radial_scale": False},
         {"volume": math.pi / 4, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-3,
         notes="轨道只控轴向缩放：1/4 圆柱 V=π/4（48 站近似，1e-3 容差）。")

    case(f, "rail_revolve_radial_scale_01", "rail_revolve",
         {"profile": rect_xz(1.0, 1.0),
          "rail": line(p(2, 0, 1), p(4, 0, 1)),
          "axis_origin": p(0, 0, 0), "axis": p(0, 0, 1),
          "angle": math.pi / 2, "radial_scale": True},
         {"volume": 7 * math.pi / 12, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-3,
         notes="径向缩放 k_r: 1→2，V=∫½k_r²dθ=7π/12（解析积分）。")


# ─────────────────────────── F8 pipe_curve ───────────────────────────

def gen_pipe():
    f = "pipe"
    case(f, "line_capped_01", "pipe_curve",
         {"rail": line(p(0, 0, 0), p(0, 0, 3)), "radius": 1.0, "caps": True},
         {"volume": 3 * math.pi, "area": 2 * math.pi * 3 + 2 * math.pi,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="直线管道 r=1、长 3、加端盖：圆柱 V=3π、A=8π。")

    case(f, "line_open_01", "pipe_curve",
         {"rail": line(p(0, 0, 0), p(0, 0, 3)), "radius": 1.0, "caps": False},
         {"area": 2 * math.pi * 3, "naked_edges": 2, "closed": False,
          "solid": False}, rel=1e-9,
         notes="不加端盖：只有柱面，两条环形边界。")

    stadium = polycurve([
        line(p(0, -3, 0), p(3, -3, 0)),
        arc(p(3, 0, 0), 3.0, p(0, 0, 1), p(1, 0, 0), -math.pi / 2, math.pi / 2),
        line(p(3, 3, 0), p(0, 3, 0)),
        arc(p(0, 0, 0), 3.0, p(0, 0, 1), p(1, 0, 0), math.pi / 2, 3 * math.pi / 2),
    ])
    stadium_length = 6 + 6 * math.pi
    case(f, "stadium_rail_01", "pipe_curve",
         {"rail": stadium, "radius": 0.5, "caps": True},
         {"volume": math.pi * 0.25 * stadium_length,
          "area": math.pi * stadium_length,
          "naked_edges": 0, "closed": True, "solid": True}, rel=2e-3,
         notes="跑道形闭合复合轨道（2 直线 + 2 半圆，G1 连续），周长 "
               "L=6+6π≈24.85；管 r=0.5：V=πr²L、A=2πrL（闭合轨道无端盖，"
               "2e-3 容差含圆弧离散）。")

    case(f, "sharp_corner_rejected_01", "pipe_curve",
         {"rail": polyline([p(0, 0, 0), p(1, 0, 0), p(1, 1, 0)]),
          "radius": 1.0, "caps": True},
         {"error_code": "pipe.sharp-corner"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="折线轨道 G0 尖角：圆管需要 miter/圆角，内核显式拒绝（不伪造）。")

    case(f, "circle_torus_01", "pipe_curve",
         {"rail": circle_xy(3.0), "radius": 1.0},
         {"volume": 2 * math.pi ** 2 * 3, "area": 4 * math.pi ** 2 * 3,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="闭合圆轨道管 = 环面：V=2π²Rr²、A=4π²Rr。")

    case(f, "arc_capped_01", "pipe_curve",
         {"rail": arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2),
          "radius": 0.5, "caps": True},
         {"volume": math.pi ** 2 / 4,
          "area": math.pi * math.pi + math.pi / 2,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="四分之一圆弧轨道、管半径 0.5：V=πr²·(πR/2)=π²/4，"
               "A=2πr·L+2πr²=π²+π/2。")

    case(f, "variable_radius_01", "pipe_curve",
         {"rail": line(p(0, 0, 0), p(0, 0, 4)), "radius": 0.5,
          "radius_end": 1.0, "caps": True},
         {"volume": 7 * math.pi / 3,
          "area": math.pi * 1.5 * math.sqrt(16.25) + 1.25 * math.pi,
          "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-6,
         notes="线性变半径 0.5→1 的圆台管：V=πh/3(r0²+r0r1+r1²)=7π/3，"
               "A=π(r0+r1)L+π(r0²+r1²)，L=√(4²+0.5²)=√16.25。")

    case(f, "nurbs_circle_torus_01", "pipe_curve",
         {"rail": rational_circle(2.5), "radius": 0.4},
         {"volume": 2 * math.pi ** 2 * 2.5 * 0.16,
          "area": 4 * math.pi ** 2 * 2.5 * 0.4,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="NURBS 有理整圆轨道管：环面解析值。")


# ─────────────────────────── F9 sew_faces / cap_boundaries ───────────────────────────

def gen_sew_cap():
    f = "sew_cap"
    case(f, "cap_extruded_box_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface",
                    "profile": rect_profile(0, 0, 2, 3),
                    "vector": p(0, 0, 4)}},
         {"volume": 24.0, "area": 52.0, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="开口拉伸盒封盖：回到 V=24、A=52 的闭合实体。")

    case(f, "cap_extruded_cylinder_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface", "profile": circle_xy(2.0),
                    "vector": p(0, 0, 5)}},
         {"volume": 20 * math.pi,
          "area": 2 * math.pi * 2 * 5 + 2 * math.pi * 4,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="开口圆柱面封盖：V=20π、A=28π。")

    case(f, "sew_exploded_box_01", "sew_exploded",
         {"solid": UNIT_BOX},
         {"volume": 1.0, "area": 6.0, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="单位盒子炸成 6 面后重新缝合：V=1、A=6、水密。")

    case(f, "cap_extruded_triangle_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface",
                    "profile": polyline([p(0, 0, 0), p(2, 0, 0), p(0, 3, 0)], closed=True),
                    "vector": p(0, 0, 4)}},
         {"volume": 12.0,
          "area": 26 + 4 * math.sqrt(13), "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="开口三棱柱侧面封盖：V=底面积 3×高 4=12，A=2 端盖 6 + 周长×4，"
               "周长=2+3+√13。")

    hexagon = polyline([p(math.cos(k * math.pi / 3), math.sin(k * math.pi / 3), 0)
                        for k in range(6)], closed=True)
    hex_area = 3 * math.sqrt(3) / 2  # 单位外接圆正六边形 (3√3/2)a², a=1
    case(f, "cap_extruded_hexagon_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface", "profile": hexagon,
                    "vector": p(0, 0, 2)}},
         {"volume": hex_area * 2, "area": 2 * hex_area + 12,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="正六边形（外接圆半径 1）拉伸 2 的侧面封盖：V=(3√3/2)·2=3√3，"
               "A=2 端盖 3√3 + 周长 12。")


def na_case(feature, cid, op, params, reason):
    key = (feature, cid)
    if key in FEATURES:
        raise SystemExit(f"duplicate case {feature}/{cid}")
    FEATURES[key] = {
        "schema": "geom-corpus/v1",
        "id": f"{feature}.{cid}",
        "feature": feature,
        "op": op,
        "params": params,
        "reference": {"kind": "na", "reason": reason},
        "tolerance": {"relative": 1e-9, "absolute": 0.0},
        "tags": ["fast", "na"],
        "notes": "",
        "repro": f"cargo run -p geom-adv --example corpus_runner -- --case {feature}.{cid}",
    }


def occt_case(feature, cid, op, params, occt, rel=5e-4, tags=("fast",), notes=""):
    """OCCT 参考待填充：gen-occt-references.mjs 会写回 volume/area。"""
    key = (feature, cid)
    if key in FEATURES:
        raise SystemExit(f"duplicate case {feature}/{cid}")
    FEATURES[key] = {
        "schema": "geom-corpus/v1",
        "id": f"{feature}.{cid}",
        "feature": feature,
        "op": op,
        "params": params,
        "reference": {"kind": "pending-occt", "occt": occt},
        "tolerance": {"relative": rel, "absolute": 0.0},
        "tags": list(tags),
        "notes": notes,
        "repro": f"cargo run -p geom-adv --example corpus_runner -- --case {feature}.{cid}",
    }


# ─────────────────────────── F10 布尔（平面 + 曲面） ───────────────────────────

def gen_boolean():
    f = "boolean"
    a = {"kind": "box", "min": [0, 0, 0], "max": [2, 2, 1]}
    b = {"kind": "box", "min": [1, 0, 0], "max": [3, 2, 1]}
    case(f, "planar_union_01", "planar_boolean",
         {"op": "union", "first": a, "second": b},
         {"volume": 6.0, "area": 22.0, "naked_edges": 0, "empty": False},
         rel=1e-9,
         notes="两个 2×2×1 盒子沿 x 错开 1 并集 = 3×2×1 长方体：V=6、A=22。")
    case(f, "planar_intersection_01", "planar_boolean",
         {"op": "intersection", "first": a, "second": b},
         {"volume": 2.0, "area": 10.0, "naked_edges": 0, "empty": False},
         rel=1e-9,
         notes="交集 = 1×2×1 长方体：V=2、A=2(2+1+2)=10。")
    case(f, "planar_difference_01", "planar_boolean",
         {"op": "difference", "first": a, "second": b},
         {"volume": 2.0, "area": 10.0, "naked_edges": 0, "empty": False},
         rel=1e-9,
         notes="差集 A−B = [0,1]×[0,2]×[0,1]：V=2、A=10。")

    box = {"kind": "box", "min": [-1, -1, -1], "max": [1, 1, 2]}
    cyl = {"kind": "cylinder", "origin": [0, 0, 0], "axis": [0, 0, 1],
           "radius": 1.2, "height": 1.0}
    cyl_occt = {"kind": "cylinder", "origin": [0, 0, 0], "axis": "z",
                "radius": 1.2, "height": 1.0}
    for op_name in ("union", "intersection", "difference"):
        occt_case(f, f"box_cylinder_{op_name}_01", "curved_boolean",
                  {"op": op_name, "first": box, "second": cyl},
                  {"op": op_name, "a": box, "b": cyl_occt},
                  notes=f"box(r1.2,h1) 与圆柱 {op_name}：体积/面积参考 = OCCT "
                        "BRepGProp（bodyCreate→bodyBoolean→bodyQuery mass）。")

    sphere = {"kind": "sphere", "center": [0.2, 0, 0], "radius": 1.0,
              "phase": 0.14711199234250705}
    sphere_occt = {"kind": "sphere", "center": [0.2, 0, 0], "radius": 1.0}
    box2 = {"kind": "box", "min": [-1.5, -1.5, -0.75], "max": [1.5, 1.5, 0.5]}
    for op_name in ("union", "intersection"):
        occt_case(f, f"sphere_box_{op_name}_01", "curved_boolean",
                  {"op": op_name, "first": sphere, "second": box2},
                  {"op": op_name, "a": sphere_occt, "b": box2},
                  notes=f"球(r1) 与盒子 {op_name}：参考 = OCCT。球切片经线 phase 取 "
                        "0.14711199234250705（m5 已知表示敏感点：phase=0/0.27 时 "
                        "geom 曲面布尔报非流形，几何本身相同）。")

    cyl_z = {"kind": "cylinder", "origin": [0, 0, -1], "axis": [0, 0, 1],
             "x_axis": [1, 0, 0], "radius": 0.5, "height": 2.0}
    cyl_x = {"kind": "cylinder", "origin": [-1, 0, 0], "axis": [1, 0, 0],
             "x_axis": [0, 1, 0], "radius": 0.5, "height": 2.0}
    occt_case(f, "cyl_cyl_steinmetz_01", "curved_boolean",
              {"op": "intersection", "first": cyl_z, "second": cyl_x},
              {"op": "intersection",
               "a": {"kind": "cylinder", "origin": [0, 0, -1], "axis": "z",
                     "radius": 0.5, "height": 2.0},
               "b": {"kind": "cylinder", "origin": [-1, 0, 0], "axis": "x",
                     "radius": 0.5, "height": 2.0}},
              notes="两垂直等半径圆柱（Steinmetz 体）求交：参考 = OCCT。")


# ─────────────────────────── F11 fillet / chamfer / shell ───────────────────────────

def fillet_lost_volume(radius, length=1.0):
    return (radius * radius - math.pi * radius * radius / 4) * length


def gen_blend():
    f = "blend"
    edge_y = {"from": [1, 1, 0], "to": [1, 1, 1]}
    edge_far = {"from": [0, 0, 0], "to": [0, 0, 1]}
    cube = UNIT_BOX

    for name, edges, radius, note in [
        ("fillet_single_01", [edge_y], 0.2, "单位盒单边定半径圆角 r=0.2："),
        ("fillet_two_01", [edge_y, edge_far], 0.2, "两条对边圆角 r=0.2："),
    ]:
        loss = len(edges) * fillet_lost_volume(radius)
        area = (6.0 - 2.0 * len(edges) * radius
                + len(edges) * math.pi * radius / 2.0
                - 2.0 * len(edges) * fillet_lost_volume(radius))
        case(f, name, "fillet",
             {"solid": cube, "edges": edges, "radius": radius},
             {"volume": 1.0 - loss, "area": area, "naked_edges": 0,
              "cylinder_faces": len(edges), "closed": True, "solid": True},
             rel=1e-9,
             notes=note + "V=1−n(r²−πr²/4)，A=6−2nr+nπr/2−2n(r²−πr²/4)。")

    r0, r1 = 0.1, 0.3
    integral_r2 = (r0 * r0 + r0 * r1 + r1 * r1) / 3.0
    volume = 1.0 - (1 - math.pi / 4) * integral_r2
    slope = r1 - r0
    samples = 400
    delta = math.pi / 2
    fillet_area = 0.0
    for i in range(samples):
        theta = (i + 0.5) / samples * delta
        sv2 = 1 + slope * slope * (3 - 2 * math.sqrt(2) * math.cos(theta - math.pi / 4))
        component = slope * (math.sin(theta) - math.cos(theta))
        density = math.sqrt(max(sv2 - component * component, 0.0))
        for j in range(samples):
            v = (j + 0.5) / samples
            radius = r0 + slope * v
            fillet_area += radius * density * (delta / samples) / samples
    area = (6.0 - (r0 + r1) - (r0 * r0 + r1 * r1) * (1 - math.pi / 4)
            + fillet_area)
    case(f, "fillet_variable_01", "fillet_variable",
         {"solid": cube, "edges": [edge_y], "r0": r0, "r1": r1},
         {"volume": volume, "area": area, "naked_edges": 0,
          "nurbs_faces": 1, "closed": True, "solid": True}, rel=1e-6,
         notes="单位盒单边变半径圆角 r:0.1→0.3：V=1−(1−π/4)∫r²，"
               "面积用斜圆锥解析积分（400² 采样独立求值）。")

    radius = 0.2
    corner = 1.0 - 3.0 * (1.0 - radius) * fillet_lost_volume(radius) \
        - radius ** 3 * (1.0 - math.pi / 6.0)
    corner_area = 6.0 - (2.0 - math.pi / 2) * radius * 3.0 - math.pi / 4 * radius ** 2
    case(f, "fillet_corner_01", "fillet_corner",
         {"solid": cube, "radius": radius,
          "edges": [
              {"from": [1, 1, 0], "to": [1, 1, 1]},
              {"from": [1, 0, 1], "to": [1, 1, 1]},
              {"from": [0, 1, 1], "to": [1, 1, 1]},
          ]},
         {"volume": corner, "area": corner_area, "naked_edges": 0,
          "sphere_faces": 1, "cylinder_faces": 3, "closed": True, "solid": True},
         rel=1e-6,
         notes="单位盒 (1,1,1) 角三边球面八分片混合：解析体积/面积。")

    concave = 3.0 + (radius * radius - math.pi * radius * radius / 4)
    concave_area = (14.0 - 2.0 * radius + math.pi / 2.0 * radius
                    + 2.0 * (radius * radius - math.pi * radius * radius / 4))
    case(f, "fillet_concave_01", "fillet_concave",
         {"solid": {"kind": "l_prism"}, "edges": [edge_y], "radius": radius},
         {"volume": concave, "area": concave_area, "naked_edges": 0,
          "cylinder_faces": 1, "closed": True, "solid": True}, rel=1e-9,
         notes="L 形棱柱凹边圆角 r=0.2：体积 3+r²−πr²/4，面积 "
               "14−2r+πr/2+2(r²−πr²/4)。")

    case(f, "chamfer_single_01", "chamfer",
         {"solid": cube, "edges": [edge_y], "distance": 0.2},
         {"volume": 1 - 0.04 / 2, "area": 6 - 0.4 + math.sqrt(2) * 0.2 - 0.04,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="单位盒单边倒角 d=0.2：V=1−d²/2，A=6−2d+√2d−d²。")

    case(f, "chamfer_two_01", "chamfer",
         {"solid": cube, "edges": [edge_y, edge_far], "distance": 0.2},
         {"volume": 1 - 2 * 0.04 / 2,
          "area": 6 - 0.8 + 2 * math.sqrt(2) * 0.2 - 2 * 0.04,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="两条对边倒角 d=0.2：V=1−d²，A=6−4d+2√2d−2d²。")

    t = 0.1
    case(f, "shell_closed_01", "shell",
         {"solid": cube, "thickness": t},
         {"volume": 1 - 0.8 ** 3, "area": 6 + 6 * 0.8 ** 2,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="单位盒封闭抽壳 t=0.1：V=1−(1−2t)³，A=6+6(1−2t)²。")

    case(f, "shell_open_top_01", "shell",
         {"solid": cube, "thickness": t, "open_normals": [[0, 0, 1]]},
         {"volume": 1 - 0.8 * 0.8 * 0.9,
          "area": 5 + 0.64 + 4 * 0.8 * 0.9 + (1 - 0.64),
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="单位盒顶面开口抽壳 t=0.1：V=1−0.8²·0.9，"
               "A=5+0.8²+4·0.8·0.9+(1−0.8²)。")

    case(f, "shell_negative_01", "shell",
         {"solid": cube, "thickness": -t},
         {"volume": 1.2 ** 3 - 1, "area": 6 * 1.2 ** 2 + 6,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="负厚度（向外）抽壳 t=−0.1：V=1.2³−1，A=6·1.2²+6。")


# ─────────────────────────── F12 offset_curve ───────────────────────────

def gen_offset_curve():
    f = "offset_curve"
    case(f, "line_left_01", "offset_curve",
         {"curve": line(p(0, 0, 0), p(4, 0, 0)), "side": "left", "distance": 0.5, "plane_normal": [0, 0, 1]},
         {"length_before": 4.0, "length_after": 4.0, "curve_kind": "line",
          "is_approximate": False, "max_error": 0.0, "distance_error_max": 0.0},
         rel=1e-9,
         notes="直线左偏 0.5 仍是等长直线，采样点到原曲线距离恒为 d。")

    case(f, "circle_inward_01", "offset_curve",
         {"curve": circle_xy(2.0), "side": "left", "distance": 0.5},
         {"length_before": 4 * math.pi, "length_after": 3 * math.pi,
          "area_before": 4 * math.pi, "area_after": 2.25 * math.pi,
          "curve_kind": "arc", "is_approximate": False,
          "distance_error_max": 0.0}, rel=1e-9,
         notes="r=2 整圆左偏 0.5 → r=1.5：周长 3π、面积 2.25π。")

    case(f, "circle_outward_01", "offset_curve",
         {"curve": circle_xy(2.0), "side": "right", "distance": 0.7},
         {"length_before": 4 * math.pi, "length_after": 2 * math.pi * 2.7,
          "area_before": 4 * math.pi, "area_after": math.pi * 2.7 ** 2,
          "curve_kind": "arc", "is_approximate": False,
          "distance_error_max": 0.0}, rel=1e-9,
         notes="r=2 整圆右偏 0.7 → r=2.7：周长 5.4π、面积 7.29π。")

    case(f, "quarter_arc_01", "offset_curve",
         {"curve": arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2),
          "side": "left", "distance": 0.5},
         {"length_before": math.pi, "length_after": 0.75 * math.pi,
          "curve_kind": "arc", "is_approximate": False,
          "distance_error_max": 0.0}, rel=1e-9,
         notes="r=2 四分之一圆弧左偏 0.5：CCW 弧的左侧是内侧 → r=1.5，"
               "弧长 1.5·π/2=0.75π。")

    case(f, "rectangle_inward_01", "offset_curve",
         {"curve": rect_profile(0, 0, 3, 2), "side": "left", "distance": 0.5},
         {"length_before": 10.0, "length_after": 6.0,
          "area_before": 6.0, "area_after": 2.0,
          "curve_kind": "polyline", "is_approximate": False}, rel=1e-9,
         notes="3×2 矩形内缩 0.5 → 2×1：周长 6、面积 2（拐角是斜接，"
               "不把拐角点纳入点到曲线距离断言）。")

    case(f, "rectangle_outward_01", "offset_curve",
         {"curve": rect_profile(0, 0, 3, 2), "side": "right", "distance": 0.5},
         {"length_before": 10.0, "length_after": 14.0,
          "area_before": 6.0, "area_after": 12.0,
          "curve_kind": "polyline", "is_approximate": False}, rel=1e-9,
         notes="3×2 矩形外扩 0.5 → 4×3：周长 14、面积 12（拐角斜接）。")

    case(f, "open_polyline_01", "offset_curve",
         {"curve": polyline([p(0, 0, 0), p(4, 0, 0), p(4, 3, 0)]),
          "side": "left", "distance": 1.0, "plane_normal": [0, 0, 1]},
         {"length_before": 7.0, "length_after": 5.0,
          "curve_kind": "polyline", "is_approximate": False}, rel=1e-9,
         notes="L 形开放折线 (0,0)→(4,0)→(4,3) 左偏 1：内角斜接后 3+2=5。")

    case(f, "nurbs_line_01", "offset_curve",
         {"curve": nurbs_curve(3, [0, 0, 0, 0, 1, 1, 1, 1],
                               [p(0, 0, 0), p(1, 0, 0), p(2, 0, 0), p(3, 0, 0)]),
          "side": "left", "distance": 0.5, "plane_normal": [0, 0, 1]},
         {"length_before": 3.0, "length_after": 3.0,
          "curve_kind": "nurbs", "is_approximate": True,
          "distance_error_max": 2e-3}, rel=1e-3, absolute=2e-3,
         notes="共线三次 NURBS 左偏 0.5：拟合 NURBS 近似（is_approximate），"
               "长度 3、采样点到原曲线距离误差 ≤2e-3。")


# ─────────────────────────── F13 三角化 ───────────────────────────

def gen_tessellation():
    f = "tessellation"
    # OCCT B-rep 面积参考（fields=["area"]），由 gen-occt-references.mjs 填充。
    occt_area_case = lambda cid, op, params, occt_solid, note: occt_case(
        f, cid, op, params,
        {"op": "mass", "a": occt_solid, "fields": ["area"]},
        rel=1e-3, tags=("fast", "occt"),
        notes=note)

    occt_area_case(
        "box_01", "tessellation",
        {"solid": UNIT_BOX, "deflection": 0.01, "angle": 0.35},
        {"kind": "box", "min": [0, 0, 0], "max": [1, 1, 1]},
        "单位盒三角化：网格面积对 OCCT B-rep 面积（6），水密、无退化三角形。")

    occt_area_case(
        "sphere_01", "tessellation",
        {"solid": {"kind": "uv_face",
                   "surface": {"kind": "sphere", "center": [0, 0, 0], "radius": 1.0},
                   "u_range": [0.0, 2 * math.pi],
                   "v_range": [-math.pi / 2, math.pi / 2]},
         "deflection": 0.01, "angle": 0.35},
        {"kind": "sphere", "center": [0, 0, 0], "radius": 1.0},
        "整球面（参数矩形面）三角化：面积对 OCCT（4π）；极点退化三角形被剔除。")

    case(f, "cylinder_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "cylinder", "origin": [0, 0, 0],
                                "axis": [0, 0, 1], "x_axis": [1, 0, 0], "radius": 1.0},
                    "u_range": [0.0, 2 * math.pi], "v_range": [0.0, 2.0]},
          "deflection": 0.01, "angle": 0.35},
         {"area": 4 * math.pi, "boundary_edges@min": 1,
          "non_manifold_edges": 0, "complete": True}, rel=1e-3,
         notes="圆柱侧面（r=1,h=2）三角化：侧面积 2πrh=4π，接缝焊接后无内部裸边。")

    case(f, "torus_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "torus", "center": [0, 0, 0],
                                "axis": [0, 0, 1], "x_axis": [1, 0, 0],
                                "major_radius": 3.0, "minor_radius": 1.0},
                    "u_range": [0.0, 2 * math.pi],
                    "v_range": [0.0, 2 * math.pi]},
          "deflection": 0.01, "angle": 0.35},
         {"area": 4 * math.pi ** 2 * 3.0, "boundary_edges": 0,
          "non_manifold_edges": 0, "complete": True}, rel=1e-3,
         notes="整环面（R=3,r=1）三角化：面积 4π²Rr，双周期方向都需焊接。")

    case(f, "plane_face_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "plane", "origin": [0, 0, 0],
                                "normal": [0, 0, 1], "x_axis": [1, 0, 0]},
                    "u_range": [0.0, 1.0], "v_range": [0.0, 1.0]},
          "deflection": 0.01},
         {"area": 1.0, "boundary_edges@min": 1, "complete": True,
          "skipped_faces": 0}, rel=1e-9,
         notes="单张平面面片三角化：面积 1，存在边界边（开放面）。")

    case(f, "cylinder_coarse_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "cylinder", "origin": [0, 0, 0],
                                "axis": [0, 0, 1], "x_axis": [1, 0, 0], "radius": 1.0},
                    "u_range": [0.0, 2 * math.pi], "v_range": [0.0, 2.0]},
          "deflection": 0.05},
         {"area": 4 * math.pi, "non_manifold_edges": 0,
          "complete": True}, rel=1e-2,
         notes="圆柱侧面粗档（deflection=0.05）：面积对解析 4π，1% 容差；"
               "与细档对照验证 deflection 对误差的影响。")


# ─────────────────────────── F14 参数化 ───────────────────────────

def gen_parameterization():
    f = "parameterization"
    case(f, "curve_domain_line_01", "curve_domain",
         {"curve": line(p(0, 0, 0), p(1, 0, 0))},
         {"u0": 0.0, "u1": 1.0, "periodic": False, "kind": "line"}, rel=1e-12,
         notes="直线自然域 [0,1]，非周期。")

    case(f, "curve_domain_arc_01", "curve_domain",
         {"curve": circle_xy(2.0)},
         {"u0": 0.0, "u1": 2 * math.pi, "periodic": True, "kind": "arc"},
         rel=1e-12,
         notes="整圆角度域 [0,2π]，周期。")

    case(f, "curve_domain_nurbs_01", "curve_domain",
         {"curve": nurbs_curve(1, [2, 2, 5, 5], [p(0, 0, 0), p(1, 0, 0)])},
         {"u0": 2.0, "u1": 5.0, "periodic": False, "kind": "nurbs"},
         rel=1e-12,
         notes="NURBS 结点域 [2,5]（非规范自然域），非周期。")

    case(f, "surface_domain_nurbs_01", "surface_domain",
         {"surface": nurbs_surface(1, 1, [2, 2, 5, 5], [0, 0, 1, 1],
                                   [[p(0, 0, 0), p(0, 1, 0)], [p(1, 0, 0), p(1, 1, 0)]])},
         {"u0": 2.0, "u1": 5.0, "v0": 0.0, "v1": 1.0,
          "periodic_u": False, "periodic_v": False,
          "domain_is_natural": False}, rel=1e-12,
         notes="NURBS 曲面域 [2,5]×[0,1]（u 非规范），两个方向都非周期。")

    case(f, "normalize_curve_01", "normalize_curve",
         {"curve": nurbs_curve(1, [2, 2, 5, 5], [p(0, 0, 0), p(1, 0, 0)]),
          "t": 0.5},
         {"u0": 0.0, "u1": 1.0, "point": p(0.5, 0, 0),
          "domain_is_natural": False}, rel=1e-12,
         notes="NURBS [2,5] 规整到 [0,1]；t=0.5 对应原域 3.5，点 (0.5,0,0)。")

    case(f, "reparameterize_curve_01", "reparameterize_curve",
         {"curve": nurbs_curve(1, [0, 0, 4, 4], [p(0, 0, 0), p(2, 0, 0)]),
          "new_domain": [-1.0, 3.0], "fraction": 0.5},
         {"u0": -1.0, "u1": 3.0, "point": p(1.0, 0, 0)},
         rel=1e-12,
         notes="NURBS 直线 [0,4] 重参数化到 [−1,3]；域中点对应原 t=2，点 (1,0,0)。"
               "（Arc 的角度参数化不支持仿射换域，是内核文档化限制。）")

    case(f, "reparameterize_surface_01", "reparameterize_surface",
         {"surface": nurbs_surface(1, 1, [2, 2, 5, 5], [0, 0, 1, 1],
                                   [[p(0, 0, 0), p(0, 1, 0)], [p(1, 0, 0), p(1, 1, 0)]]),
          "new_u": [0.0, 1.0], "new_v": [0.0, 2.0], "u": 3.5, "v": 0.5},
         {"u0": 0.0, "u1": 1.0, "v0": 0.0, "v1": 2.0,
          "point": p(0.5, 0.5, 0)}, rel=1e-12,
         notes="NURBS 曲面 u:[2,5]→[0,1]、v:[0,1]→[0,2]；原 (3.5,0.5) 点 (0.5,0.5,0)。")

    case(f, "trimmed_face_domain_01", "trimmed_face_domain",
         {"solid": {"kind": "plane_rect", "u": 1.0, "v": 1.0},
          "curve": line(p(0, 0.5, 0), p(1, 0.5, 0)), "side": "right"},
         {"loop_u_min": 0.0, "loop_u_max": 1.0, "loop_v_max": 0.5,
          "area": 0.5, "natural_u0": 0.0, "natural_u1": 1.0}, rel=1e-9,
         notes="单位面被 y=0.5 裁剪后：UV 环 v 上界 0.5，自然域仍是 [0,1]²，面积 0.5。")


# ─────────────────────────── F15 3dm IO ───────────────────────────

def gen_io_3dm():
    f = "io_3dm"
    typed = "three_dm/typed-line-brep.ndjson"
    case(f, "typed_line_brep_counts_01", "import_counts",
         {"fixture": typed},
         {"faces": 10, "loops": 10, "trims": 48, "edges": 24, "vertices": 16,
          "shells": 1, "topology_complete": True, "solid": True, "closed": True,
          "gaps_empty": True, "valid": True}, rel=0.0,
         notes="真实 3dm 10 面 Brep（--breps --breps-topology --typed-curves）"
               "导入：完整 topology，边/顶点/壳计数对拍。")

    case(f, "typed_curves_01", "import_typed",
         {"fixture": typed},
         {"line_curves": 72, "nurbs_curves": 0, "polyline_curves": 0,
          "warnings_nonempty": True}, rel=0.0,
         notes="typedCurve=line 的 24 条 3D 边 + 48 条直线裁剪 pcurve 都被识别成 "
               "typed Line（共 72）；上游容差 warning 保留。")

    case(f, "document_roundtrip_01", "document_roundtrip",
         {"fixture": typed},
         {"faces": 10, "edges": 24, "trims": 48, "same_counts": True}, rel=0.0,
         notes="BrepDocument 版本化 JSON round-trip：面/边/裁剪计数不变。")

    case(f, "writeback_roundtrip_01", "writeback_roundtrip",
         {"fixture": typed},
         {"faces": 10, "edges": 24, "trims": 48, "same_counts": True}, rel=0.0,
         notes="to_three_dm_json 回写后再 import_line：计数不变（sidecar 行格式往返）。")

    case(f, "rational_circle_brep_01", "faces_only_import",
         {"fixture": "three_dm/rational-circle-faces-only.json"},
         {"faces": 1, "curves": 2, "topology_complete": True, "edges": 1,
          "gaps": 0}, rel=0.0,
         notes="有理二次整圆盘 Brep（sidecar topology 行）：1 面 1 条闭合边，"
               "2 条曲线（3D 边 + 2D pcurve）。")

    case(f, "legacy_faces_only_01", "faces_only_import",
         {"fixture": "three_dm/legacy-faces-only-brep.json"},
         {"faces": 10, "topology_complete": False, "edges": 0,
          "gaps@min": 3}, rel=0.0,
         notes="无 topology 的旧 sidecar 行（faces-only 回退路径）：10 面、"
               "无共享 edges/vertices，保留 3 条已知缺口说明。")

    na_case(f, "block_group_userdata_na_01", "import_counts",
            {"fixture": typed},
            "geom-core 的 3dm 适配层只消费 sidecar 的 kind=brep 行：块定义"
            "（block-definition）/组（group）/实例引用（instance-reference）和 "
            "userData 由 3dm sidecar/上游管理，不在 Rust 中性 Brep 模型里；"
            "本算例无 geom-rs 侧 API 可对拍（fixture 里的 userStrings 也被忽略）。")




gen_nurbs_curve()
gen_nurbs_surface()
gen_curve_surface()
gen_surface_surface()
gen_face_edit()
gen_construct()
gen_sweep()
gen_pipe()
gen_sew_cap()
gen_boolean()
gen_blend()
gen_offset_curve()
gen_tessellation()
gen_parameterization()
gen_io_3dm()
write_all()
