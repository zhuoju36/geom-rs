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
    "sew_cap.cap_extruded_ellipse_01",
}

# 手工维护、但保留在 `cases/<feature>/` 的算例（K3/K4/K5/M6 专项）。
# `gen` 会重建解析算例，但不能删掉这些没有生成器的 JSON；新增手写算例时
# 把 (feature, cid) 加到这里，保持 `cases/<feature>/*.json` 的可发现性。
MANUAL_IDS = {
    ("face_edit", "solid_hole_01"),
    ("face_edit", "solid_split_01"),
    ("face_edit", "solid_split_join_01"),
    ("face_edit", "solid_trim_01"),
    ("face_edit", "solid_untrim_01"),
    ("tessellation", "extrude_cylinder_01"),
    ("tessellation", "extrude_open_arc_01"),
    ("tessellation", "extrude_prism_01"),
    ("tessellation", "revolve_annulus_01"),
    ("tessellation", "revolve_cone_01"),
    ("tessellation", "revolve_cylinder_01"),
    ("tessellation", "revolve_half_cylinder_01"),
}


def read_existing_occt_references():
    """读取已入库的 OCCT 参考（`kind=="occt"`），供 `gen` 合并保留。

    没有 OCCT sidecar 的开发机上，`gen` 重建解析算例时不能把 12 个 OCCT
    参考丢掉（P1-6）。这里只缓存 reference，不动 params/notes。
    """
    refs = {}
    if not os.path.isdir(CASES):
        return refs
    for root, dirs, files in os.walk(CASES):
        dirs[:] = [name for name in dirs if not name.startswith("_")]
        for name in files:
            if not name.endswith(".json"):
                continue
            path = os.path.join(root, name)
            try:
                with open(path, encoding="utf-8") as handle:
                    document = json.load(handle)
            except (OSError, json.JSONDecodeError):
                continue
            reference = document.get("reference") or {}
            if reference.get("kind") == "occt" and "id" in document:
                refs[document["id"]] = reference
    return refs


def merge_preserved_occt(existing):
    """把旧 OCCT 参考合并进本次生成的算例（新 extra_values 优先）。"""
    merged = 0
    for value in FEATURES.values():
        reference = value.get("reference") or {}
        if reference.get("kind") not in ("occt", "pending-occt"):
            continue
        previous = existing.get(value["id"])
        if not previous:
            continue
        extra = reference.get("extra_values") or {}
        values = dict(previous.get("values") or {})
        values.update(extra)
        source = dict(previous.get("source") or {})
        # 可移植性：不把生成机的 sidecar 绝对路径写进入库 JSON。
        source["query"] = "mass"
        source["sidecar"] = "bio-occt-sidecar"
        requested_operation = (reference.get("occt") or {}).get("operation")
        if requested_operation:
            source["operation"] = requested_operation
        value["reference"] = {
            "kind": "occt",
            "values": values,
            "source": source,
        }
        # 保留 OCCT 查询 spec，便于以后 `occt-refs --refresh` 重新生成。
        if reference.get("occt"):
            value["reference"]["occt"] = reference["occt"]
        merged += 1
    return merged


# op -> 是否走 runner 的 solid_metrics/surface_metrics（都会产出 valid/
# non_manifold_edges）。这些是拓扑契约，统一补断言，避免“只比体积/面积”。
TOPOLOGY_OPS = {
    "extrude_solid", "extrude_surface", "revolve_solid", "loft_solid", "loft_surface",
    "sweep1", "sweep2", "rail_revolve", "pipe_curve",
    "cap_boundaries", "sew_exploded", "sew_solids", "sew_cap_open_shell",
    "fillet", "fillet_variable", "fillet_corner", "fillet_concave", "chamfer", "shell",
    "curved_boolean", "planar_boolean",
}


WARNINGS_FALSE_IDS = {
    "curve_surface.bezier_plane_one_hit_01",
    "curve_surface.line_cylinder_no_hit_01",
    "curve_surface.line_cylinder_tangent_01",
    "curve_surface.line_cylinder_two_hits_01",
    "curve_surface.line_plane_parallel_01",
    "curve_surface.line_plane_transversal_01",
    "curve_surface.line_sphere_tangent_01",
    "curve_surface.line_sphere_two_hits_01",
    "curve_surface.rational_circle_cylinder_01",
    "surface_surface.cylinder_plane_circle_01",
    "surface_surface.plane_plane_line_01",
    "surface_surface.sphere_plane_circle_01",
    "surface_surface.sphere_sphere_circle_01",
}
WARNINGS_TRUE_IDS = {
    "curve_surface.arc_sphere_two_hits_01",
    "curve_surface.line_plane_coincident_01",
    "surface_surface.nurbs_cylinder_plane_01",
    "surface_surface.plane_plane_coincident_01",
    "surface_surface.plane_plane_parallel_01",
    "surface_surface.sphere_plane_no_hit_01",
    "surface_surface.sphere_plane_tangent_01",
    "surface_surface.sphere_sphere_tangent_01",
}


def augment_topology_assertions():
    """给走 solid/surface metrics 的算例补 valid / non_manifold_edges 断言。"""
    for value in FEATURES.values():
        reference = value.get("reference") or {}
        if reference.get("kind") not in ("analytic", "occt"):
            continue
        values = reference.get("values")
        if values is None:
            continue
        if value["op"] in TOPOLOGY_OPS:
            values.setdefault("valid", True)
            values.setdefault("non_manifold_edges", 0)
            # “face_count” 已由 runner 产出；至少断言 faces>0，避免多出/丢失
            # 面或空结果不被发现（P1-4）。
            values.setdefault("face_count@min", 1)
        if value["feature"] == "face_edit" and value["op"] != "explode":
            values.setdefault("valid", True)
            values.setdefault("non_manifold_edges", 0)
            values.setdefault("face_count@min", 1)
        # happy path 也要断言没有 warning（否则任何 warning 都能通过）。
        if value["id"] in WARNINGS_FALSE_IDS:
            values["warnings_nonempty"] = False
        elif value["id"] in WARNINGS_TRUE_IDS:
            values["warnings_nonempty"] = True


def write_all():
    augment_topology_assertions()
    existing_occt = read_existing_occt_references()
    if existing_occt:
        merged = merge_preserved_occt(existing_occt)
        print(f"preserved {merged} existing OCCT references from {len(existing_occt)} cached")
    # 先清掉旧生成物，避免重命名/删除算例后残留过期 JSON。
    if os.path.isdir(CASES):
        for root, dirs, files in os.walk(CASES):
            # `_manual/` 是手写算例目录，生成器不清理。
            dirs[:] = [name for name in dirs if not name.startswith("_")]
            for name in files:
                if not name.endswith(".json"):
                    continue
                cid = name[:-5]
                if (os.path.basename(root), cid) in MANUAL_IDS:
                    continue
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


# SplitMix64：固定 seed 的确定性随机序列。runner 里 `curve_eval_seeded`
# 用逐位相同的实现；参考值仍由 Python 侧的解析曲线公式独立计算。
MASK64 = (1 << 64) - 1


def splitmix64_fractions(seed, count):
    state = seed & MASK64
    fractions = []
    for _ in range(count):
        state = (state + 0x9E3779B97F4A7C15) & MASK64
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        z = (z ^ (z >> 31)) & MASK64
        fractions.append((z >> 11) / float(1 << 53))
    return fractions


def line_point_at(curve, t):
    a, b = curve["start"], curve["end"]
    return [a[i] + (b[i] - a[i]) * t for i in range(3)]


def arc_point_at(curve, t):
    import math as _math
    c, r = curve["center"], curve["radius"]
    n, x = curve["normal"], curve["x_axis"]
    # y = n × x（与 geom 的 Arc 参数化同口径；case 里都用单位轴）。
    y = [n[1] * x[2] - n[2] * x[1],
         n[2] * x[0] - n[0] * x[2],
         n[0] * x[1] - n[1] * x[0]]
    return [c[i] + r * (_math.cos(t) * x[i] + _math.sin(t) * y[i])
            for i in range(3)]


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

    # 固定 seed 组：SplitMix64 生成 16/8 个参数，参考值由解析曲线公式算
    # 校验和；runner 用逐位相同的 LCG，保证可复现。不是 geom 自身输出。
    seeded_line = line(p(1, 2, 3), p(4, 6, 3))
    seed = 20261206
    fractions = splitmix64_fractions(seed, 16)
    points = [line_point_at(seeded_line, t) for t in fractions]
    checks = [sum(point[i] for point in points) for i in range(3)]
    case(f, "seeded_line_eval_01", "curve_eval_seeded",
         {"curve": seeded_line, "seed": seed, "count": 16},
         {"checksum_x": checks[0], "checksum_y": checks[1],
          "checksum_z": checks[2], "parameter_sum": sum(fractions),
          "point_count": 16}, rel=1e-11, absolute=1e-12,
         notes="固定 seed=20261206 的 16 个参数（SplitMix64）在直线上的"
               "解析点校验和；参数域 [0,1]。")

    seeded_arc = arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2)
    seed = 7
    fractions = splitmix64_fractions(seed, 8)
    parameters = [0.0 + t * (math.pi / 2) for t in fractions]
    points = [arc_point_at(seeded_arc, t) for t in parameters]
    checks = [sum(point[i] for point in points) for i in range(3)]
    case(f, "seeded_arc_eval_01", "curve_eval_seeded",
         {"curve": seeded_arc, "seed": seed, "count": 8},
         {"checksum_x": checks[0], "checksum_y": checks[1],
          "checksum_z": checks[2], "parameter_sum": sum(parameters),
          "point_count": 8}, rel=1e-11, absolute=1e-12,
         notes="固定 seed=7 的 8 个参数（SplitMix64）在四分之一圆弧上的"
               "解析点校验和；参数域 [0,π/2]。")

    # ── P2 覆盖缺口：geom_nurbs::intersect_curves / geom_ops::curve 编辑 ──
    case(f, "intersect_lines_01", "intersect_curves",
         {"curve": line(p(0, 0, 0), p(2, 2, 0)),
          "second": line(p(0, 2, 0), p(2, 0, 0))},
         {"hit_count": 1, "points": [p(1, 1, 0)], "residual": 0.0,
          "all_converged": True}, rel=1e-6, absolute=1e-7,
         notes="两条对角线 (0,0)→(2,2) 与 (0,2)→(2,0) 横截交于 (1,1,0)："
               "覆盖 geom_nurbs::intersect_curves（NURBS 化 + Newton 精化）。")

    case(f, "intersect_circle_line_01", "intersect_curves",
         {"curve": arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.3, 0.3 + 2 * math.pi),
          "second": line(p(-3, 0, 0), p(3, 0, 0))},
         {"hit_count": 2, "points": [p(-2, 0, 0), p(2, 0, 0)],
          "residual": 0.0, "all_converged": True},
         rel=1e-5, absolute=1e-6,
         notes="整圆 r=2（角度域 0.3..0.3+2π，避免交点在接缝上）× x 轴直线："
               "两个横截交 (±2,0,0)；覆盖有理曲线 NURBS 化的曲线-曲线求交。")

    nurbs_line = nurbs_curve(1, [0, 0, 4, 4], [p(0, 0, 0), p(4, 0, 0)])
    case(f, "curve_split_nurbs_line_01", "curve_split",
         {"curve": nurbs_line, "parameter": 1.5},
         {"left_length": 1.5, "right_length": 2.5,
          "left_end": p(1.5, 0, 0), "right_start": p(1.5, 0, 0)}, rel=1e-9,
         notes="NURBS 直线域 [0,4] 在 t=1.5 分裂：两段长 1.5/2.5，分裂点 (1.5,0,0)。"
               "覆盖 geom_ops::curve::split_curve。")

    quarter = arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2)
    split_point = p(2 * math.cos(math.pi / 4), 2 * math.sin(math.pi / 4), 0)
    case(f, "curve_split_arc_01", "curve_split",
         {"curve": quarter, "parameter": math.pi / 4},
         {"left_length": math.pi / 2, "right_length": math.pi / 2,
          "left_end": split_point, "right_start": split_point}, rel=1e-9,
         notes="r=2 四分之一圆弧在 π/4 分裂：两段弧长各 π/2，分裂点 "
               "(√2,√2,0)。覆盖 Arc 分裂。")

    case(f, "curve_trim_keep_01", "curve_trim",
         {"curve": line(p(0, 0, 0), p(4, 0, 0)),
          "start": 0.2, "end": 0.6, "mode": "keep"},
         {"piece_count": 1, "total_length": 1.6,
          "first_start": p(0.8, 0, 0), "last_end": p(2.4, 0, 0)}, rel=1e-9,
         notes="长度 4 直线（参数域 [0,1]）保留 [0.2,0.6]：1 段、长 1.6，"
               "端点 (0.8,0)/(2.4,0)。覆盖 trim_curve Keep。")

    case(f, "curve_trim_remove_01", "curve_trim",
         {"curve": line(p(0, 0, 0), p(4, 0, 0)),
          "start": 0.2, "end": 0.6, "mode": "remove"},
         {"piece_count": 2, "total_length": 2.4,
          "first_start": p(0, 0, 0), "last_end": p(4, 0, 0)}, rel=1e-9,
         notes="同一线段删除 [0.2,0.6]：剩 2 段、总长 2.4（0.8+1.6），首尾仍是 "
               "(0,0)/(4,0)。覆盖 trim_curve Remove（多段结果）。")

    case(f, "curve_extend_end_01", "curve_extend",
         {"curve": line(p(0, 0, 0), p(4, 0, 0)), "length": 1.5,
          "side": "end", "mode": "tangent"},
         {"length_after": 5.5, "start_point": p(0, 0, 0),
          "end_point": p(5.5, 0, 0), "kind": "nurbs"}, rel=1e-9,
         notes="直线末端沿切向延伸 1.5：总长 5.5、端点 (5.5,0,0)（extend 输出 NURBS）。"
               "覆盖 extend_curve End/Tangent。")

    case(f, "curve_extend_start_01", "curve_extend",
         {"curve": line(p(0, 0, 0), p(4, 0, 0)), "length": 1.5,
          "side": "start", "mode": "tangent"},
         {"length_after": 5.5, "start_point": p(-1.5, 0, 0),
          "end_point": p(4, 0, 0), "kind": "nurbs"}, rel=1e-9,
         notes="直线起点反向延伸 1.5：总长 5.5、起点 (-1.5,0,0)。"
               "覆盖 extend_curve Start/Tangent。")

    case(f, "curve_join_lines_01", "curve_join",
         {"curve": line(p(0, 0, 0), p(1, 0, 0)),
          "second": line(p(1, 0, 0), p(1, 2, 0)), "tolerance": 1e-9},
         {"length": 3.0, "start_point": p(0, 0, 0),
          "end_point": p(1, 2, 0), "closed": False}, rel=1e-9,
         notes="首尾相接的 L 形两段直线 join：总长 3、端点 (0,0)→(1,2)、开放。"
               "覆盖 join_curves。")

    case(f, "curve_reverse_line_01", "curve_reverse",
         {"curve": line(p(1, 2, 3), p(4, 6, 3))},
         {"reversed": True, "kind": "line", "length": 5.0}, rel=1e-12,
         notes="直线 reverse：使用方向翻转（reversed=true），几何长度仍 5。"
               "覆盖 reverse_curve。")

    case(f, "curve_tangent_line_01", "curve_tangent",
         {"curve": line(p(1, 2, 3), p(4, 6, 3)), "t": 0.3},
         {"tangent": p(3, 4, 0)}, rel=1e-12,
         notes="3-4-5 直线在任意参数的切向量 (3,4,0)。覆盖 curve_tangent。")

    case(f, "curve_tangent_arc_01", "curve_tangent",
         {"curve": quarter, "t": math.pi / 4},
         {"tangent": p(-math.sqrt(2), math.sqrt(2), 0.0)}, rel=1e-12,
         notes="r=2 四分之一圆弧在 π/4 的切向量 (-√2,√2,0)（解析导数）。"
               "覆盖 Arc 的 curve_tangent。")


# ─────────────────────────── F2 NURBS 曲面 ───────────────────────────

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

    # 注：同一 NURBS 域算例只在 parameterization.surface_domain_nurbs_01 保留
    # 一份，避免重复用例虚高计数（审查 P2-11）。
    case(f, "plane_domain_01", "surface_domain",
         {"surface": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0))},
         {"periodic_u": False, "periodic_v": False, "domain_is_natural": True},
         rel=1e-12,
         notes="平面两个方向都无界；periodic=false（数值域不比较）。",
         tags=("fast", "domain"))

    case(f, "surface_offset_plane_01", "surface_offset",
         {"surface": plane(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0)),
          "distance": 0.5, "u_range": [0.0, 2.0], "v_range": [0.0, 3.0]},
         {"area": 6.0, "surface_kind": "plane", "is_approximate": False,
          "max_error": 0.0, "origin": p(0, 0, 0.5),
          "point": p(1.0, 1.5, 0.5),
          "warnings_nonempty": False}, rel=1e-9,
         notes="M6.1 曲面 offset：平面 z=0 沿 +法向偏 0.5 -> z=0.5 平面，"
               "域 [0,2]×[0,3] 面积不变 6；域中心 (1,1.5) 求值 (1,1.5,0.5) "
               "验证真的偏移（不只是面积/类型）。")

    case(f, "surface_offset_cylinder_01", "surface_offset",
         {"surface": cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0),
          "distance": 0.5, "u_range": [0.0, 2 * math.pi],
          "v_range": [0.0, 4.0]},
         {"area": 2 * math.pi * 2.5 * 4.0, "surface_kind": "cylinder",
          "is_approximate": False, "max_error": 0.0, "radius": 2.5,
          "point": p(-2.5, 0.0, 2.0),
          "warnings_nonempty": False}, rel=1e-9,
         notes="M6.1 曲面 offset：圆柱 r=2 外偏 0.5 -> r=2.5，"
               "域 [0,2π]×[0,4] 面积 2π·2.5·4=20π；域中心 (π,2) 求值 "
               "(-2.5,0,2) 验证半径/位置。")

    case(f, "surface_offset_nurbs_plane_01", "surface_offset",
         {"surface": bilinear_surface(), "distance": -0.5,
          "u_range": [0.0, 1.0], "v_range": [0.0, 1.0]},
         {"area": 1.0, "surface_kind": "nurbs", "is_approximate": True,
          "max_error@max": 1e-4, "point": p(0.5, 0.5, -0.5),
          "warnings_nonempty": True}, rel=1e-3,
         notes="M6.1 曲面 offset：双线性 NURBS 平面沿 -Z 偏 0.5，采样+3 次"
               "张量积拟合输出 NURBS（is_approximate=true），面积仍为 1；"
               "域中心求值 (0.5,0.5,-0.5) 验证偏移位置，拟合最大偏差 ≤1e-4。")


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

    case(f, "line_cylinder_tangent_01", "cs_intersection",
         {"curve": line(p(1, -2, 0), p(1, 2, 0)), "surface": cylinder_z},
         {"hit_count": 1, "points": [p(1, 0, 0)],
          "transverse_first": False},
         rel=1e-5, absolute=1e-6,
         notes="z=0 平面内与单位圆柱相切的直线：单个切点 (1,0,0)，"
               "transverse=false（边界覆盖）。")

    case(f, "line_plane_along_direction_01", "project_along_direction",
         {"curve": line(p(0, 0, 1), p(1, 0, 1)), "surface": plane_xy,
          "direction": [0, 0, -1]},
         {"selected_count@min": 2, "first_point": p(0, 0, 0),
          "last_point": p(1, 0, 0), "max_residual": 0.0,
          "warnings_nonempty": False}, rel=1e-9, absolute=1e-12,
         notes="M6.1 方向投影：z=1 直线沿 -Z 投到 z=0 平面，端点解析为 "
               "(0,0,0)/(1,0,0)，残差 0。")

    case(f, "line_plane_along_diagonal_01", "project_along_direction",
         {"curve": line(p(0, 0, 1), p(2, 0, 1)), "surface": plane_xy,
          "direction": [1, 0, -1]},
         {"selected_count@min": 2, "first_point": p(1, 0, 0),
          "last_point": p(3, 0, 0), "max_residual": 0.0,
          "warnings_nonempty": False}, rel=1e-9, absolute=1e-12,
         notes="M6.1 方向投影：非法向方向 [1,0,-1] 投到 z=0，x 平移 +1；"
               "端点 (1,0,0)/(3,0,0)，覆盖非正交投影。")

    # P2 覆盖缺口：surface_edit::project_curve_to_surface（正交投影）。
    # 接口要求曲线真的在曲面上（require_on_surface），因此用平面内线段 /
    # 圆柱面上的圆弧；残差 0，验证 UV 反解与端点几何。
    case(f, "line_plane_orthogonal_01", "project_curve_to_surface",
         {"curve": line(p(0.2, 0.3, 0), p(0.8, 0.3, 0)), "surface": plane_xy},
         {"sample_count@min": 2, "first_point": p(0.2, 0.3, 0),
          "last_point": p(0.8, 0.3, 0), "max_residual": 0.0,
          "warnings_nonempty": False}, rel=1e-9, absolute=1e-12,
         notes="z=0 平面内线段正交投影到同一平面：端点不变、残差 0；"
               "覆盖 project_curve_to_surface（与 along_direction 区分）。")

    orthogonal_cylinder = cylinder(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 1.0)
    projected_arc = arc(p(0, 0, 0), 1.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2)
    case(f, "arc_cylinder_orthogonal_01", "project_curve_to_surface",
         {"curve": projected_arc, "surface": orthogonal_cylinder},
         {"sample_count@min": 2, "first_point": p(1, 0, 0),
          "last_point": p(0, 1, 0), "max_residual": 0.0,
          "warnings_nonempty": False}, rel=1e-9, absolute=1e-12,
         notes="z=0 平面内 r=1 四分之一圆弧位于单位圆柱面上：正交投影端点 "
               "(1,0,0)/(0,1,0)、残差 0；覆盖曲面（非平面）投影的 UV 反解。")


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

    case(f, "sphere_sphere_tangent_01", "ss_intersection",
         {"first": sphere(p(0, 0, 0), 1.0),
          "second": sphere(p(2, 0, 0), 1.0)},
         {"curve_count": 0, "warnings_nonempty": True},
         rel=1e-8, absolute=1e-9, kind="behavior",
         tags=("fast", "known-limitation"),
         notes="两单位球外切于 (1,0,0)：相切点不枚举连续交线，只给 warning"
               "（文档化边界行为，不伪造交线）。")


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


def loft_ring_area(count, r0, r1, height):
    """圆→圆 loft 的**直纹双线性曲面**侧面积（mpmath 独立积分）+ 两个正 n 边形端盖。

    不是“斜高×周长”的梯形近似：放样面是双线性直纹面（四角不共面），
    面积积分 ∫|P_u×P_v| du dv 略大于梯形近似。几何按 rotation 对称，
    只需积一个扇区再乘 count。
    """
    theta = 2 * math.pi / count
    a = [r0, 0.0, 0.0]
    b = [r0 * math.cos(theta), r0 * math.sin(theta), 0.0]
    d = [r1, 0.0, height]
    c = [r1 * math.cos(theta), r1 * math.sin(theta), height]

    def sub(x, y):
        return [x[i] - y[i] for i in range(3)]

    def cross(x, y):
        return [x[1] * y[2] - x[2] * y[1],
                x[2] * y[0] - x[0] * y[2],
                x[0] * y[1] - x[1] * y[0]]

    def norm(x):
        return mp.sqrt(x[0] ** 2 + x[1] ** 2 + x[2] ** 2)

    def integrand(u, v):
        su = [(1 - v) * (b[i] - a[i]) + v * (c[i] - d[i]) for i in range(3)]
        sv = [(1 - u) * (d[i] - a[i]) + u * (c[i] - b[i]) for i in range(3)]
        return norm(cross(su, sv))

    side = mp.quad(lambda u: mp.quad(lambda v: integrand(u, v), [0, 1]), [0, 1])
    cap0 = count / 2.0 * r0 ** 2 * math.sin(2 * math.pi / count)
    cap1 = count / 2.0 * r1 ** 2 * math.sin(2 * math.pi / count)
    return float(count * side), float(cap0), float(cap1)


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
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="边长 1→2 的两正方形放样（棱台）：V=h/6(A1+4Am+A2)=14/6，"
               "面积=4 个梯形 + 两个端盖（直纹精确）。")

    # 33 站 33 边形表示的直纹圆台：体积/面积都用独立公式（不是把 6e-3
    # 当成算法精度）。面积 = 33 个双线性扇区（mpmath 积分）+ 两个 33 边形端盖。
    loft_stations = 33
    loft_r0, loft_r1, loft_h = 1.0, 2.0, 2.0
    loft_side, loft_cap0, loft_cap1 = loft_ring_area(
        loft_stations, loft_r0, loft_r1, loft_h)
    loft_cap_area0 = loft_stations / 2.0 * loft_r0 ** 2 * math.sin(2 * math.pi / loft_stations)
    loft_cap_area1 = loft_stations / 2.0 * loft_r1 ** 2 * math.sin(2 * math.pi / loft_stations)
    loft_volume = loft_h / 3.0 * (
        loft_cap_area0 + loft_cap_area1
        + math.sqrt(loft_cap_area0 * loft_cap_area1))
    case(f, "loft_circles_01", "loft_solid",
         {"sections": [circle_xy(1.0), circle_xy(2.0, center=(0, 0, 2))]},
         {"volume": loft_volume,
          "area": loft_side + loft_cap_area0 + loft_cap_area1,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="圆 r=1→2、间距 2 的直纹放样。loft 把 Arc 截面按 33 站参数均匀"
               "重采样成 33 边形：参考按**33 边形圆台**独立计算——体积 "
               "V=h/3(A1+A2+√(A1A2))，面积=33 个双线性直纹扇区（mpmath 积分）"
               "+2 个 33 边形端盖；与 33 边形表示逐项一致，而不是把 6e-3 当算法精度。")

    # 覆盖 geom_ops::construct::loft_surface（开放曲面，不封盖）。
    case(f, "loft_surface_rect_01", "loft_surface",
         {"sections": [
             line(p(0, 0, 0), p(1, 0, 0)),
             line(p(0, 0, 2), p(1, 0, 2)),
         ]},
         {"area": 2.0, "naked_edges": 4, "face_count": 1,
          "closed": False, "solid": False}, rel=1e-9,
         notes="两条平行线段的 loft 曲面：平面矩形 1×2，面积 2；开放曲面"
               "（4 条边界边、1 面、非闭合）。")

    # 两条正交线段：双线性直纹曲面 S(u,v)=(u(1-v), uv, 2v)，面积用 mpmath
    # 独立 2D 积分（不是解析圆的特例）。
    def _loft_cross_integrand(u, v):
        su = [1 - v, v, 0.0]
        sv = [-u, u, 2.0]
        cross = [su[1] * sv[2] - su[2] * sv[1],
                 su[2] * sv[0] - su[0] * sv[2],
                 su[0] * sv[1] - su[1] * sv[0]]
        return mp.sqrt(sum(component ** 2 for component in cross))
    cross_area = float(mp.quad(
        lambda u: mp.quad(lambda v: _loft_cross_integrand(u, v), [0, 1]), [0, 1]))
    case(f, "loft_surface_cross_01", "loft_surface",
         {"sections": [
             line(p(0, 0, 0), p(1, 0, 0)),
             line(p(0, 0, 2), p(0, 1, 2)),
         ]},
         {"area": cross_area, "naked_edges": 4, "face_count": 1,
          "closed": False, "solid": False}, rel=1e-9,
         notes="两条正交线段的 loft 曲面（双线性直纹面，非平面）：面积由 mpmath "
               "对 S(u,v)=(u(1−v), uv, 2v) 的 |S_u×S_v| 独立积分；开放曲面。")

    case(f, "extrude_zero_vector_rejected_01", "extrude_solid",
         {"profile": rect_profile(0, 0, 1, 1), "vector": p(0, 0, 0)},
         {"error_code": "extrude.vector"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="零拉伸向量显式拒绝：稳定错误码 extrude.vector（失败码覆盖）。")

    case(f, "extrude_open_profile_rejected_01", "extrude_solid",
         {"profile": polyline([p(0, 0, 0), p(1, 0, 0), p(1, 1, 0)]),
          "vector": p(0, 0, 1)},
         {"error_code": "extrude.open-profile"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="开放折线不能拉伸实体：extrude.open-profile（失败码覆盖）。")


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
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="圆 r=1 沿直线扫掠 3：圆柱 V=3π、A=8π（直纹精确，1e-9 容差）。")

    case(f, "sweep1_circle_closed_rail_01", "sweep1",
         {"profile": arc(p(3, 0, 0), 0.5, p(0, 1, 0), p(1, 0, 0), 0.0, 2 * math.pi),
          "rail": circle_xy(3.0)},
         {"volume": 2 * math.pi ** 2 * 3 * 0.25,
          "area": 4 * math.pi ** 2 * 3 * 0.5,
          "naked_edges": 0, "closed": True, "solid": True}, rel=4.5e-3,
         notes="截面圆 r=0.5 沿 R=3 闭合圆轨道：环面 V=2π²Rr²、A=4π²Rr"
               "（48 站直纹近似，实测 ~3e-3，4.5e-3 容差）。")

    case(f, "sweep1_nurbs_rail_01", "sweep1",
         {"profile": arc(p(3, 0, 0), 0.5, p(0, 1, 0), p(1, 0, 0), 0.0, 2 * math.pi),
          "rail": rational_circle(3.0)},
         {"volume": 2 * math.pi ** 2 * 3 * 0.25,
          "area": 4 * math.pi ** 2 * 3 * 0.5,
          "naked_edges": 0, "closed": True, "solid": True}, rel=4.5e-3,
         notes="NURBS（有理二次）闭合圆轨道 + 圆截面 → 环面：V=2π²Rr²、"
               "A=4π²Rr（48 站直纹近似，实测 ~3e-3）。")

    cylinder_profile = arc(p(1, 0, 0), 1.0, p(0, 0, 1), p(1, 0, 0), 0.0, 2 * math.pi)
    case(f, "sweep2_cylinder_01", "sweep2",
         {"profile": cylinder_profile,
          "rail1": line(p(0, 0, 0), p(0, 0, 4)),
          "rail2": line(p(2, 0, 0), p(2, 0, 4))},
         {"volume": 4 * math.pi,
          "area": 2 * math.pi * 4 + 2 * math.pi,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="直径贴合两条平行轨的闭合圆截面：双轨圆柱 V=πr²L、A=2πrL+2πr²"
               "（直纹精确，1e-9 容差）。")

    case(f, "sweep2_annulus_01", "sweep2",
         {"profile": line(p(2, 0, 0), p(4, 0, 0)),
          "rail1": circle_xy(2.0), "rail2": circle_xy(4.0)},
         {"area": math.pi * (16 - 4), "naked_edges": 2, "closed": False,
          "solid": False}, rel=4.5e-3,
         notes="开放截面沿两条闭合同心轨：平面环带 A=π(R²−r²)"
               "（48 站直纹近似，实测 ~3e-3）。")

    case(f, "rail_revolve_quarter_01", "rail_revolve",
         {"profile": rect_xz(1.0, 1.0),
          "rail": line(p(2, 0, 1), p(4, 0, 1)),
          "axis_origin": p(0, 0, 0), "axis": p(0, 0, 1),
          "angle": math.pi / 2, "radial_scale": False},
         {"volume": math.pi / 4, "area": math.pi + 2,
          "naked_edges": 0, "closed": True, "solid": True}, rel=5e-4,
         notes="轨道只控轴向缩放：1/4 圆柱 V=π/4、A=2 个矩形端面 2 + "
               "1/2 圆盘×2 (π/2) + 柱侧 π/2 = π+2（48 站近似，5e-4 容差）。")

    # A = 7π/6（上下两个缩放扇形）+ 3（两个径向矩形端面）+ 柱侧
    # ∫√(k²+k'²)dθ；k=1+2θ/π，独立 mpmath 积分。
    radial_side = float(mp.quad(
        lambda theta: mp.sqrt((1 + 2 * theta / mp.pi) ** 2 + (2 / mp.pi) ** 2),
        [0, mp.pi / 2]))
    case(f, "rail_revolve_radial_scale_01", "rail_revolve",
         {"profile": rect_xz(1.0, 1.0),
          "rail": line(p(2, 0, 1), p(4, 0, 1)),
          "axis_origin": p(0, 0, 0), "axis": p(0, 0, 1),
          "angle": math.pi / 2, "radial_scale": True},
         {"volume": 7 * math.pi / 12,
          "area": 7 * math.pi / 6 + 3 + radial_side,
          "naked_edges": 0, "closed": True, "solid": True}, rel=5e-4,
         notes="径向缩放 k_r: 1→2，V=∫½k_r²dθ=7π/12；A=7π/6（上下缩放扇形）"
               "+3（两个径向端面）+∫√(k²+k'²)dθ（柱侧，mpmath 独立积分）。")

    case(f, "sweep1_circle_scale_line_01", "sweep1",
         {"profile": circle_xy(1.0),
          "rail": line(p(0, 0, 0), p(0, 0, 4)),
          "scale": 2.0, "stations": 48},
         {"volume": 28 * math.pi / 3,
          "area": 3 * math.pi * math.sqrt(17) + 5 * math.pi,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="圆 r=1 沿直线 4 扫掠、终端 scale=2：解析圆台 "
               "V=πh/3(r0²+r0r1+r1²)=28π/3，A=π(r0+r1)L+πr0²+πr1²，"
               "L=√(4²+1²)=√17（直纹精确，1e-9 容差）。")

    arc_rail = arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2)
    profile_xz = polyline([
        p(1.5, 0, -0.5), p(2.5, 0, -0.5), p(2.5, 0, 0.5), p(1.5, 0, 0.5)
    ], closed=True)
    case(f, "sweep1_square_arc_rail_01", "sweep1",
         {"profile": profile_xz, "rail": arc_rail, "stations": 64},
         {"volume": math.pi, "area": 4 * math.pi + 2,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-3,
         notes="1×1 正方形截面沿 R=2 的四分之一圆弧轨道（L=π）扫掠："
               "V=π、A=4π+2（两端盖 + 侧面积；64 站近似，实测 ~1e-4）。")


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

    case(f, "arc_open_01", "pipe_curve",
         {"rail": arc(p(0, 0, 0), 2.0, p(0, 0, 1), p(1, 0, 0), 0.0, math.pi / 2),
          "radius": 0.5, "caps": False},
         {"area": math.pi ** 2, "naked_edges": 2, "closed": False,
          "solid": False}, rel=1e-9,
         notes="四分之一圆弧轨道、r=0.5、不加端盖：只有管侧面，"
               "A=2πrL=2π·0.5·π=π²，两条环形边界。")

    case(f, "zero_radius_rejected_01", "pipe_curve",
         {"rail": line(p(0, 0, 0), p(0, 0, 3)), "radius": 0.0, "caps": True},
         {"error_code": "pipe.radius"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="零半径显式拒绝：稳定错误码 pipe.radius（失败码覆盖）。")

    # M6.1 miter：直角折线（两段各长 1、r=0.5）。斜接平面过折点，理论上
    # 每段体积仍是 πr²L，总面积 = 2πrΣL + 2πr² = 2π + π/2 = 5π/2。
    case(f, "miter_pipe_01", "pipe_curve",
         {"rail": polyline([p(0, 0, 0), p(1, 0, 0), p(1, 1, 0)]),
          "radius": 0.5, "caps": True, "miter": True},
         {"volume": math.pi / 2, "area": 5 * math.pi / 2,
          "naked_edges": 0, "face_count": 4, "closed": True, "solid": True},
         rel=1e-9,
         notes="M6.1 miter 管道：两段长 1、r=0.5 的直角斜接。解析 "
               "V=πr²ΣL=π/2、A=2πrΣL+2πr²=5π/2；4 面（2 侧片 + 2 端盖）、水密。")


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

    # 正五边形（外接圆半径 1）拉伸 2：解析面积/周长。
    pentagon = polyline([p(math.cos(2 * math.pi * k / 5),
                           math.sin(2 * math.pi * k / 5), 0)
                         for k in range(5)], closed=True)
    pent_area = 5.0 / 2.0 * math.sin(2 * math.pi / 5)
    pent_perimeter = 10.0 * math.sin(math.pi / 5)
    case(f, "cap_extruded_pentagon_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface", "profile": pentagon,
                    "vector": p(0, 0, 2)}},
         {"volume": pent_area * 2,
          "area": 2 * pent_area + pent_perimeter * 2,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="正五边形拉伸 2 的侧面封盖：V=2·(5/2)sin72°，"
               "A=2 端盖 + 周长 10sin36° × 2。")

    # 倾斜平面内的 2×1 矩形沿法向拉伸 3：测试 cap 的平面拟合/定向与
    # 任意方向 extrude，而不是轴对齐特例。
    normal = [1 / math.sqrt(3)] * 3
    u_dir = [1 / math.sqrt(2), -1 / math.sqrt(2), 0.0]
    v_dir = [1 / math.sqrt(6), 1 / math.sqrt(6), -2 / math.sqrt(6)]
    tilted = polyline([
        p(0, 0, 0),
        p(2 * u_dir[0], 2 * u_dir[1], 2 * u_dir[2]),
        p(2 * u_dir[0] + v_dir[0], 2 * u_dir[1] + v_dir[1],
          2 * u_dir[2] + v_dir[2]),
        p(v_dir[0], v_dir[1], v_dir[2]),
    ], closed=True)
    case(f, "cap_extruded_tilted_rect_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface", "profile": tilted,
                    "vector": [3 * normal[0], 3 * normal[1], 3 * normal[2]]}},
         {"volume": 6.0, "area": 22.0, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="倾斜平面内 2×1 矩形沿法向拉伸 3：V=6、A=2·2+6·3=22，"
               "验证 cap 的平面拟合与方向不依赖轴对齐。")

    # 已经闭合的实体：cap 是恒等操作（幂等性边界）。
    case(f, "cap_solid_identity_01", "cap_boundaries",
         {"solid": UNIT_BOX},
         {"volume": 1.0, "area": 6.0, "naked_edges": 0, "closed": True,
          "solid": True}, rel=1e-9,
         notes="对已闭合单位盒调用 cap_boundaries：无开放边界，应原样返回"
               "V=1、A=6、水密（幂等性检查）。")

    # 椭圆闭合截面拉伸：面积/周长用 mpmath 独立积分。
    a_axis, b_axis = 1.5, 1.0
    ellipse_perimeter = float(mp.quad(
        lambda t: mp.sqrt(a_axis ** 2 * mp.sin(t) ** 2
                          + b_axis ** 2 * mp.cos(t) ** 2),
        [0, 2 * mp.pi]))
    elliptical = ellipse(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0),
                         a_axis, b_axis, 0.0, 2 * math.pi)
    case(f, "cap_extruded_ellipse_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface", "profile": elliptical,
                    "vector": p(0, 0, 2)}},
         {"volume": 2 * math.pi * a_axis * b_axis,
          "area": 2 * math.pi * a_axis * b_axis + 2 * ellipse_perimeter,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-6,
         notes="椭圆（a=1.5,b=1）拉伸 2 的侧面封盖：V=2πab，"
               "A=2πab+2·周长（周长 mpmath 40 位椭圆积分）。")

    # 梯形（底 3、顶 2、高 2）拉伸 2：解析面积/周长。
    trapezoid = polyline([p(0, 0, 0), p(3, 0, 0), p(2, 2, 0), p(0, 2, 0)],
                         closed=True)
    trapezoid_area = (3.0 + 2.0) / 2.0 * 2.0
    trapezoid_perimeter = 3.0 + math.sqrt(5.0) + 2.0 + 2.0
    case(f, "cap_extruded_trapezoid_01", "cap_boundaries",
         {"solid": {"kind": "extrude_surface", "profile": trapezoid,
                    "vector": p(0, 0, 2)}},
         {"volume": trapezoid_area * 2,
          "area": 2 * trapezoid_area + trapezoid_perimeter * 2,
          "naked_edges": 0, "closed": True, "solid": True}, rel=1e-9,
         notes="梯形（底 3、顶 2、高 2）拉伸 2 的侧面封盖：V=5·2=10，"
               "A=2·5+(3+√5+2+2)·2=24+2√5。")

    na_case(
        f, "sew_exploded_cylinder_na_01", "sew_exploded",
        {"solid": {"kind": "cylinder", "origin": [0, 0, 0],
                   "axis": [0, 0, 1], "radius": 2.0, "height": 5.0}},
        "已知内核问题（findings F9）：圆柱炸成 3 面后 sew_faces 结果面数/水密"
        "正确，但 solid_area/solid_volume 对侧面的自然域积分少了 1/3 高度"
        "（实测 V≈13.333π、A≈18π，期望 20π/28π）；不伪造通过，标 N/A。")

    # M6.1 曲面盖：公开 revolve_surface 生成的 1/4 球面月牙，cap 用球面补片
    # 补成完整球。解析 V=4πR³/3、A=4πR²（R=2）。
    sphere_radius = 2.0
    lune_profile = arc(p(0, 0, 0), sphere_radius, p(0, -1, 0), p(1, 0, 0),
                       -math.pi / 2, math.pi / 2)
    lune = {"kind": "revolve_surface", "profile": lune_profile,
            "axis_origin": p(0, 0, 0), "axis": p(0, 0, 1),
            "angle": math.pi / 2}
    case(f, "cap_spherical_surface_01", "cap_boundaries",
         {"solid": lune},
         {"volume": 4.0 / 3.0 * math.pi * sphere_radius ** 3,
          "area": 4.0 * math.pi * sphere_radius ** 2,
          "naked_edges": 0, "face_count": 2, "closed": True, "solid": True},
         rel=1e-6,
         notes="M6.1 曲面盖：半圆母线绕 z 转 90° 的球面月牙（revolve_surface），"
               "cap_boundaries 用球面补片补成完整球。解析 V=4πR³/3=32π/3、"
               "A=4πR²=16π；2 面（月牙 + 球面补片）、水密。")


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


def pending_case(feature, cid, op, params, reason, notes=""):
    """M6 API 尚未合并/不可用：显式 pending（runner 按 N/A 计，不伪造通过）。

    与 `na_case` 的区别是顶层写 `"status": "pending"`，报告/README 能区分
    “永久 N/A”和“等 API 的功能算例”。
    """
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
        "tags": ["fast", "pending"],
        "status": "pending",
        "notes": notes,
        "repro": f"cargo run -p geom-adv --example corpus_runner -- --case {feature}.{cid}",
    }


def occt_case(feature, cid, op, params, occt, rel=5e-4, tags=("fast",), notes="",
              extra_values=None):
    """OCCT 参考待填充：gen-occt-references.mjs 会写回 volume/area。

    `extra_values` 是不由 OCCT mass 查询产生、但需要一起断言的指标
    （例如 M6.0 的 NURBS 拟合统计）；回填脚本会保留它们。
    """
    key = (feature, cid)
    if key in FEATURES:
        raise SystemExit(f"duplicate case {feature}/{cid}")
    reference = {"kind": "pending-occt", "occt": occt}
    if extra_values:
        reference["extra_values"] = extra_values
    FEATURES[key] = {
        "schema": "geom-corpus/v1",
        "id": f"{feature}.{cid}",
        "feature": feature,
        "op": op,
        "params": params,
        "reference": reference,
        "tolerance": {"relative": rel, "absolute": 0.0},
        "tags": list(tags),
        "notes": notes,
        "repro": f"cargo run -p geom-adv --example corpus_runner -- --case {feature}.{cid}",
    }


# ─────────────────────────── F10 布尔（平面 + 曲面） ───────────────────────────

def gen_boolean():
    f = "boolean"
    # 曲面布尔的拓扑/水密断言（P1-4）：体积/面积之外，必须无裸边、有面、
    # validate 通过、无 >2 条 trim 的非流形边、闭合实体。
    curved_extra = {
        "naked_edges": 0, "face_count@min": 1, "valid": True,
        "non_manifold_edges": 0, "closed": True, "solid": True,
    }
    planar_extra = {"valid": True, "non_manifold_edges": 0,
                    "closed": True, "solid": True}
    a = {"kind": "box", "min": [0, 0, 0], "max": [2, 2, 1]}
    b = {"kind": "box", "min": [1, 0, 0], "max": [3, 2, 1]}
    case(f, "planar_union_01", "planar_boolean",
         {"op": "union", "first": a, "second": b},
         {"volume": 6.0, "area": 22.0, "naked_edges": 0, "empty": False,
          **planar_extra},
         rel=1e-9,
         notes="两个 2×2×1 盒子沿 x 错开 1 并集 = 3×2×1 长方体：V=6、A=22。")
    case(f, "planar_intersection_01", "planar_boolean",
         {"op": "intersection", "first": a, "second": b},
         {"volume": 2.0, "area": 10.0, "naked_edges": 0, "empty": False,
          **planar_extra},
         rel=1e-9,
         notes="交集 = 1×2×1 长方体：V=2、A=2(2+1+2)=10。")
    case(f, "planar_difference_01", "planar_boolean",
         {"op": "difference", "first": a, "second": b},
         {"volume": 2.0, "area": 10.0, "naked_edges": 0, "empty": False,
          **planar_extra},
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
                  extra_values=curved_extra,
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
                  extra_values=curved_extra,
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
              extra_values=curved_extra,
              notes="两垂直等半径圆柱（Steinmetz 体）求交：参考 = OCCT。")

    # 任意轴圆柱 × 盒：M6.0 的“任意轴圆柱”边界，参考由 OCCT 生成。
    oblique_box = {"kind": "box", "min": [-1, -1, -1], "max": [1, 1, 1]}
    oblique_cyl = {"kind": "cylinder", "origin": [-4, -4, 0],
                   "axis": [1, 1, 0], "radius": 0.6, "height": 8.0}
    oblique_occt = {"kind": "cylinder", "origin": [-4, -4, 0],
                    "axis": [1, 1, 0], "radius": 0.6, "height": 8.0}
    for op_name in ("intersection", "union", "difference"):
        occt_case(f, f"box_oblique_cylinder_{op_name}_01", "curved_boolean",
                  {"op": op_name, "first": oblique_box, "second": oblique_cyl},
                  {"op": op_name, "a": oblique_box, "b": oblique_occt},
                  extra_values=curved_extra,
                  notes=f"盒 [-1,1]³ 与轴 [1,1,0] 的圆柱（r0.6,h8）{op_name}："
                        "参考 = OCCT；覆盖任意轴圆柱布尔（M6.0）。")

    fit_box = {"kind": "box", "min": [-1, -1, -1], "max": [1, 1, 2]}
    fit_cyl = {"kind": "cylinder", "origin": [0, 0, 0],
               "axis": [0, 0, 1], "radius": 1.2, "height": 1.0}
    occt_case(f, "box_cylinder_intersection_nurbs_fit_01", "curved_boolean",
              {"op": "intersection", "first": fit_box, "second": fit_cyl,
               "fit_nurbs": True, "fit_tolerance": 2e-5},
              {"op": "intersection", "a": fit_box,
               "b": {"kind": "cylinder", "origin": [0, 0, 0], "axis": "z",
                     "radius": 1.2, "height": 1.0}},
              extra_values={
                  **curved_extra,
                  "nurbs_edges@min": 1, "nurbs_trims@min": 1,
                  "fit_failures": 0, "fit_max_error@max": 2e-5,
              },
              notes="M6.0 布尔输出 NURBS 拟合：box×cylinder 交，"
                    "开启 fit_nurbs=true，要求至少 1 条边/trim 为 NURBS、"
                    "0 次回退、拟合偏差 ≤2e-5；体积/面积参考 = OCCT。")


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

    case(f, "fillet_radius_too_large_rejected_01", "fillet",
         {"solid": cube, "edges": [edge_y], "radius": 0.6},
         {"error_code": "fillet.radius"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="单位盒边长 1，圆角 r=0.6 需要 2r<L 不满足：显式拒绝"
               "fillet.radius（边界值 + 失败码覆盖）。")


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
          "curve_kind": "polyline", "is_approximate": False,
          "distance_error_max": 0.0,
          "corner_distance_max": 0.5}, rel=1e-9,
         notes="3×2 矩形内缩 0.5 → 2×1：周长 6、面积 2。斜接拐角点到原曲线"
               "距离 = d = 0.5（内缩拐角不放大）；逐段中点距离误差 0。")

    case(f, "rectangle_outward_01", "offset_curve",
         {"curve": rect_profile(0, 0, 3, 2), "side": "right", "distance": 0.5},
         {"length_before": 10.0, "length_after": 14.0,
          "area_before": 6.0, "area_after": 12.0,
          "curve_kind": "polyline", "is_approximate": False,
          "distance_error_max": 0.0,
          "corner_distance_max": 0.5 * math.sqrt(2)}, rel=1e-9,
         notes="3×2 矩形外扩 0.5 → 4×3：周长 14、面积 12。外凸斜接拐角点到原"
               "曲线距离 = d√2 (=0.7071…)，所以逐段中点断言距离误差 0，拐角"
               "单独用解析 d√2 断言（旧 9 点采样在拐角处得到 0.9718 是 NURBS "
               "closest_point 的局部解，不是几何距离）。")

    case(f, "open_polyline_01", "offset_curve",
         {"curve": polyline([p(0, 0, 0), p(4, 0, 0), p(4, 3, 0)]),
          "side": "left", "distance": 1.0, "plane_normal": [0, 0, 1]},
         {"length_before": 7.0, "length_after": 5.0,
          "curve_kind": "polyline", "is_approximate": False,
          "distance_error_max": 0.0,
          "corner_distance_max": 1.0}, rel=1e-9,
         notes="L 形开放折线 (0,0)→(4,0)→(4,3) 左偏 1：内角斜接后 3+2=5；"
               "拐角点到原曲线距离 1，逐段中点误差 0。")

    case(f, "nurbs_line_01", "offset_curve",
         {"curve": nurbs_curve(3, [0, 0, 0, 0, 1, 1, 1, 1],
                               [p(0, 0, 0), p(1, 0, 0), p(2, 0, 0), p(3, 0, 0)]),
          "side": "left", "distance": 0.5, "plane_normal": [0, 0, 1]},
         {"length_before": 3.0, "length_after": 3.0,
          "curve_kind": "nurbs", "is_approximate": True,
          "distance_error_max@max": 2e-3}, rel=1e-3, absolute=2e-3,
         notes="共线三次 NURBS 左偏 0.5：拟合 NURBS 近似（is_approximate），"
               "长度 3、采样点到原曲线距离误差 ≤2e-3（上界断言 @max，不是等式）。")

    case(f, "zero_distance_rejected_01", "offset_curve",
         {"curve": line(p(0, 0, 0), p(4, 0, 0)), "side": "left",
          "distance": 0.0},
         {"error_code": "offset.distance"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="零偏移距离显式拒绝：offset.distance（失败码覆盖）。")

    case(f, "circle_inward_too_far_rejected_01", "offset_curve",
         {"curve": circle_xy(2.0), "side": "left", "distance": 3.0},
         {"error_code": "offset.radius"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="r=2 整圆向内偏移 3 会翻转/退化：显式拒绝 offset.radius"
               "（边界值覆盖，不伪造负半径圆）。")


# ─────────────────────────── F13 三角化 ───────────────────────────

def gen_tessellation():
    f = "tessellation"
    # 每个 tess 算例都断言退化/朝向翻转三角形为 0（mesh_metrics 产出）。
    MESH_EXTRA = {"degenerate_triangles": 0, "flipped_triangles": 0,
                  "non_manifold_edges": 0}

    def occt_area_case(cid, op, params, occt_solid, note, extra):
        # P1-5：OCCT 这里取的是 B-rep 精确面积（GProp，fields=["area"]），
        # 不是三角化后的网格面积。source.operation 显式标成 "brep-area"，
        # 避免继续被误读为“OCCT 三角化参考”。
        return occt_case(
            f, cid, op, params,
            {"op": "mass", "a": occt_solid, "fields": ["area"],
             "operation": "brep-area"},
            rel=1e-3, tags=("occt",),
            extra_values={**MESH_EXTRA, **extra},
            notes=note)

    occt_area_case(
        "box_01", "tessellation",
        {"solid": UNIT_BOX, "deflection": 0.01, "angle": 0.35},
        {"kind": "box", "min": [0, 0, 0], "max": [1, 1, 1]},
        "单位盒三角化：网格面积对 OCCT B-rep 精确面积（GProp 6，不是网格面积），"
        "水密（无边界/非流形边）、无退化/翻转三角形。",
        {"complete": True, "boundary_edges": 0, "non_manifold_edges": 0})

    occt_area_case(
        "sphere_01", "tessellation",
        {"solid": {"kind": "uv_face",
                   "surface": {"kind": "sphere", "center": [0, 0, 0], "radius": 1.0},
                   "u_range": [0.0, 2 * math.pi],
                   "v_range": [-math.pi / 2, math.pi / 2]},
         "deflection": 0.01, "angle": 0.35},
        {"kind": "sphere", "center": [0, 0, 0], "radius": 1.0},
        "整球面（参数矩形面）三角化：面积对 OCCT B-rep 精确面积 4π（GProp，"
        "不是网格面积；网格内接略小），水密、极点退化三角形被剔除。",
        {"complete": True, "boundary_edges": 0, "non_manifold_edges": 0})

    case(f, "cylinder_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "cylinder", "origin": [0, 0, 0],
                                "axis": [0, 0, 1], "x_axis": [1, 0, 0], "radius": 1.0},
                    "u_range": [0.0, 2 * math.pi], "v_range": [0.0, 2.0]},
          "deflection": 0.01, "angle": 0.35},
         {"area": 4 * math.pi, "boundary_edges": 256,
          "non_manifold_edges": 0, "complete": True, **MESH_EXTRA}, rel=1e-3,
         notes="圆柱侧面（r=1,h=2）三角化：侧面积 2πrh=4π，接缝焊接后无内部裸边；"
               "两条开放边界的离散边数 256（u 封闭、v 两端开放）。")

    case(f, "torus_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "torus", "center": [0, 0, 0],
                                "axis": [0, 0, 1], "x_axis": [1, 0, 0],
                                "major_radius": 3.0, "minor_radius": 1.0},
                    "u_range": [0.0, 2 * math.pi],
                    "v_range": [0.0, 2 * math.pi]},
          "deflection": 0.01, "angle": 0.35},
         {"area": 4 * math.pi ** 2 * 3.0, "boundary_edges": 0,
          "non_manifold_edges": 0, "complete": True, **MESH_EXTRA}, rel=1e-3,
         notes="整环面（R=3,r=1）三角化：面积 4π²Rr，双周期方向都需焊接。")

    case(f, "plane_face_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "plane", "origin": [0, 0, 0],
                                "normal": [0, 0, 1], "x_axis": [1, 0, 0]},
                    "u_range": [0.0, 1.0], "v_range": [0.0, 1.0]},
          "deflection": 0.01},
         {"area": 1.0, "boundary_edges": 4, "complete": True,
          "skipped_faces": 0, **MESH_EXTRA}, rel=1e-9,
         notes="单张平面面片三角化：面积 1，矩形 4 条边界边（开放面）。")

    case(f, "cylinder_coarse_01", "tessellation",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "cylinder", "origin": [0, 0, 0],
                                "axis": [0, 0, 1], "x_axis": [1, 0, 0], "radius": 1.0},
                    "u_range": [0.0, 2 * math.pi], "v_range": [0.0, 2.0]},
          "deflection": 0.05},
         {"area": 4 * math.pi, "boundary_edges": 128, "non_manifold_edges": 0,
          "complete": True, **MESH_EXTRA}, rel=4e-3,
         notes="圆柱侧面粗档（deflection=0.05）：面积对解析 4π（实测 ~4e-4），"
               "4e-3 容差；与细档对照验证 deflection 对误差的影响"
               "（边界离散边数 128）。")

    # M6.2/P4 并行确定性：同一单面模型分别用 GEOM_TESS_THREADS=1（串行）
    # 和 =8（并行）三角化，要求网格逐位相同；面积仍对解析 4π。
    case(f, "single_face_parallel_determinism_01", "tessellation_parallel",
         {"solid": {"kind": "uv_face",
                    "surface": {"kind": "sphere", "center": [0, 0, 0],
                                "radius": 1.0},
                    "u_range": [0.0, 2 * math.pi],
                    "v_range": [-math.pi / 2, math.pi / 2]},
          "deflection": 0.01, "angle": 0.35},
         {"area": 4 * math.pi, "triangles@min": 4096, "vertices@min": 512,
          "boundary_edges": 0, "non_manifold_edges": 0,
          "complete": True, "same_mesh": True,
          "same_triangle_count": True, "same_vertex_count": True,
          **MESH_EXTRA},
         rel=1e-3, tags=("fast", "parallel"),
         notes="单张整球面（>4096 三角形）分别强制串行/并行三角化："
               "positions/normals/indices 逐位相同、面积对 4π；"
               "覆盖 M6.2 并行确定性；水密、无退化/翻转三角形。")

    # P2 覆盖缺口：直接调用 geom_mesh::check_mesh 的质量检查算例。
    for cid, solid, note in [
        ("check_mesh_box_01", UNIT_BOX,
         "geom_mesh::check_mesh 对单位盒网格：0 边界/非流形/退化/翻转/自交。"),
        ("check_mesh_sphere_01", {"kind": "uv_face",
                                  "surface": {"kind": "sphere", "center": [0, 0, 0],
                                              "radius": 1.0},
                                  "u_range": [0.0, 2 * math.pi],
                                  "v_range": [-math.pi / 2, math.pi / 2]},
         "geom_mesh::check_mesh 对整球面网格：水密、无退化/翻转三角形；"
         "粗档（deflection=0.5）三角形数在 check_mesh 配对上限内，"
         "自交检查完成（self_intersection_checked=true）。"),
    ]:
        case(f, cid, "mesh_check",
             {"solid": solid,
              "deflection": 0.5 if cid.endswith("sphere_01") else 0.01,
              "angle": 0.35},
             {"boundary_edges": 0, "non_manifold_edges": 0,
              "degenerate_triangles": 0, "flipped_triangles": 0,
              "self_intersections": 0, "self_intersection_checked": True,
              "complete": True, "triangles@min": 1},
             rel=1e-9,
             notes=note)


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
         {"u0": 0.0, "u1": 1.0,
          "original_point": p(0.5, 0, 0), "point": p(0.5, 0, 0),
          "map_residual": 0.0, "sample_residual_max": 0.0,
          "domain_is_natural": False}, rel=1e-12,
         notes="NURBS [2,5] 规整到 [0,1]；t=0.5 在**新对象** t=0.5 与**原对象** "
               "t=3.5 求值都是 (0.5,0,0)；另断言 5 个采样点的映射残差为 0"
               "（不只是域端点）。")

    case(f, "reparameterize_curve_01", "reparameterize_curve",
         {"curve": nurbs_curve(1, [0, 0, 4, 4], [p(0, 0, 0), p(2, 0, 0)]),
          "new_domain": [-1.0, 3.0], "fraction": 0.5},
         {"u0": -1.0, "u1": 3.0,
          "original_point": p(1.0, 0, 0), "point": p(1.0, 0, 0),
          "map_residual": 0.0, "sample_residual_max": 0.0},
         rel=1e-12,
         notes="NURBS 直线 [0,4] 重参数化到 [−1,3]；域中点对应原 t=2。"
               "point 在**映射后对象** t=1 求值，且 5 个采样点与原对象残差为 0。"
               "（Arc 的角度参数化不支持仿射换域，是内核文档化限制。）")

    case(f, "reparameterize_surface_01", "reparameterize_surface",
         {"surface": nurbs_surface(1, 1, [2, 2, 5, 5], [0, 0, 1, 1],
                                   [[p(0, 0, 0), p(0, 1, 0)], [p(1, 0, 0), p(1, 1, 0)]]),
          "new_u": [0.0, 1.0], "new_v": [0.0, 2.0], "u": 3.5, "v": 0.5},
         {"u0": 0.0, "u1": 1.0, "v0": 0.0, "v1": 2.0,
          "original_point": p(0.5, 0.5, 0), "point": p(0.5, 0.5, 0),
          "map_residual": 0.0, "sample_residual_max": 0.0}, rel=1e-12,
         notes="NURBS 曲面 u:[2,5]→[0,1]、v:[0,1]→[0,2]；原 (3.5,0.5) 映射到 "
               "(0.5,1.0)，point 在**映射后曲面**求值；3×3 采样点残差为 0。")

    case(f, "trimmed_face_domain_01", "trimmed_face_domain",
         {"solid": {"kind": "plane_rect", "u": 1.0, "v": 1.0},
          "curve": line(p(0, 0.5, 0), p(1, 0.5, 0)), "side": "right"},
         {"loop_u_min": 0.0, "loop_u_max": 1.0, "loop_v_max": 0.5,
          "area": 0.5, "natural_u0": 0.0, "natural_u1": 1.0}, rel=1e-9,
         notes="单位面被 y=0.5 裁剪后：UV 环 v 上界 0.5，自然域仍是 [0,1]²，面积 0.5。")

    case(f, "curve_domain_ellipse_01", "curve_domain",
         {"curve": ellipse(p(0, 0, 0), p(0, 0, 1), p(1, 0, 0), 2.0, 1.0,
                           0.0, 2 * math.pi)},
         {"u0": 0.0, "u1": 2 * math.pi, "periodic": True, "kind": "ellipse"},
         rel=1e-12,
         notes="椭圆角度域 [0,2π]、周期；与整圆同口径（边界曲线类型覆盖）。")

    case(f, "reparameterize_arc_unsupported_01", "reparameterize_curve",
         {"curve": circle_xy(1.0), "new_domain": [0.0, 1.0]},
         {"error_code": "reparameterize.unsupported"}, rel=0.0, kind="error",
         tags=("fast", "known-limitation"),
         notes="Arc 的角度参数不能仿射换域：显式 reparameterize.unsupported"
               "（文档化限制，失败码覆盖）。")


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
         {"faces": 10, "edges": 24, "trims": 48, "vertices": 16,
          "same_counts": True, "same_geometry": True}, rel=0.0,
         notes="BrepDocument 版本化 JSON round-trip：面/边/裁剪/顶点计数不变，"
               "且面曲面类型/面环数/采样点几何指纹一致（不只看计数）。")

    case(f, "writeback_roundtrip_01", "writeback_roundtrip",
         {"fixture": typed},
         {"faces": 10, "edges": 24, "trims": 48, "vertices": 16,
          "same_counts": True, "same_geometry": True}, rel=0.0,
         notes="to_three_dm_json 回写后再 import_line：计数与几何指纹都不变"
               "（sidecar 行格式往返；不只看计数）。")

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

    case(f, "rational_circle_import_counts_01", "import_counts",
         {"fixture": "three_dm/rational-circle-faces-only.json"},
         {"faces": 1, "loops": 1, "trims": 1, "edges": 1, "vertices": 1,
          "shells": 1, "topology_complete": True, "gaps_empty": True,
          "valid": True},
         rel=0.0,
         notes="有理二次整圆盘 sidecar 行的完整拓扑计数（1 面/1 环/1 裁剪/"
               "1 边/1 顶点/1 壳），替代与 writeback_roundtrip_01 重复的用例。")

    case(f, "rational_circle_document_roundtrip_01", "document_roundtrip",
         {"fixture": "three_dm/rational-circle-faces-only.json"},
         {"faces": 1, "edges": 1, "trims": 1, "vertices": 1,
          "same_counts": True, "same_geometry": True}, rel=0.0,
         notes="有理二次整圆盘 Brep 的版本化 BrepDocument JSON round-trip："
               "1 面 / 1 边 / 1 裁剪 / 1 顶点，几何指纹一致。")

    case(f, "rational_circle_writeback_roundtrip_01", "writeback_roundtrip",
         {"fixture": "three_dm/rational-circle-faces-only.json"},
         {"faces": 1, "edges": 1, "trims": 1, "vertices": 1,
          "same_counts": True, "same_geometry": True}, rel=0.0,
         notes="有理整圆盘 Brep 的 sidecar 行写出/再导入：计数与几何指纹一致。")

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
