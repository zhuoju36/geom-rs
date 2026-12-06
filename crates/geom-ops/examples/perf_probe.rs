//! 性能剖析探针（**只测量，不修改几何算法**）。
//!
//! 覆盖：`cap_boundaries`（拉伸圆柱开口加盖）、`pipe_curve`（跑道形复合闭合轨道
//! r=0.5）、`sew_faces`（拆散盒/棱柱重新缝合）、`solid_volume` / `solid_area`
//! （球/环）。几何全部用 geom-ops 公共 API 现场构造，输入与 `tests/corpus`
//! 中的 `sew_cap.cap_extruded_cylinder_01`、`pipe.stadium_rail_01` 同口径。
//!
//! 输出两类信息：
//! - 人类可读的时间/分配/拓扑规模表；
//! - `RESULT key=value ...` 机读行（供 `/tmp` 脚本转 JSON，不写仓库文件）。
//!
//! 用法（同机 release，warm-up 后取多次中位）：
//!
//! ```sh
//! cargo run --release -p geom-ops --example perf_probe -- --iters 5 --warmup 1
//! cargo run --release -p geom-ops --example perf_probe -- --case cap --tolerance-sweep
//! cargo run --release -p geom-ops --example perf_probe -- --case pipe --pipe-scaling
//! ```
//!
//! 全局分配器换成计数分配器统计每次调用的分配次数/字节；计数只做原子加，不开箱，
//! 对时间的影响在报告里注明。**不改 `Cargo.toml`、不改 `src`。**

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use geom_core::brep::Brep;
use geom_core::curve::{ArcCurve, Curve, LineCurve, PolyCurve, PolylineCurve};
use geom_core::math::{Point3, Vec3};
use geom_core::surface::{NurbsSurface, Surface};
use geom_nurbs::{evaluate_surface, surface_derivatives};
use geom_ops::{
    cap_boundaries, extrude_solid, extrude_surface, naked_edges, pipe_curve, revolve_solid,
    revolve_surface, sew_faces, solid_area, solid_volume, CapOptions, PipeOptions,
};

/* ═════════════════════════ 计数分配器 ═════════════════════════ */

struct CountingAllocator;

static ALLOC_COUNT: AtomicU64 = AtomicU64::new(0);
static ALLOC_BYTES: AtomicU64 = AtomicU64::new(0);
static REALLOC_COUNT: AtomicU64 = AtomicU64::new(0);

unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        ALLOC_COUNT.fetch_add(1, Ordering::Relaxed);
        ALLOC_BYTES.fetch_add(layout.size() as u64, Ordering::Relaxed);
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        REALLOC_COUNT.fetch_add(1, Ordering::Relaxed);
        ALLOC_BYTES.fetch_add(
            new_size.saturating_sub(layout.size()) as u64,
            Ordering::Relaxed,
        );
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[global_allocator]
static GLOBAL: CountingAllocator = CountingAllocator;

#[derive(Clone, Copy, Debug, Default)]
struct AllocDelta {
    allocs: u64,
    bytes: u64,
    reallocs: u64,
}

fn alloc_snapshot() -> (u64, u64, u64) {
    (
        ALLOC_COUNT.load(Ordering::Relaxed),
        ALLOC_BYTES.load(Ordering::Relaxed),
        REALLOC_COUNT.load(Ordering::Relaxed),
    )
}

fn alloc_delta(before: (u64, u64, u64)) -> AllocDelta {
    let after = alloc_snapshot();
    AllocDelta {
        allocs: after.0 - before.0,
        bytes: after.1 - before.1,
        reallocs: after.2 - before.2,
    }
}

/* ═════════════════════════ 统计 ═════════════════════════ */

#[derive(Clone, Debug, Default)]
struct Stats {
    samples_ms: Vec<f64>,
}

impl Stats {
    fn push(&mut self, duration: Duration) {
        self.samples_ms.push(duration.as_secs_f64() * 1e3);
    }

    fn sorted(&self) -> Vec<f64> {
        let mut values = self.samples_ms.clone();
        values.sort_by(|a, b| a.partial_cmp(b).unwrap());
        values
    }

    fn median(&self) -> f64 {
        let values = self.sorted();
        if values.is_empty() {
            return f64::NAN;
        }
        let mid = values.len() / 2;
        if values.len() % 2 == 0 {
            0.5 * (values[mid - 1] + values[mid])
        } else {
            values[mid]
        }
    }

    fn min(&self) -> f64 {
        self.sorted().first().copied().unwrap_or(f64::NAN)
    }

    fn max(&self) -> f64 {
        self.sorted().last().copied().unwrap_or(f64::NAN)
    }
}

/// 把一个闭包跑 `warmup` 次预热、`iters` 次计时，返回中位/最小/最大（毫秒）。
fn bench_ms(warmup: usize, iters: usize, mut body: impl FnMut()) -> Stats {
    for _ in 0..warmup {
        body();
    }
    let mut stats = Stats::default();
    for _ in 0..iters {
        let start = Instant::now();
        body();
        stats.push(start.elapsed());
    }
    stats
}

fn report(phase: &str, stats: &Stats, alloc: Option<AllocDelta>) {
    let alloc_text = match alloc {
        Some(alloc) => format!(
            "allocs={} alloc_bytes={} reallocs={}",
            alloc.allocs, alloc.bytes, alloc.reallocs
        ),
        None => "allocs=? alloc_bytes=? reallocs=?".to_string(),
    };
    println!(
        "RESULT phase={phase} iters={} median_ms={:.3} min_ms={:.3} max_ms={:.3} {alloc_text}",
        stats.samples_ms.len(),
        stats.median(),
        stats.min(),
        stats.max()
    );
}

/* ═════════════════════════ 几何构造（与 corpus 同口径） ═════════════════════════ */

/// `sew_cap.cap_extruded_cylinder_01`：整圆拉伸出的**开口**圆柱面。
fn open_cylinder(radius: f64, height: f64) -> Brep {
    use std::f64::consts::TAU;
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    extrude_surface(&profile, Vec3::new(0.0, 0.0, height)).expect("开口圆柱面构造失败")
}

/// `pipe.stadium_rail_01`：跑道形闭合复合轨道（2 直线 + 2 半圆，圆弧半径 3）。
fn stadium_rail(arc_radius: f64) -> Curve {
    use std::f64::consts::{FRAC_PI_2, PI};
    let half = arc_radius;
    let segments = vec![
        Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(0.0, -half, 0.0),
            end: Point3::new(half, -half, 0.0),
        }),
        Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::new(half, 0.0, 0.0),
            radius: half,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: -FRAC_PI_2,
            end_angle: FRAC_PI_2,
        }),
        Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(half, half, 0.0),
            end: Point3::new(0.0, half, 0.0),
        }),
        Curve::Arc(ArcCurve {
            reversed: false,
            center: Point3::ORIGIN,
            radius: half,
            normal: Vec3::Z,
            x_axis: Vec3::X,
            start_angle: FRAC_PI_2,
            end_angle: PI + FRAC_PI_2,
        }),
    ];
    Curve::PolyCurve(PolyCurve::new(segments, Vec::new()).expect("跑道轨道构造失败"))
}

/// 闭合正多边形棱柱（用 extrude_solid，输出水密实体；仅保留作对照，可删）。
#[allow(dead_code)]
fn prism(sides: usize, radius: f64, height: f64) -> Brep {
    use std::f64::consts::TAU;
    let points: Vec<Point3> = (0..sides)
        .map(|index| {
            let angle = TAU * index as f64 / sides as f64;
            Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0)
        })
        .collect();
    let profile = Curve::Polyline(PolylineCurve {
        reversed: false,
        points,
        closed: true,
    });
    extrude_solid(&profile, Vec3::new(0.0, 0.0, height)).expect("棱柱构造失败")
}

/// 球面：半圆母线绕 Z 轴整周旋转（`revolve_surface`，开放曲面；面积可用，
/// 体积需要闭合实体，geom-ops 公共 API 无解析球实体构造器，报告里单独注明）。
fn sphere_surface(radius: f64) -> Brep {
    use std::f64::consts::FRAC_PI_2;
    // normal = Y ⇒ 局部 y 轴 = Y×X = -Z，θ∈[-π/2,π/2] 即从北极到南极。
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius,
        normal: Vec3::Y,
        x_axis: Vec3::X,
        start_angle: -FRAC_PI_2,
        end_angle: FRAC_PI_2,
    });
    revolve_surface(&profile, Point3::ORIGIN, Vec3::Z, std::f64::consts::TAU).expect("球面构造失败")
}

/// 环：圆母线（圆心在 (R,0,0)）绕 Z 轴整周旋转。
fn torus_solid(major: f64, minor: f64) -> Brep {
    use std::f64::consts::TAU;
    let profile = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::new(major, 0.0, 0.0),
        radius: minor,
        normal: Vec3::Y,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: TAU,
    });
    revolve_solid(&profile, Point3::ORIGIN, Vec3::Z, TAU).expect("环构造失败")
}

/* ═════════════════════════ 拓扑规模统计 ═════════════════════════ */

#[derive(Debug, Default)]
struct Topology {
    faces: usize,
    shells: usize,
    surfaces: usize,
    curves: usize,
    edges: usize,
    trims: usize,
    loops: usize,
    vertices: usize,
    polyline_curve_points: usize,
    nurbs_curve_control_points: usize,
    polyline_curves: usize,
    nurbs_curves: usize,
    analytic_curves: usize,
    nurbs_surface_grids: Vec<(usize, usize)>,
    max_trim_loop: usize,
}

fn curve_point_count(curve: &Curve) -> (usize, bool, bool) {
    match curve {
        Curve::Line(_) => (2, false, false),
        Curve::Arc(_) => (0, false, true),
        Curve::Ellipse(_) => (0, false, true),
        Curve::Polyline(polyline) => (polyline.points.len(), true, false),
        Curve::PolyCurve(polycurve) => {
            let mut count = 0;
            for segment in &polycurve.segments {
                count += curve_point_count(segment).0;
            }
            (count, true, false)
        }
        Curve::Nurbs(nurbs) => (nurbs.control_points.len(), false, true),
    }
}

fn topology(brep: &Brep) -> Topology {
    let mut topo = Topology {
        faces: brep.faces.len(),
        shells: brep.shells.len(),
        surfaces: brep.surfaces.len(),
        curves: brep.curves.len(),
        edges: brep.edges.len(),
        trims: brep.trims.len(),
        loops: brep.loops.len(),
        vertices: brep.vertices.len(),
        ..Default::default()
    };
    for curve in &brep.curves {
        let (points, polyline, analytic) = curve_point_count(curve);
        if polyline {
            topo.polyline_curves += 1;
            topo.polyline_curve_points += points;
        } else if analytic {
            if matches!(curve, Curve::Nurbs(_)) {
                topo.nurbs_curves += 1;
                topo.nurbs_curve_control_points += points;
            } else {
                topo.analytic_curves += 1;
            }
        }
    }
    for surface in &brep.surfaces {
        if let Surface::Nurbs(nurbs) = surface {
            topo.nurbs_surface_grids
                .push((nurbs.control_count_u(), nurbs.control_count_v()));
        }
    }
    for loop_ in &brep.loops {
        for trim in &loop_.trims {
            if *trim >= brep.trims.len() {
                continue;
            }
            if let Some(curve_2d) = brep.trims[*trim].curve_2d {
                if let Some(curve) = brep.curves.get(curve_2d) {
                    topo.max_trim_loop = topo.max_trim_loop.max(curve_point_count(curve).0);
                }
            }
        }
    }
    topo
}

fn print_topology(label: &str, topo: &Topology) {
    println!(
        "TOPO {label} faces={} shells={} surfaces={} curves={} edges={} trims={} loops={} vertices={}",
        topo.faces,
        topo.shells,
        topo.surfaces,
        topo.curves,
        topo.edges,
        topo.trims,
        topo.loops,
        topo.vertices
    );
    println!(
        "TOPO {label} polyline_curves={} polyline_points={} nurbs_curves={} nurbs_control_points={} analytic_curves={} max_trim_polyline_points={} nurbs_surface_grids={:?}",
        topo.polyline_curves,
        topo.polyline_curve_points,
        topo.nurbs_curves,
        topo.nurbs_curve_control_points,
        topo.analytic_curves,
        topo.max_trim_loop,
        topo.nurbs_surface_grids
    );
}

/* ═════════════════════════ 各场景 ═════════════════════════ */

struct Config {
    iters: usize,
    warmup: usize,
}

fn probe_cap(config: &Config) {
    println!("--- cap_boundaries：拉伸圆柱开口加盖（r=2, h=5, corpus cap_extruded_cylinder_01）");

    // 构造
    let before = alloc_snapshot();
    let construct = bench_ms(1, config.iters, || {
        let brep = open_cylinder(2.0, 5.0);
        std::hint::black_box(&brep);
    });
    let construct_alloc = alloc_delta(before);
    report(
        "cap.construct_open_surface",
        &construct,
        Some(construct_alloc),
    );

    let open = open_cylinder(2.0, 5.0);
    print_topology("cap.open", &topology(&open));
    println!("INFO cap.open_naked_edges={}", naked_edges(&open).len());

    // 封盖
    let before = alloc_snapshot();
    let mut last: Option<Brep> = None;
    let cap = bench_ms(config.warmup, config.iters, || {
        last = Some(cap_boundaries(&open, CapOptions::new(1e-6)).expect("封盖失败"));
    });
    let cap_alloc = alloc_delta(before);
    report("cap.cap_boundaries", &cap, Some(cap_alloc));
    let capped = last.expect("至少跑一次");
    print_topology("cap.capped", &topology(&capped));

    // 收尾阶段（封盖内部也做这三件事，这里单独量成本）
    let validate = bench_ms(1, config.iters.max(3), || {
        let brep = capped.clone();
        brep.validate().expect("validate 失败");
    });
    report("cap.external_validate", &validate, None);

    let volume = bench_ms(1, config.iters.max(3), || {
        let value = solid_volume(&capped, 1e-9).expect("volume 失败");
        std::hint::black_box(value);
    });
    report("cap.solid_volume_1e-9", &volume, None);

    let area = bench_ms(1, config.iters.max(3), || {
        let value = solid_area(&capped, 1e-9).expect("area 失败");
        std::hint::black_box(value);
    });
    report("cap.solid_area_1e-9", &area, None);

    let volume_loose = bench_ms(1, config.iters.max(3), || {
        let value = solid_volume(&capped, 1e-6).expect("volume 失败");
        std::hint::black_box(value);
    });
    report("cap.solid_volume_1e-6", &volume_loose, None);

    let area_loose = bench_ms(1, config.iters.max(3), || {
        let value = solid_area(&capped, 1e-6).expect("area 失败");
        std::hint::black_box(value);
    });
    report("cap.solid_area_1e-6", &area_loose, None);

    let naked = bench_ms(1, config.iters.max(3), || {
        let value = naked_edges(&capped);
        std::hint::black_box(value.len());
    });
    report("cap.external_naked_edges", &naked, None);
}

fn probe_cap_tolerance_sweep() {
    println!("--- cap 容差扫描（同一开口圆柱，封盖容差 1e-3 → 1e-9；cap 内部采样弦高 = tol*1e-3）");
    let open = open_cylinder(2.0, 5.0);
    for exponent in [3i32, 4, 5, 6, 7, 8, 9] {
        let tolerance = 10f64.powi(-exponent);
        let start = Instant::now();
        let result = std::panic::catch_unwind(|| cap_boundaries(&open, CapOptions::new(tolerance)));
        let elapsed = start.elapsed();
        match result {
            Ok(Ok(capped)) => {
                let topo = topology(&capped);
                let volume = solid_volume(&capped, 1e-9).unwrap_or(f64::NAN);
                let area = solid_area(&capped, 1e-9).unwrap_or(f64::NAN);
                println!(
                    "SWEEP cap tolerance={tolerance:.0e} ms={:.3} faces={} curves={} polyline_points={} nurbs_control_points={} max_trim_points={} volume={volume:.12} area={area:.12}",
                    elapsed.as_secs_f64() * 1e3,
                    topo.faces,
                    topo.curves,
                    topo.polyline_curve_points,
                    topo.nurbs_curve_control_points,
                    topo.max_trim_loop
                );
            }
            Ok(Err(error)) => println!(
                "SWEEP cap tolerance={tolerance:.0e} ms={:.3} error={}",
                elapsed.as_secs_f64() * 1e3,
                error.code
            ),
            Err(_) => println!(
                "SWEEP cap tolerance={tolerance:.0e} ms={:.3} panic",
                elapsed.as_secs_f64() * 1e3
            ),
        }
    }
}

fn probe_pipe(config: &Config) {
    println!("--- pipe_curve：跑道形闭合轨道（2 直线 + 2 半圆 r=3，管半径 0.5，corpus pipe.stadium_rail_01）");
    let rail = stadium_rail(3.0);
    let options = PipeOptions::new();

    let before = alloc_snapshot();
    let mut last: Option<Brep> = None;
    let pipe = bench_ms(config.warmup, config.iters, || {
        last = Some(pipe_curve(&rail, 0.5, &options).expect("管道构造失败"));
    });
    let pipe_alloc = alloc_delta(before);
    report("pipe.pipe_curve_stadium", &pipe, Some(pipe_alloc));
    let brep = last.expect("至少跑一次");
    print_topology("pipe.stadium", &topology(&brep));

    let volume = bench_ms(1, config.iters.max(3), || {
        let value = solid_volume(&brep, 1e-8).expect("volume 失败");
        std::hint::black_box(value);
    });
    report("pipe.solid_volume_1e-8", &volume, None);

    let area = bench_ms(1, config.iters.max(3), || {
        let value = solid_area(&brep, 1e-8).expect("area 失败");
        std::hint::black_box(value);
    });
    report("pipe.solid_area_1e-8", &area, None);

    let validate = bench_ms(1, config.iters.max(3), || {
        brep.validate().expect("validate 失败");
    });
    report("pipe.external_validate", &validate, None);

    let before = alloc_snapshot();
    let _ = solid_volume(&brep, 1e-8).expect("volume 失败");
    let volume_alloc = alloc_delta(before);
    let before = alloc_snapshot();
    let _ = solid_area(&brep, 1e-8).expect("area 失败");
    let area_alloc = alloc_delta(before);
    println!(
        "ALLOC pipe.solid_volume_1e-8 allocs={} bytes={}",
        volume_alloc.allocs, volume_alloc.bytes
    );
    println!(
        "ALLOC pipe.solid_area_1e-8 allocs={} bytes={}",
        area_alloc.allocs, area_alloc.bytes
    );

    // 量纲：同一 NURBS 管道在不同积分容差下的耗时/值（vs 解析 V/A）。
    for tolerance in [1e-4f64, 1e-5, 1e-6, 1e-7, 1e-8] {
        let volume = bench_ms(1, 2, || {
            let value = solid_volume(&brep, tolerance).expect("volume 失败");
            std::hint::black_box(value);
        });
        let area = bench_ms(1, 2, || {
            let value = solid_area(&brep, tolerance).expect("area 失败");
            std::hint::black_box(value);
        });
        println!(
            "SWEEP pipe_metric tolerance={tolerance:.0e} volume_median_ms={:.3} area_median_ms={:.3} volume={:.9} area={:.9}",
            volume.median(),
            area.median(),
            solid_volume(&brep, tolerance).unwrap_or(f64::NAN),
            solid_area(&brep, tolerance).unwrap_or(f64::NAN)
        );
    }

    // 对比：解析路径（直线 rail → 圆柱，圆 rail → 环面）不做采样
    let line = Curve::Line(LineCurve {
        reversed: false,
        start: Point3::new(0.0, 0.0, 0.0),
        end: Point3::new(0.0, 0.0, 10.0),
    });
    let before = alloc_snapshot();
    let straight = bench_ms(1, config.iters.max(3), || {
        let brep = pipe_curve(&line, 0.5, &options).expect("直线管失败");
        std::hint::black_box(&brep);
    });
    report(
        "pipe.pipe_curve_straight_analytic",
        &straight,
        Some(alloc_delta(before)),
    );

    let circle = Curve::Arc(ArcCurve {
        reversed: false,
        center: Point3::ORIGIN,
        radius: 3.0,
        normal: Vec3::Z,
        x_axis: Vec3::X,
        start_angle: 0.0,
        end_angle: std::f64::consts::TAU,
    });
    let before = alloc_snapshot();
    let torus = bench_ms(1, config.iters.max(3), || {
        let brep = pipe_curve(&circle, 0.5, &options).expect("环面管失败");
        std::hint::black_box(&brep);
    });
    report(
        "pipe.pipe_curve_circle_analytic",
        &torus,
        Some(alloc_delta(before)),
    );

    // 开放跑道（arc 半径 3，首段直线起始点与末段不闭合）→ 2 端盖
    let open_segments = match &rail {
        Curve::PolyCurve(polycurve) => polycurve.segments.clone(),
        _ => unreachable!(),
    };
    let open_rail = Curve::PolyCurve(
        PolyCurve::new(open_segments.into_iter().take(3).collect(), Vec::new())
            .expect("开放轨道失败"),
    );
    let before = alloc_snapshot();
    let open_pipe = bench_ms(1, config.iters.max(3), || {
        let brep = pipe_curve(&open_rail, 0.5, &options).expect("开放管道失败");
        std::hint::black_box(&brep);
    });
    report(
        "pipe.pipe_curve_open_3seg",
        &open_pipe,
        Some(alloc_delta(before)),
    );
}

fn probe_pipe_scaling(config: &Config) {
    println!("--- pipe 站数/规模扫描（圆弧半径 3→6→12，管半径 0.5；弦高 = scale*2e-4）");
    use std::f64::consts::{FRAC_PI_2, PI};
    for arc_radius in [1.0f64, 3.0, 6.0, 12.0] {
        let half = arc_radius;
        let segments = vec![
            Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(0.0, -half, 0.0),
                end: Point3::new(half, -half, 0.0),
            }),
            Curve::Arc(ArcCurve {
                reversed: false,
                center: Point3::new(half, 0.0, 0.0),
                radius: half,
                normal: Vec3::Z,
                x_axis: Vec3::X,
                start_angle: -FRAC_PI_2,
                end_angle: FRAC_PI_2,
            }),
            Curve::Line(LineCurve {
                reversed: false,
                start: Point3::new(half, half, 0.0),
                end: Point3::new(0.0, half, 0.0),
            }),
            Curve::Arc(ArcCurve {
                reversed: false,
                center: Point3::ORIGIN,
                radius: half,
                normal: Vec3::Z,
                x_axis: Vec3::X,
                start_angle: FRAC_PI_2,
                end_angle: PI + FRAC_PI_2,
            }),
        ];
        let rail = Curve::PolyCurve(PolyCurve::new(segments, Vec::new()).expect("轨道失败"));
        let stats = bench_ms(1, config.iters.max(2), || {
            let brep = pipe_curve(&rail, 0.5, &PipeOptions::new()).expect("管道失败");
            std::hint::black_box(&brep);
        });
        let brep = pipe_curve(&rail, 0.5, &PipeOptions::new()).expect("管道失败");
        let topo = topology(&brep);
        let grid = topo
            .nurbs_surface_grids
            .iter()
            .map(|(u, v)| format!("{u}x{v}"))
            .collect::<Vec<_>>()
            .join("+");
        println!(
            "SCALING pipe arc_radius={arc_radius} median_ms={:.3} faces={} nurbs_grid={} polyline_points={}",
            stats.median(),
            topo.faces,
            if grid.is_empty() { "none".to_string() } else { grid },
            topo.polyline_curve_points
        );
    }
}

fn probe_metrics(config: &Config) {
    println!("--- solid_volume / solid_area：环（R=2, r=0.5，revolve_solid）与球面（r=1，revolve_surface）");
    let torus = torus_solid(2.0, 0.5);
    let sphere = sphere_surface(1.0);
    print_topology("metrics.torus", &topology(&torus));
    print_topology("metrics.sphere_surface", &topology(&sphere));

    for tolerance in [1e-3f64, 1e-6, 1e-9] {
        let volume = bench_ms(1, config.iters.max(3), || {
            let value = solid_volume(&torus, tolerance).expect("torus volume 失败");
            std::hint::black_box(value);
        });
        report(
            &format!("metrics.torus_volume_{tolerance:.0e}"),
            &volume,
            None,
        );
        let area = bench_ms(1, config.iters.max(3), || {
            let value = solid_area(&torus, tolerance).expect("torus area 失败");
            std::hint::black_box(value);
        });
        report(&format!("metrics.torus_area_{tolerance:.0e}"), &area, None);
        let area = bench_ms(1, config.iters.max(3), || {
            let value = solid_area(&sphere, tolerance).expect("sphere area 失败");
            std::hint::black_box(value);
        });
        report(&format!("metrics.sphere_area_{tolerance:.0e}"), &area, None);
    }
}

/* ═════════════════════════ 手搓平面面片（sew 输入；不依赖 geom-adv） ═════════════════════════ */

/// 一张平面面片（1 face / n edges / n trims / n vertices）的独立 Brep。
///
/// 点列按 `normal` 方向看逆时针给出；相邻面片共享边的 3D 方向自动相反，
/// 满足 `sew_faces` 的方向要求。只是把 corpus `explode(box)` 的输入显式摆出来。
fn planar_face(points: &[Point3], normal: Vec3) -> Brep {
    assert!(points.len() >= 3);
    let normal = normal.normalized().expect("法向退化");
    let x_axis = {
        let direction = points[1] - points[0];
        (direction - normal * normal.dot(direction))
            .normalized()
            .expect("面片首边退化")
    };
    let y_axis = normal.cross(x_axis);
    let origin = points[0];
    let mut brep = Brep::new(1e-9);
    brep.flags.topology_complete = true;
    brep.surfaces
        .push(Surface::Plane(geom_core::surface::PlaneSurface {
            origin,
            normal,
            x_axis,
        }));
    let mut trims = Vec::with_capacity(points.len());
    let mut vertex_indices = Vec::with_capacity(points.len());
    for point in points {
        let index = brep.vertices.len();
        brep.vertices.push(geom_core::brep::Vertex {
            point: *point,
            tolerance: brep.tolerance,
        });
        vertex_indices.push(index);
    }
    for index in 0..points.len() {
        let start = points[index];
        let end = points[(index + 1) % points.len()];
        let curve_3d = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start,
            end,
        }));
        let edge = brep.edges.len();
        brep.edges.push(geom_core::brep::Edge {
            curve: curve_3d,
            vertex_start: Some(vertex_indices[index]),
            vertex_end: Some(vertex_indices[(index + 1) % points.len()]),
            tolerance: brep.tolerance,
            domain: None,
        });
        let uv = |point: Point3| {
            let relative = point - origin;
            [relative.dot(x_axis), relative.dot(y_axis), 0.0]
        };
        let curve_2d = brep.curves.len();
        brep.curves.push(Curve::Line(LineCurve {
            reversed: false,
            start: Point3::new(uv(start)[0], uv(start)[1], 0.0),
            end: Point3::new(uv(end)[0], uv(end)[1], 0.0),
        }));
        let trim = brep.trims.len();
        brep.trims.push(geom_core::brep::Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(curve_3d),
            edge: Some(edge),
            reversed: false,
            tolerance: 1e-9,
            start: None,
            end: None,
        });
        trims.push(trim);
    }
    let loop_index = brep.loops.len();
    brep.loops.push(geom_core::brep::Loop {
        kind: geom_core::brep::LoopKind::Outer,
        trims,
    });
    brep.faces.push(geom_core::brep::Face {
        surface: 0,
        loops: vec![loop_index],
        reversed: false,
    });
    brep.ensure_face_attributes();
    brep
}

/// 2×2×2 盒子的 6 张平面面片（外法向 + 逆时针）。
fn box_parts(min: Point3, size: f64) -> Vec<Brep> {
    let (x, y, z) = (min.x, min.y, min.z);
    let s = size;
    let p = |a: f64, b: f64, c: f64| Point3::new(x + a, y + b, z + c);
    let z_axis = Vec3::Z;
    let y_axis = Vec3::Y;
    let x_axis = Vec3::X;
    vec![
        // +Z
        planar_face(
            &[p(0.0, 0.0, s), p(s, 0.0, s), p(s, s, s), p(0.0, s, s)],
            z_axis,
        ),
        // -Z
        planar_face(
            &[
                p(0.0, 0.0, 0.0),
                p(0.0, s, 0.0),
                p(s, s, 0.0),
                p(s, 0.0, 0.0),
            ],
            -z_axis,
        ),
        // +X
        planar_face(
            &[p(s, 0.0, 0.0), p(s, s, 0.0), p(s, s, s), p(s, 0.0, s)],
            x_axis,
        ),
        // -X
        planar_face(
            &[
                p(0.0, 0.0, 0.0),
                p(0.0, 0.0, s),
                p(0.0, s, s),
                p(0.0, s, 0.0),
            ],
            -x_axis,
        ),
        // +Y
        planar_face(
            &[p(0.0, s, 0.0), p(0.0, s, s), p(s, s, s), p(s, s, 0.0)],
            y_axis,
        ),
        // -Y
        planar_face(
            &[
                p(0.0, 0.0, 0.0),
                p(s, 0.0, 0.0),
                p(s, 0.0, s),
                p(0.0, 0.0, s),
            ],
            -y_axis,
        ),
    ]
}

/// 两半盒：沿 z=1 切开，下半（缺顶面）5 面 + 上半（缺底面）5 面；缝合后是 2×2×2 盒。
fn two_half_box_parts() -> Vec<Brep> {
    let s = 2.0;
    let mid = 1.0;
    let p = |a: f64, b: f64, c: f64| Point3::new(a, b, c);
    let z_axis = Vec3::Z;
    let y_axis = Vec3::Y;
    let x_axis = Vec3::X;
    vec![
        // ── 下半 [0,1]：底面 + 四个侧面（顶面开口） ──
        planar_face(
            &[
                p(0.0, 0.0, 0.0),
                p(0.0, s, 0.0),
                p(s, s, 0.0),
                p(s, 0.0, 0.0),
            ],
            -z_axis,
        ),
        planar_face(
            &[p(s, 0.0, 0.0), p(s, s, 0.0), p(s, s, mid), p(s, 0.0, mid)],
            x_axis,
        ),
        planar_face(
            &[
                p(0.0, 0.0, 0.0),
                p(0.0, 0.0, mid),
                p(0.0, s, mid),
                p(0.0, s, 0.0),
            ],
            -x_axis,
        ),
        planar_face(
            &[p(0.0, s, 0.0), p(0.0, s, mid), p(s, s, mid), p(s, s, 0.0)],
            y_axis,
        ),
        planar_face(
            &[
                p(0.0, 0.0, 0.0),
                p(s, 0.0, 0.0),
                p(s, 0.0, mid),
                p(0.0, 0.0, mid),
            ],
            -y_axis,
        ),
        // ── 上半 [1,2]：顶面 + 四个侧面（底面开口） ──
        planar_face(
            &[p(0.0, 0.0, s), p(s, 0.0, s), p(s, s, s), p(0.0, s, s)],
            z_axis,
        ),
        planar_face(
            &[p(s, 0.0, mid), p(s, s, mid), p(s, s, s), p(s, 0.0, s)],
            x_axis,
        ),
        planar_face(
            &[
                p(0.0, 0.0, mid),
                p(0.0, 0.0, s),
                p(0.0, s, s),
                p(0.0, s, mid),
            ],
            -x_axis,
        ),
        planar_face(
            &[p(0.0, s, mid), p(0.0, s, s), p(s, s, s), p(s, s, mid)],
            y_axis,
        ),
        planar_face(
            &[
                p(0.0, 0.0, mid),
                p(s, 0.0, mid),
                p(s, 0.0, s),
                p(0.0, 0.0, s),
            ],
            -y_axis,
        ),
    ]
}

/// 正 n 棱柱：2 个 n 边形盖 + n 个侧面，共 n+2 张独立平面面片。
fn prism_parts(sides: usize, radius: f64, height: f64) -> Vec<Brep> {
    use std::f64::consts::TAU;
    let ring: Vec<Point3> = (0..sides)
        .map(|index| {
            let angle = TAU * index as f64 / sides as f64;
            Point3::new(radius * angle.cos(), radius * angle.sin(), 0.0)
        })
        .collect();
    let top: Vec<Point3> = ring.iter().map(|point| *point + Vec3::Z * height).collect();
    let mut parts = Vec::with_capacity(sides + 2);
    let mut bottom_reversed = ring.clone();
    bottom_reversed.reverse();
    parts.push(planar_face(&bottom_reversed, -Vec3::Z));
    parts.push(planar_face(&top, Vec3::Z));
    for index in 0..sides {
        let next = (index + 1) % sides;
        let (a, b) = (ring[index], ring[next]);
        let (ta, tb) = (top[index], top[next]);
        let outward = {
            let direction = b - a;
            let normal = direction.cross(Vec3::Z);
            normal.normalized().expect("侧面法向退化")
        };
        parts.push(planar_face(&[a, b, tb, ta], outward));
    }
    parts
}

fn probe_sew(config: &Config) {
    println!("--- sew_faces：拆散后重缝（盒 6 面 / 两半盒 10 面 / 正十二棱柱 14 面）");
    let cases: Vec<(&str, Vec<Brep>)> = vec![
        ("box6", box_parts(Point3::ORIGIN, 2.0)),
        ("halfbox10", two_half_box_parts()),
        ("prism12", prism_parts(12, 1.0, 1.0)),
    ];
    for (label, parts) in cases {
        let before = alloc_snapshot();
        let stats = bench_ms(1, config.iters.max(3), || {
            let sewn = sew_faces(&parts, 1e-7).expect("sew 失败");
            std::hint::black_box(&sewn);
        });
        let alloc = alloc_delta(before);
        report(&format!("sew.{label}_sew_faces"), &stats, Some(alloc));
        let sewn = sew_faces(&parts, 1e-7).expect("sew 失败");
        print_topology(&format!("sew.{label}.sewn"), &topology(&sewn));
        println!(
            "INFO sew.{label} input_faces={} naked_edges={}",
            parts.len(),
            naked_edges(&sewn).len()
        );
    }
}

/* ═════════════════════════ NURBS 求值微基准 ═════════════════════════ */

/// 同一 degree、不同控制网尺寸的 NURBS 曲面求值成本对比：
/// 若大网格（99×9）每次求值明显慢于小网格（3×2），说明每次求值做了
/// O(rows×cols) 的结构校验（几何求值本身只与 degree 有关）。
fn probe_micro(_config: &Config) {
    println!("--- NURBS 曲面求值微基准（验证 per-eval 校验/分配是否随控制网规模增长）");
    let rail = stadium_rail(3.0);
    let pipe = pipe_curve(&rail, 0.5, &PipeOptions::new()).expect("管道失败");
    let big = match &pipe.surfaces[0] {
        Surface::Nurbs(nurbs) => nurbs.clone(),
        other => panic!("期望 NURBS 侧面，实际 {other:?}"),
    };
    let small = NurbsSurface {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 1.0)],
            vec![Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0)],
            vec![Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 1.0)],
        ],
        weights: Vec::new(),
        rational: false,
        periodic_u: false,
        periodic_v: false,
    };
    println!(
        "INFO micro big_grid={}x{} small_grid={}x{}",
        big.control_count_u(),
        big.control_count_v(),
        small.control_count_u(),
        small.control_count_v()
    );
    let iterations = 2000;
    let small_surface = Surface::Nurbs(small.clone());
    let big_surface = Surface::Nurbs(big.clone());
    for (label, surface) in [("small_3x2", &small_surface), ("big_99x9", &big_surface)] {
        let mut index = 0usize;
        let evaluate = bench_ms(1, iterations, || {
            let u = (index % 97) as f64 / 97.0;
            let v = (index % 7) as f64 / 7.0;
            index += 1;
            let value = evaluate_surface(surface, u, v).expect("evaluate 失败");
            std::hint::black_box(value);
        });
        println!(
            "MICRO evaluate_surface grid={label} us_per_call={:.3}",
            evaluate.median() * 1e3
        );
        let mut index = 0usize;
        let derivatives = bench_ms(1, iterations, || {
            let u = (index % 97) as f64 / 97.0;
            let v = (index % 7) as f64 / 7.0;
            index += 1;
            let value = surface_derivatives(surface, u, v).expect("derivatives 失败");
            std::hint::black_box(value);
        });
        println!(
            "MICRO surface_derivatives grid={label} us_per_call={:.3}",
            derivatives.median() * 1e3
        );
        let before = alloc_snapshot();
        for _ in 0..iterations {
            std::hint::black_box(
                surface_derivatives(surface, 0.37, 0.61).expect("derivatives 失败"),
            );
        }
        let alloc = alloc_delta(before);
        println!(
            "MICRO surface_derivatives grid={label} allocs_per_call={:.2} bytes_per_call={:.1}",
            alloc.allocs as f64 / iterations as f64,
            alloc.bytes as f64 / iterations as f64
        );
    }
}

/* ═════════════════════════ main ═════════════════════════ */

fn main() {
    let mut config = Config {
        iters: 5,
        warmup: 1,
    };
    let mut case = String::from("all");
    let mut tolerance_sweep = false;
    let mut pipe_scaling = false;
    let mut sweep_only = false;
    let mut args = std::env::args().skip(1);
    while let Some(argument) = args.next() {
        match argument.as_str() {
            "--iters" => {
                config.iters = args
                    .next()
                    .and_then(|value| value.parse().ok())
                    .unwrap_or(config.iters);
            }
            "--warmup" => {
                config.warmup = args
                    .next()
                    .and_then(|value| value.parse().ok())
                    .unwrap_or(config.warmup);
            }
            "--case" => {
                case = args.next().unwrap_or_else(|| "all".to_string());
            }
            "--tolerance-sweep" => tolerance_sweep = true,
            "--pipe-scaling" => pipe_scaling = true,
            "--sweep-only" => sweep_only = true,
            "--help" | "-h" => {
                println!(
                    "用法: perf_probe [--iters N] [--warmup N] [--case all|cap|pipe|sew|metrics|micro [--sweep-only]] [--tolerance-sweep] [--pipe-scaling]"
                );
                return;
            }
            other => {
                eprintln!("未知参数 {other}（--help 查看用法）");
                std::process::exit(2);
            }
        }
    }

    println!(
        "CONFIG iters={} warmup={} case={case} profile={}",
        config.iters,
        config.warmup,
        if cfg!(debug_assertions) {
            "debug"
        } else {
            "release"
        }
    );

    if case == "all" || case == "cap" {
        if !sweep_only {
            probe_cap(&config);
        }
        if tolerance_sweep {
            probe_cap_tolerance_sweep();
        }
    }
    if case == "all" || case == "pipe" {
        if !sweep_only {
            probe_pipe(&config);
        }
        if pipe_scaling {
            probe_pipe_scaling(&config);
        }
    }
    if case == "all" || case == "sew" {
        probe_sew(&config);
    }
    if case == "all" || case == "metrics" {
        probe_metrics(&config);
    }
    if case == "micro" {
        probe_micro(&config);
    }
}
