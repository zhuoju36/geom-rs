//! P2：NURBS 曲面求值的每调用分配结构断言。
//!
//! 旧实现每次 `surface_derivatives` 在 basis 层分配约 13 个 Vec（`ders`/`ndu`/
//! `left`/`right`/`a`），pipe 的 131,712 次采样因此约 300 万次分配 / 86 MB。
//! 修复后常用次数（≤ 15）走栈上定长缓冲，**单次求值 0 堆分配**。
//!
//! 这里用计数 `GlobalAlloc` 做结构性断言（不测墙钟，不会因机器快慢而抖动）。
//! 只保留一个测试：计数分配器是进程级全局状态，多个测试并行会互相污染。

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::sync::atomic::{AtomicU64, Ordering};

use geom_core::math::Point3;
use geom_core::surface::{NurbsSurface, Surface};
use geom_nurbs::{evaluate_surface, surface_derivatives};

struct CountingAllocator;

static ALLOCATIONS: AtomicU64 = AtomicU64::new(0);

std::thread_local! {
    static COUNT_ENABLED: Cell<bool> = const { Cell::new(false) };
}

unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if COUNT_ENABLED.try_with(Cell::get).unwrap_or(false) {
            ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
        }
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        if COUNT_ENABLED.try_with(Cell::get).unwrap_or(false) {
            ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
        }
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[global_allocator]
static GLOBAL: CountingAllocator = CountingAllocator;

fn allocations() -> u64 {
    ALLOCATIONS.load(Ordering::Relaxed)
}

/// 99×9 控制点、2×2 次的有理曲面（与 pipe 侧面同量级）。
fn large_grid_surface(rational: bool) -> NurbsSurface {
    let rows = 99usize;
    let columns = 9usize;
    let degree = 2usize;
    let knots = |count: usize| {
        let mut knots = vec![0.0; degree + 1];
        for index in 1..count - degree {
            knots.push(index as f64 / (count - degree) as f64);
        }
        knots.extend(std::iter::repeat(1.0).take(degree + 1));
        knots
    };
    let control_points = (0..rows)
        .map(|row| {
            (0..columns)
                .map(|column| {
                    Point3::new(
                        row as f64 * 0.1,
                        column as f64 * 0.1,
                        (row as f64 * 0.3).sin() * (column as f64 * 0.7).cos(),
                    )
                })
                .collect()
        })
        .collect();
    let weights = if rational {
        (0..rows)
            .map(|row| {
                (0..columns)
                    .map(|column| 1.0 + 0.01 * ((row + column) as f64).sin())
                    .collect()
            })
            .collect()
    } else {
        Vec::new()
    };
    NurbsSurface {
        degree_u: degree,
        degree_v: degree,
        knots_u: knots(rows),
        knots_v: knots(columns),
        control_points,
        weights,
        rational,
        periodic_u: false,
        periodic_v: false,
    }
}

struct CountGuard;

impl Drop for CountGuard {
    fn drop(&mut self) {
        COUNT_ENABLED.with(|flag| flag.set(false));
    }
}

fn assert_no_allocation(surface: &Surface, iterations: u64) {
    // 预热：把线程局部/惰性初始化排除在测量之外。
    for step in 0..16 {
        let u = step as f64 / 16.0;
        let _ = evaluate_surface(surface, u, 0.5).expect("evaluate");
        let _ = surface_derivatives(surface, u, 0.5).expect("derivatives");
    }
    let before = allocations();
    COUNT_ENABLED.with(|flag| flag.set(true));
    let guard = CountGuard;
    for step in 0..iterations {
        let u = (step % 97) as f64 / 97.0;
        let v = (step % 7) as f64 / 7.0;
        std::hint::black_box(evaluate_surface(surface, u, v).expect("evaluate"));
        std::hint::black_box(surface_derivatives(surface, u, v).expect("derivatives"));
    }
    drop(guard);
    let allocated = allocations() - before;
    assert_eq!(
        allocated, 0,
        "{iterations} 次 evaluate+derivatives 出现 {allocated} 次堆分配；\
         定长 basis 缓冲已失效（旧实现约 13 allocs/次）"
    );
}

#[test]
fn surface_evaluation_does_not_allocate_for_common_degrees() {
    let rational = Surface::Nurbs(large_grid_surface(true));
    assert_no_allocation(&rational, 512);

    let mut plain = large_grid_surface(false);
    plain.weights = Vec::new();
    let plain = Surface::Nurbs(plain);
    assert_no_allocation(&plain, 512);
}
