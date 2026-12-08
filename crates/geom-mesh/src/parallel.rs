//! P4：三角化的面级并行执行器（只用 std，不引入外部依赖）。
//!
//! 设计要点：
//! - **不驻留线程池**：每次 [`crate::tessellate`] 用 `std::thread::scope` 起
//!   临时工作线程，scope 结束即 join；调用返回后不残留线程，也不会把线程
//!   借到下一次调用里。
//! - **结果按输入下标写回**：调用方按固定的 face/三角形顺序合并，因此并行
//!   输出与串行逐位一致（相同输入、相同线程数甚至不同线程数都得到同一网格）。
//! - **panic 传播**：工作线程 panic 时 `thread::scope` 会在 join 阶段把 panic
//!   重新抛出，调用方拿不到“半成品”网格；共享槽位用 `into_inner` 取回，避免
//!   锁中毒再叠一层 panic 掩盖原始 panic。
//! - **资源上限**：[`MAX_THREADS`] 硬上限 + 工作量阈值（[`MIN_FACE_BASE_TRIANGLES`]
//!   等），小模型/单面模型保持全串行，不付线程创建开销。

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// 单次三角化最多使用的工作线程数（含调用线程）。
///
/// 上限的意义是资源约束：面数/三角形数再大也不无限扩线程；32 已远大于本机
/// 16 核，留出余量但不至于因超线程数导致内存/调度抖动。
pub(crate) const MAX_THREADS: usize = 32;

/// 面级阶段（提取/建状态/自适应细分）并行的最小基础三角形数。
///
/// 低于该值说明模型很小（例如 20 例语料里的 6 面小盒、12 个三角形），线程
/// 创建/唤醒的开销会盖过收益；这类模型走原串行路径，保证不退化。
pub(crate) const MIN_FACE_BASE_TRIANGLES: usize = 512;

/// 面内状态建立阶段（逐顶点 3D 位置/法向/折痕求值）并行的最小顶点数。
///
/// 该阶段可以跨面展平，单面模型也能受益；阈值按总顶点数而不是面数判断，
/// 小模型仍然保持串行（每个线程约 512 个顶点时并行才划算）。
pub(crate) const MIN_STATE_VERTICES: usize = 1024;

/// 3D 映射阶段（逐三角形法向求值/定向）并行的最小最终三角形数。
///
/// 该阶段可以跨面展平并行，单面模型（如 378 m 大面）也能受益；但仍需要足够
/// 的三角形数抵消线程开销。
pub(crate) const MIN_MAP_TRIANGLES: usize = 4096;

/// 进程内可用并行度。
///
/// `GEOM_TESS_THREADS` 可覆盖（`1` = 全串行，`0`/未设置 = 自动），供基准和
/// 故障排查使用；无论环境变量给多大都截到 [`MAX_THREADS`]。
pub(crate) fn available_threads() -> usize {
    if let Some(value) = std::env::var_os("GEOM_TESS_THREADS") {
        if let Some(parsed) = value
            .to_str()
            .and_then(|text| text.trim().parse::<usize>().ok())
        {
            if parsed > 0 {
                return parsed.min(MAX_THREADS);
            }
        }
    }
    std::thread::available_parallelism()
        .map(|count| count.get())
        .unwrap_or(1)
        .clamp(1, MAX_THREADS)
}

/// 把请求的线程数夹到 `1..=MAX_THREADS`（`0` 视为 1）。
pub(crate) fn clamp_threads(requested: usize) -> usize {
    requested.clamp(1, MAX_THREADS)
}

/// 面级阶段实际并行度：单面或工作量低于阈值时返回 1（全串行）。
pub(crate) fn face_stage_threads(requested: usize, faces: usize, base_triangles: usize) -> usize {
    let threads = clamp_threads(requested);
    if threads <= 1 || faces < 2 || base_triangles < MIN_FACE_BASE_TRIANGLES {
        return 1;
    }
    threads.min(faces)
}

/// 只按工作量决定的并行度：用于可以跨面展平、单面也能并行的阶段。
pub(crate) fn work_stage_threads(requested: usize, work: usize, min_work: usize) -> usize {
    let threads = clamp_threads(requested);
    if threads <= 1 || work < min_work {
        return 1;
    }
    threads.min(work)
}

/// 3D 映射阶段实际并行度：三角形数低于阈值时返回 1。
pub(crate) fn map_stage_threads(requested: usize, triangles: usize) -> usize {
    let threads = clamp_threads(requested);
    if threads <= 1 || triangles < MIN_MAP_TRIANGLES {
        return 1;
    }
    threads.min(triangles)
}

/// 按值并行映射：结果按输入下标排列，与串行 `map` 逐位一致。
///
/// 工作项个数通常等于面数（几十到几百），因此用“原子下标领取任务”的动态
/// 分配，避免某个大面落到固定分块里拖尾。
pub(crate) fn parallel_map_owned<T, R, F>(items: Vec<T>, threads: usize, f: F) -> Vec<R>
where
    T: Send,
    R: Send,
    F: Fn(T) -> R + Sync,
{
    let count = items.len();
    let threads = clamp_threads(threads).min(count.max(1));
    if threads <= 1 || count <= 1 {
        return items.into_iter().map(f).collect();
    }
    let slots: Mutex<Vec<Option<T>>> = Mutex::new(items.into_iter().map(Some).collect());
    let results: Mutex<Vec<Option<R>>> = Mutex::new((0..count).map(|_| None).collect());
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let slots = &slots;
            let results = &results;
            let next = &next;
            let f = &f;
            scope.spawn(move || loop {
                let index = next.fetch_add(1, Ordering::Relaxed);
                if index >= count {
                    break;
                }
                let item = slots
                    .lock()
                    .unwrap_or_else(|poison| poison.into_inner())
                    .get_mut(index)
                    .and_then(Option::take)
                    .expect("并行任务槽位为空");
                let value = f(item);
                results
                    .lock()
                    .unwrap_or_else(|poison| poison.into_inner())
                    .get_mut(index)
                    .expect("并行结果槽位越界")
                    .replace(value);
            });
        }
    });
    results
        .into_inner()
        .unwrap_or_else(|poison| poison.into_inner())
        .into_iter()
        .map(|slot| slot.expect("并行结果缺失"))
        .collect()
}

/// 按下标区间并行映射：`f(start, end)` 处理 `[start, end)`，结果按区间顺序排列。
///
/// M6.2 新增：焊接的候选收集需要“每段写自己的连续输出”，用区间任务比
/// 逐元素任务少一整轮锁与任务对象；区间数不超过线程数，锁开销可忽略。
///
/// 用于“每个线程需要写一段连续输出”的场景（焊接候选表的按段填充），
/// 避免为每个元素建任务/加锁。区间个数不超过线程数，因此锁开销可忽略。
pub(crate) fn parallel_ranges<R, F>(count: usize, threads: usize, f: F) -> Vec<R>
where
    R: Send,
    F: Fn(usize, usize) -> R + Sync,
{
    let threads = clamp_threads(threads).min(count.max(1));
    if threads <= 1 || count <= 1 {
        return vec![f(0, count)];
    }
    let chunk = count.div_ceil(threads);
    // 实际区间数是 `count.div_ceil(chunk)`，可能小于 `threads`（例如
    // `count=5, threads=4` → `chunk=2` → 3 个区间）。槽位必须按**区间数**
    // 分配：按 `threads` 分配会留下尾部空槽，让下面的 `expect` panic
    // （M-1；回归测试见 `ranges_cover_every_index_without_panicking`）。
    let slot_count = count.div_ceil(chunk);
    let slots: Mutex<Vec<Option<R>>> = Mutex::new((0..slot_count).map(|_| None).collect());
    std::thread::scope(|scope| {
        let mut start = 0usize;
        let mut chunk_index = 0usize;
        while start < count {
            let end = (start + chunk).min(count);
            let slots = &slots;
            let f = &f;
            scope.spawn(move || {
                let value = f(start, end);
                slots.lock().unwrap_or_else(|poison| poison.into_inner())[chunk_index] =
                    Some(value);
            });
            start = end;
            chunk_index += 1;
        }
    });
    slots
        .into_inner()
        .unwrap_or_else(|poison| poison.into_inner())
        .into_iter()
        .map(|slot| slot.expect("并行区间结果缺失"))
        .collect()
}

/// 按下标并行映射（只读输入）：结果按输入下标排列，与串行逐位一致。
///
/// 用于同质的大批量工作（顶点求值、三角形定向）。工作量近似均匀，因此按
/// 连续区间静态切块，省掉每个任务的锁。
pub(crate) fn parallel_map_ref<T, R, F>(items: &[T], threads: usize, f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> R + Sync,
{
    let count = items.len();
    let threads = clamp_threads(threads).min(count.max(1));
    if threads <= 1 || count <= 1 {
        return items.iter().map(f).collect();
    }
    let chunk = count.div_ceil(threads);
    let mut out: Vec<Option<R>> = (0..count).map(|_| None).collect();
    std::thread::scope(|scope| {
        let f = &f;
        for (chunk_items, chunk_out) in items.chunks(chunk).zip(out.chunks_mut(chunk)) {
            scope.spawn(move || {
                for (slot, item) in chunk_out.iter_mut().zip(chunk_items.iter()) {
                    *slot = Some(f(item));
                }
            });
        }
    });
    out.into_iter()
        .map(|slot| slot.expect("并行结果缺失"))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thread_count_never_exceeds_cap_or_zero() {
        assert_eq!(clamp_threads(0), 1);
        assert_eq!(clamp_threads(1), 1);
        assert_eq!(clamp_threads(MAX_THREADS + 64), MAX_THREADS);
        let auto = available_threads();
        assert!((1..=MAX_THREADS).contains(&auto), "自动线程数越界：{auto}");
    }

    #[test]
    fn small_work_stays_serial() {
        // 单面、或者低于基础三角形阈值的多面模型：不并行。
        assert_eq!(face_stage_threads(16, 1, 1_000_000), 1);
        assert_eq!(face_stage_threads(16, 8, MIN_FACE_BASE_TRIANGLES - 1), 1);
        assert_eq!(map_stage_threads(16, MIN_MAP_TRIANGLES - 1), 1);
        assert_eq!(
            work_stage_threads(16, MIN_STATE_VERTICES - 1, MIN_STATE_VERTICES),
            1
        );
        assert_eq!(work_stage_threads(16, 1, MIN_STATE_VERTICES), 1);
        assert_eq!(
            work_stage_threads(16, MIN_STATE_VERTICES, MIN_STATE_VERTICES),
            16
        );
        // 达到阈值才并行，且不超过面数/三角形数。
        assert_eq!(face_stage_threads(16, 3, MIN_FACE_BASE_TRIANGLES), 3);
        assert_eq!(map_stage_threads(16, MIN_MAP_TRIANGLES), 16);
        assert_eq!(
            face_stage_threads(1, 100, 1_000_000),
            1,
            "串行配置必须保持串行"
        );
    }

    #[test]
    fn owned_map_preserves_order() {
        let values: Vec<usize> = (0..500).collect();
        let mapped = parallel_map_owned(values, 8, |value| value * 3 + 1);
        let expected: Vec<usize> = (0..500).map(|value| value * 3 + 1).collect();
        assert_eq!(mapped, expected);
    }

    #[test]
    fn ref_map_preserves_order_for_uneven_counts() {
        let values: Vec<u64> = (0..1031).map(|value| value as u64).collect();
        let mapped = parallel_map_ref(&values, 7, |value| value * value);
        let expected: Vec<u64> = values.iter().map(|value| value * value).collect();
        assert_eq!(mapped, expected);
    }

    /// 回归（M-1）：`slots` 必须按**实际区间数**分配，不能按线程数。
    ///
    /// 基线 bug：`slots` 长度取 `threads`，而实际区间数 `count.div_ceil(chunk)`
    /// 可能更小（例如 `count=5, threads=4` → `chunk=2`，只有 3 个区间），尾部
    /// 空槽在 `expect("并行区间结果缺失")` 处 panic。审计报告在
    /// `count ∈ 1..=64`、`threads ∈ 1..=64`（4096 个组合）上统计到约 46% 的
    /// 组合 panic；修复后必须为 0。
    ///
    /// 表驱动遍历同一组合空间，同时断言每个下标恰好被覆盖一次。
    #[test]
    fn ranges_cover_every_index_without_panicking() {
        let mut panics = 0usize;
        let mut total = 0usize;
        for count in 1..=64usize {
            for threads in 1..=64usize {
                total += 1;
                let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    let ranges = parallel_ranges(count, threads, |start, end| {
                        (start..end).collect::<Vec<usize>>()
                    });
                    let mut covered: Vec<usize> = ranges.into_iter().flatten().collect();
                    covered.sort_unstable();
                    assert_eq!(
                        covered,
                        (0..count).collect::<Vec<usize>>(),
                        "count={count} threads={threads} 未恰好覆盖每个下标一次"
                    );
                }));
                if outcome.is_err() {
                    panics += 1;
                }
            }
        }
        assert_eq!(
            panics, 0,
            "parallel_ranges panic 组合数 {panics}/{total}（count 1..=64, threads 1..=64）"
        );
    }

    #[test]
    fn available_threads_respects_geom_tess_threads_env() {
        struct EnvGuard(Option<std::ffi::OsString>);
        impl Drop for EnvGuard {
            fn drop(&mut self) {
                match &self.0 {
                    Some(previous) => std::env::set_var("GEOM_TESS_THREADS", previous),
                    None => std::env::remove_var("GEOM_TESS_THREADS"),
                }
            }
        }
        let _guard = EnvGuard(std::env::var_os("GEOM_TESS_THREADS"));

        std::env::set_var("GEOM_TESS_THREADS", "1");
        assert_eq!(available_threads(), 1);

        std::env::set_var("GEOM_TESS_THREADS", " 3 ");
        assert_eq!(available_threads(), 3);

        std::env::set_var("GEOM_TESS_THREADS", "999");
        assert_eq!(available_threads(), MAX_THREADS);

        let fallback = std::thread::available_parallelism()
            .map(|count| count.get())
            .unwrap_or(1)
            .clamp(1, MAX_THREADS);
        std::env::set_var("GEOM_TESS_THREADS", "0");
        assert_eq!(available_threads(), fallback);

        std::env::set_var("GEOM_TESS_THREADS", "not_a_number");
        assert_eq!(available_threads(), fallback);

        std::env::remove_var("GEOM_TESS_THREADS");
        assert_eq!(available_threads(), fallback);
    }

    #[test]
    fn worker_panic_propagates() {
        let values: Vec<usize> = (0..64).collect();
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            parallel_map_owned(values, 4, |value| {
                if value == 37 {
                    panic!("boom");
                }
                value
            })
        }));
        assert!(outcome.is_err(), "工作线程 panic 必须传播给调用方");
    }
}
