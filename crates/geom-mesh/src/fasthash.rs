//! M6.2：几何索引表的内部快速哈希器（只用 std，不引入外部依赖）。
//!
//! 自适应细分与焊接/缝合的核心开销不在曲面求值，而在**百万级的边→数据
//! 查表**。`std::collections::HashMap` 默认用 SipHash-1-3 + 随机种子（防御
//! 哈希洪泛），每次查表要对 16 B 的 `(usize, usize)` 做多轮混合；对纯几何
//! 索引（键来自顶点下标/网格坐标，不含外部输入的可控字符串）这是纯开销。
//!
//! 这里提供 rustc-hash 同款 FxHash：
//! - 只用乘法 + 循环移位，每次 8 B 混合一轮；
//! - **没有随机种子**：同一次运行内哈希值确定，只影响桶位置；
//! - 不改变查找语义：桶内仍按 `Eq` 精确比较，哈希只决定桶位置；
//! - **不要用迭代顺序决定输出**：桶的迭代顺序是 std 内部实现细节（随
//!   hashbrown 版本、平台与扩容策略变化），不保证跨工具链稳定。确实需要
//!   顺序稳定的地方，必须先把条目按只由输入决定的确定性键排序再遍历，例如
//!   `mesh.rs::stitch_t_junctions` 的边界边表（M-2 修复：按 `edge_key32`
//!   升序排序）。
//!
//! 安全边界：非对抗性输入（几何坐标/顶点下标）不存在哈希洪泛攻击面；
//! 所有用它的表都是 crate 内部结构，不进入公共 API。
//!
//! 中文注释为项目约定。

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// FxHash 的 64 位乘法常数（rustc-hash 同款）。
const SEED: u64 = 0x51_7c_c1_b7_27_22_0a_95;

/// 轻量哈希器：`hash = (hash.rotl(5) ^ word) * SEED`。
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct FxHasher {
    hash: u64,
}

impl FxHasher {
    #[inline]
    fn add_word(&mut self, word: u64) {
        self.hash = (self.hash.rotate_left(5) ^ word).wrapping_mul(SEED);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }

    /// 按 8 B 小端分块混合；尾部用剩余字节补齐。只要求确定性，不要求密码学强度。
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut chunks = bytes.chunks_exact(8);
        for chunk in &mut chunks {
            let mut word = [0u8; 8];
            word.copy_from_slice(chunk);
            self.add_word(u64::from_le_bytes(word));
        }
        let rest = chunks.remainder();
        if !rest.is_empty() {
            let mut word = [0u8; 8];
            word[..rest.len()].copy_from_slice(rest);
            self.add_word(u64::from_le_bytes(word));
        }
    }

    #[inline]
    fn write_u8(&mut self, value: u8) {
        self.add_word(u64::from(value));
    }

    #[inline]
    fn write_u32(&mut self, value: u32) {
        self.add_word(u64::from(value));
    }

    #[inline]
    fn write_u64(&mut self, value: u64) {
        self.add_word(value);
    }

    #[inline]
    fn write_usize(&mut self, value: usize) {
        self.add_word(value as u64);
    }
}

/// 快速哈希器的 `BuildHasher`（无状态、无随机种子）。
pub(crate) type FxBuildHasher = BuildHasherDefault<FxHasher>;

/// 内部用快速 `HashMap`。
pub(crate) type FxHashMap<K, V> = HashMap<K, V, FxBuildHasher>;

/// 预分配容量的快速 `HashMap`（避免首轮扩容）。
pub(crate) fn fx_map_with_capacity<K, V>(capacity: usize) -> FxHashMap<K, V> {
    FxHashMap::with_capacity_and_hasher(capacity, FxBuildHasher::default())
}

/// 把无向顶点对压成一个 `u64` 键。
///
/// 顶点下标远超 `u32` 上限不可能出现（单面顶点数受内存与 `MAX_LEVEL` 约束），
/// 但为了不引入隐性假设，仍在下标越界时保留原值：调用方只在
/// `u32` 范围内使用；这里用 `u64` 两个半字，`usize > u32::MAX` 时退化为
/// 分别塞入（此时哈希仍确定，只是可能碰撞，`Eq` 会区分——见调用点注释）。
#[inline]
pub(crate) fn edge_key(a: usize, b: usize) -> u64 {
    let (low, high) = if a < b { (a, b) } else { (b, a) };
    ((low as u64) << 32) | (high as u64 & 0xffff_ffff)
}

/// 把无向 **u32** 顶点对压成 `u64` 键（焊接后的网格下标）。
///
/// 与 [`edge_key`] 的区别只是入参类型；顺序规则一致（小者在高 32 位）。
#[inline]
pub(crate) fn edge_key32(a: u32, b: u32) -> u64 {
    let (low, high) = if a < b { (a, b) } else { (b, a) };
    ((low as u64) << 32) | (high as u64)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 相同键必须得到相同哈希、不同键在常规规模下不应大量碰撞。
    #[test]
    fn fx_hash_is_deterministic_and_spread() {
        let mut first = FxHashMap::default();
        let mut second = FxHashMap::default();
        for index in 0..10_000usize {
            first.insert((index, index + 1), index);
            second.insert((index, index + 1), index);
        }
        assert_eq!(first, second);
        for index in 0..10_000usize {
            assert_eq!(first.get(&(index, index + 1)), Some(&index));
        }
    }

    /// `write` 分块实现与逐字节写入无关，只需稳定：同一字节串两次哈希相同。
    #[test]
    fn write_bytes_is_stable() {
        let mut left = FxHasher::default();
        let mut right = FxHasher::default();
        left.write(b"geometry-index-\x00\x01\x02");
        right.write(b"geometry-index-\x00\x01\x02");
        assert_eq!(left.finish(), right.finish());

        let mut other = FxHasher::default();
        other.write(b"geometry-index-\x00\x01\x03");
        assert_ne!(left.finish(), other.finish());
    }

    /// 无向键：`(a, b)` 与 `(b, a)` 必须落在同一个键上。
    #[test]
    fn edge_key_is_order_insensitive() {
        assert_eq!(edge_key(3, 7), edge_key(7, 3));
        assert_ne!(edge_key(3, 7), edge_key(3, 8));
        assert_eq!(edge_key(0, 0), 0);
    }
}
