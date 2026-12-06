//! M6.2：边 → 相邻三角形的小型内联表（细分与 T 接缝缝合共用）。
//!
//! 流形网格里一条边通常只被 1–2 个三角形共享。用 `HashMap<edge, Vec<usize>>`
//! 会在百万级边上产生百万次小 `Vec` 分配（`Vec::new` + 多次扩容），是细分/
//! 缝合阶段的主要常数开销之一。这里用定长 2 槽 + 溢出 `Vec` 的枚举：
//! - `One` / `Two` 完全内联，不分配；
//! - 第 3 个及以后落到 `Many`（非流形边才出现）；
//! - **插入顺序严格保留**：邻接三角形的处理顺序会影响新三角形编号与缝合结果，
//!   必须与旧实现逐位一致。
//!
//! 中文注释为项目约定。

use crate::fasthash::FxHashMap;

/// 一条边上按插入顺序排列的相邻三角形。
#[derive(Clone, Debug)]
pub(crate) enum EdgeTris {
    One(u32),
    Two(u32, u32),
    Many(Vec<u32>),
}

impl EdgeTris {
    /// 追加一个三角形（保持插入顺序）。
    pub(crate) fn push(&mut self, triangle: u32) {
        match self {
            Self::One(first) => {
                let first = *first;
                *self = Self::Two(first, triangle);
            }
            Self::Two(first, second) => {
                let (first, second) = (*first, *second);
                *self = Self::Many(vec![first, second, triangle]);
            }
            Self::Many(list) => list.push(triangle),
        }
    }

    pub(crate) fn len(&self) -> usize {
        match self {
            Self::One(_) => 1,
            Self::Two(..) => 2,
            Self::Many(list) => list.len(),
        }
    }

    /// 第一个三角形（调用方保证非空）。
    pub(crate) fn first(&self) -> u32 {
        match self {
            Self::One(first) => *first,
            Self::Two(first, _) => *first,
            Self::Many(list) => list[0],
        }
    }

    pub(crate) fn iter(&self) -> EdgeTrisIter<'_> {
        match self {
            Self::One(first) => EdgeTrisIter::Inline {
                slots: [*first, 0],
                next: 0,
                len: 1,
            },
            Self::Two(first, second) => EdgeTrisIter::Inline {
                slots: [*first, *second],
                next: 0,
                len: 2,
            },
            Self::Many(list) => EdgeTrisIter::Many(list.iter()),
        }
    }
}

/// [`EdgeTris`] 的顺序迭代器（内联分支不分配）。
pub(crate) enum EdgeTrisIter<'a> {
    Inline {
        slots: [u32; 2],
        next: usize,
        len: usize,
    },
    Many(std::slice::Iter<'a, u32>),
}

impl Iterator for EdgeTrisIter<'_> {
    type Item = u32;

    fn next(&mut self) -> Option<u32> {
        match self {
            Self::Inline { slots, next, len } => {
                if *next >= *len {
                    return None;
                }
                let value = slots[*next];
                *next += 1;
                Some(value)
            }
            Self::Many(iter) => iter.next().copied(),
        }
    }
}

/// 往边表里追加一个三角形（保持插入顺序）。
pub(crate) fn insert_edge_triangle(
    edge_tris: &mut FxHashMap<u64, EdgeTris>,
    key: u64,
    triangle: usize,
) {
    match edge_tris.get_mut(&key) {
        Some(list) => list.push(triangle as u32),
        None => {
            edge_tris.insert(key, EdgeTris::One(triangle as u32));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fasthash::{edge_key, fx_map_with_capacity};

    #[test]
    fn keeps_insertion_order_across_overflow() {
        let mut table: FxHashMap<u64, EdgeTris> = fx_map_with_capacity(4);
        let key = edge_key(1, 2);
        for triangle in [7usize, 3, 9, 1, 5] {
            insert_edge_triangle(&mut table, key, triangle);
        }
        let list = table.get(&key).expect("边应存在");
        assert_eq!(list.len(), 5);
        assert_eq!(
            list.iter().map(|value| value as usize).collect::<Vec<_>>(),
            vec![7, 3, 9, 1, 5]
        );
        assert_eq!(list.first(), 7);
    }

    #[test]
    fn inline_cases_report_length_and_first() {
        let mut table: FxHashMap<u64, EdgeTris> = fx_map_with_capacity(4);
        let key = edge_key(5, 6);
        insert_edge_triangle(&mut table, key, 4);
        assert_eq!(table[&key].len(), 1);
        assert_eq!(table[&key].first(), 4);
        insert_edge_triangle(&mut table, key, 8);
        assert_eq!(table[&key].len(), 2);
        assert_eq!(
            table[&key].iter().collect::<Vec<_>>(),
            vec![4, 8],
            "顺序必须保持"
        );
    }
}
