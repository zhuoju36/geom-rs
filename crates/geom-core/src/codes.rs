//! 稳定错误码常量。
//!
//! 这些字符串是**对外协议的一部分**：`geom-sidecar` 把 geom 的码翻译成 bio 的
//! 契约码（`bio/packages/bio-geom-kernel/src/session.ts`），`bio-geom` 的
//! `validate` 也按码分类。所以常量值必须逐字保持不变——本模块只消除字面量重复，
//! 不改任何码。
//!
//! 命名约定：`<域>_<条件>` 全大写；域与码的前缀一致（`index` → `INDEX_*`）。
//! 后续把全部 662 个码枚举化时，沿用同一约定。

/// `index.out-of-range`：数组/表下标越界。
pub const INDEX_OUT_OF_RANGE: &str = "index.out-of-range";
/// `value.non-finite`：数值不是有限数（NaN / ±∞）。
pub const VALUE_NON_FINITE: &str = "value.non-finite";
/// `blend.unsupported`：圆角/倒角在给定拓扑上做不出来。
pub const BLEND_UNSUPPORTED: &str = "blend.unsupported";
/// `shell.unsupported`：抽壳在给定拓扑/厚度上不支持。
pub const SHELL_UNSUPPORTED: &str = "shell.unsupported";
/// `nurbs.knot-count`：NURBS 结点数与次数/控制点数不匹配。
pub const NURBS_KNOT_COUNT: &str = "nurbs.knot-count";
/// `fillet.radius`：圆角半径非法（≤0、过大、非有限）。
pub const FILLET_RADIUS: &str = "fillet.radius";
/// `shell.thickness`：抽壳厚度非法。
pub const SHELL_THICKNESS: &str = "shell.thickness";
/// `nurbs.weights`：有理曲线/曲面的权值非法。
pub const NURBS_WEIGHTS: &str = "nurbs.weights";

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_stable_protocol_strings() {
        assert_eq!(INDEX_OUT_OF_RANGE, "index.out-of-range");
        assert_eq!(VALUE_NON_FINITE, "value.non-finite");
        assert_eq!(BLEND_UNSUPPORTED, "blend.unsupported");
        assert_eq!(SHELL_UNSUPPORTED, "shell.unsupported");
        assert_eq!(NURBS_KNOT_COUNT, "nurbs.knot-count");
        assert_eq!(FILLET_RADIUS, "fillet.radius");
        assert_eq!(SHELL_THICKNESS, "shell.thickness");
        assert_eq!(NURBS_WEIGHTS, "nurbs.weights");
    }

    #[test]
    fn codes_are_distinct() {
        let all = [
            INDEX_OUT_OF_RANGE,
            VALUE_NON_FINITE,
            BLEND_UNSUPPORTED,
            SHELL_UNSUPPORTED,
            NURBS_KNOT_COUNT,
            FILLET_RADIUS,
            SHELL_THICKNESS,
            NURBS_WEIGHTS,
        ];
        let mut sorted = all.to_vec();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(sorted.len(), all.len(), "错误码常量不允许重复");
    }
}
