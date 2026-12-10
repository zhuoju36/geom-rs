//! 一般曲面布尔（M5.1 + M6.0）：plane / cylinder / sphere / NURBS 混合的封闭 Brep。
//!
//! # 范围
//!
//! [`boolean_curved`] 对两个**封闭、定向一致**的 Brep 做 union / intersection /
//! difference。允许的面：`Surface::Plane / Cylinder / Cone / Sphere / Torus /
//! Nurbs / Revolution / Extrusion`；`Surface` 里将来新增的类型若没有接入
//! [`surface_supported`]，仍然显式返回 `boolean.curved-unsupported-surface`。
//! cone/torus/revolution/extrusion 走**数值路径**：UV 反解用
//! [`geom_ops::UvProjector`] 的「网格播种 + 最小距离 Newton」兜底（有限参数域
//! 由面环采样点推出），S-S 求交走 [`geom_nurbs::intersect_surface_surface`] 的
//! 数值分支，分类器的射线求交走 [`geom_nurbs::intersect_curve_surface`]。
//!
//! # 算法
//!
//! 1. **面域分析**：按输入环顺序逐条 trim 沿 3D 边采样，用曲面解析反解
//!    （plane/cylinder/sphere）或 Newton（NURBS）映射到 `(u, v)`，并按周期
//!    连续 unwrap。得到每张面在 UV 平面里的闭合多边形（外环 + 任意个内环/
//!    孔）与每条 trim 的 UV 折线；面域 = 外环内部 − 内环内部。周期曲面的
//!    矩形面域由输入环里的**接缝边**（同一 face 里正反各用一次的边）补出
//!    两条竖边——接缝本来就是输入拓扑的一部分，不伪造。
//! 2. **面-面交线**：bbox 相交的面对调用
//!    [`geom_nurbs::intersect_surface_surface`]（M5.0）。解析闭式对给精确曲线，
//!    其余给数值采样（`approximate=true`）；数值曲线需要
//!    [`CurvedBooleanOptions::allow_numeric`]，否则显式 `boolean.curved-numeric`。
//! 3. **切分事件**：每条交线与它所属两张面的所有边（3D 折线）求交，交点参数
//!    记到「交线源」和「边源」上；共享同一张面的两条交线也互相求交；交线跨
//!    周期接缝（`u = u_min + k·period`）时补接缝事件。最后做**事件正规化**：
//!    把跨交线源/边源、3D 距离在事件容差内的同一拓扑顶点聚成一类，统一成同一
//!    个规范 3D 点，并合并同一源上的重复事件。因此两张面切出的片段在参数和
//!    顶点上都完全一致，装配时天然共享边、无 T 顶点。
//!    闭式交线（圆/椭圆）的采样密度按弦高目标 `2×chord_tolerance` 反解，
//!    避免折线弦高大于事件求交容差导致事件时有时无（球切片 phase 敏感的根因）。
//! 4. **面片 + 分类**：每张面把边源按事件切成边界片、把交线按事件切成切割片
//!    （只保留**两侧面域**都包含的片），建平面图；按「左侧为内部」做面追踪
//!    得到环（正面积 = 区域外环，负面积 = 洞/外部），洞挂到包含它的最小正环。
//!    每个区域在 UV 内取内点（近似「不可达极点」：离边界最远的网格点，扣除洞，
//!    避免切点附近分类翻转）→ 曲面求值 → 沿外法向 ± `classification_offset`
//!    两点，用另一实体的**射线奇偶**判体内外（plane/cylinder/sphere 解析求根，
//!    NURBS 走曲线-曲面求交），按 union/intersection/difference 规则保留。
//! 5. **装配**：保留区域重建为面（曲面类型 / `face.reversed` 保留），片段按
//!    `(源, 参数区间)` 合并成共享边；顶点按 3D 位置焊接；每条边必须恰好被两条
//!    trim 反向使用（`naked_edges=0`）；按共享边分组 shell，最后 `Brep::validate`。
//!
//! # M6.0 增量
//!
//! - **带孔面输入**：`Outer` + 任意个 `Inner` 环；分类/分裂/装配/质量属性
//!   都按“外环内部 − 孔内部”处理。内环方向必须与外环相反，否则
//!   `boolean.curved-loop-orientation`；无外环 → `boolean.curved-loop`。
//! - **球极点表示**：整周半球面（`u` 跨度 2π、一个 `v` 端到 `±π/2`、边界在
//!   极点退化为一点）在分析前被**确定性正规化**成 4 条经线切片；缺自然域 →
//!   `boolean.curved-pole-domain`，混合实体 → `boolean.curved-pole-mixed`，
//!   反向 → `boolean.curved-pole-reversed`。详见
//!   `docs/m6.0-boolean-precision.md`。
//! - **输出 NURBS 拟合**：`CurvedBooleanOptions::fit_nurbs` / `fit_tolerance`。
//!   3D 边与 2D trim 用全局最小二乘（Householder QR）+ 端点固定拟合成 NURBS；
//!   真实 C0 拐角切段成全 NURBS 段的 `PolyCurve`；失败回退折线 + warning。
//! - **任意轴圆柱**：S-S 的 cylinder-cylinder 闭式解支持斜交/异面轴；布尔侧
//!   补齐事件、装配、拟合验证。异面不相交给空/两壳，不伪造交线。
//!
//! # 已知限制（显式错误，不静默）
//!
//! - 极点正规化只支持全由球面极点片组成的实体（典型整球）；球 + 平面/圆柱
//!   混合实体 → `boolean.curved-pole-mixed`；
//! - 面域 UV 多边形必须非退化（极点球已正规化；其它“边界退化为一点”的
//!   表示 → `boolean.curved-degenerate-loop`）；
//! - 交线跨接缝已支持（补接缝事件）；单段片段仍跨超过一个周期时
//!   → `boolean.curved-seam`；
//! - 相切/重合：S-S 报 `coincident`（平面-平面共面除外）→
//!   `boolean.curved-coincident`；真正相切（无交线）或交线与面边界重合 →
//!   `boolean.curved-tangent`；
//! - S-S 的 `tangential` warning 只作为诊断（解析圆柱-圆柱对垂直轴交也会给
//!   该 warning，但采样点仍满足精度），不拒绝；`tangent` 才拒绝；
//! - 开壳/非流形/自交输入 → `boolean.curved-open` / `boolean.curved-non-manifold`；
//! - 默认输出边/trim 仍是**折线**（`fit_nurbs=false`）；开启后输入边按
//!   `chord_tolerance` 采样、闭式交线按 `2×chord_tolerance` 弦高目标采样
//!   （上限 4096 点）；拟合容差小于源折线弦高时不可达，会显式回退；
//!   体积/面积误差随弦高线性收敛（典型 1e-5 ~ 1e-4 量级）。
//! - 圆柱 `x_axis` 旋转在精确 1.7 rad 处有一个零测度事件合并巧合（显式
//!   `boolean.curved-non-manifold`，一般位置正常）。
//!
//! # 正确性回归
//!
//! 球切片相位（`phase`）不影响结果：任意相位下三种 op 一致（回归：
//! `boolean_curved_tests::sphere_slice_boolean_is_phase_independent`）；垂直轴交
//! 圆柱的并/交/差全部成功且对拍 Steinmetz 解析体积（回归：
//! `boolean_curved_tests::perpendicular_cylinders_union_intersection_difference_match_steinmetz`）。
//!
//! # 质量属性
//!
//! [`trimmed_solid_volume`] / [`trimmed_solid_area`] 对**带 trim 的**封闭 Brep
//! 做散度定理积分：逐面把环映射成 UV 多边形 → 耳切 → 三角形 Gauss 积分
//! `(S − ref)·(S_u × S_v)/3` 与 `|S_u × S_v|`。这是 M5.1 结果的对拍入口
//! （`geom_ops::solid_volume` 对曲面按自然域积分、不做环内判定，不能直接用）。

use std::collections::HashMap;

use geom_core::brep::{Brep, Edge, Face, Loop, LoopKind, Shell, Trim, Vertex};
use geom_core::curve::{Curve, PolylineCurve};
use geom_core::math::{Box3, Point3, Vec3};
use geom_core::surface::Surface;

use geom_nurbs::{intersect_curve_surface, intersect_surface_surface, SsAnalytic, SsOptions};
use geom_ops::uv::{signed_area, triangulate, Uv};
use geom_ops::uv_project::{unwrap_near, UvProjector};

use crate::boolean::BooleanOp;
use crate::error::{AdvError, AdvResult};

/* ───────────────────────── 公开类型 ───────────────────────── */

/// 一般曲面布尔选项。
#[derive(Clone, Debug, PartialEq)]
pub struct CurvedBooleanOptions {
    /// 3D 建模/焊接容差（模型单位）。
    pub tolerance: f64,
    /// 分类时沿面法向的偏移量；必须显著大于数值噪声、明显小于最小特征。
    pub classification_offset: f64,
    /// 边/交线采样弦高（模型单位）；输出折线的精度由它决定。
    pub chord_tolerance: f64,
    /// 平面图节点归并的 UV 容差。
    pub uv_tolerance: f64,
    /// 是否允许数值 S-S 交线（NURBS / 未闭式解析对）；关闭时显式报错。
    pub allow_numeric: bool,
    /// 是否要求结果水密；`false` 时非流形结果带 warning 返回（诊断用）。
    pub strict: bool,
    /// 是否把输出边/trim 从折线拟合为 NURBS（M6.0）。默认关闭以保持 M5.1
    /// 逐位行为；开启时拟合失败会回退折线并写 warning，绝不返回伪造曲线。
    pub fit_nurbs: bool,
    /// NURBS 拟合的几何偏差上限（模型单位）。必须 ≥ 源折线的弦高量级，
    /// 否则拟合在数学上不可达（会回退折线）。默认 `1e-5`（2× 默认弦高）。
    pub fit_tolerance: f64,
}

impl Default for CurvedBooleanOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-7,
            classification_offset: 1e-5,
            chord_tolerance: 5e-6,
            uv_tolerance: 1e-5,
            allow_numeric: true,
            strict: true,
            fit_nurbs: false,
            fit_tolerance: 1e-5,
        }
    }
}

/// 一般曲面布尔报告。
#[derive(Clone, Debug, PartialEq)]
pub struct CurvedBooleanReport {
    pub op: BooleanOp,
    pub face_count: usize,
    pub edge_count: usize,
    pub vertex_count: usize,
    pub shell_count: usize,
    pub naked_edges: usize,
    /// 装配结果体积，恒为正（带符号体积已校验 `> 0`，见
    /// `boolean.curved-orientation`）。
    pub volume: f64,
    pub area: f64,
    pub empty: bool,
    /// bbox 相交且 S-S 有交线的面对数。
    pub face_pair_intersections: usize,
    /// S-S 返回的交线条数。
    pub cut_curves: usize,
    /// 其中数值（approximate）交线数。
    pub numeric_curves: usize,
    /// 输出面区域数（切分后面片数）。
    pub regions: usize,
    /// 输出 3D 边中成功拟合为 NURBS 的条数（`fit_nurbs=true` 时统计）。
    pub nurbs_edges: usize,
    /// 输出 trim 的 2D 曲线中成功拟合为 NURBS 的条数。
    pub nurbs_trims: usize,
    /// 拟合失败并回退折线的次数。
    pub fit_failures: usize,
    /// 成功拟合的实测最大几何偏差（无拟合时为 0）。
    ///
    /// 这是对每段折线均匀取 2 个采样点得到的**采样最大值**（sampled max
    /// error），**不是误差上界**；真实上界未给出。字段名保留以兼容现有 API。
    ///
    /// 数值等于所有成功拟合的 3D 边与 2D trim 的实测偏差（`nurbs_fit` 的
    /// `FitResult::max_error`）中的最大者；拟合失败并回退折线的样本数记在
    /// [`Self::fit_failures`]，**不计入**本字段。
    ///
    /// # 语义
    ///
    /// - **采样口径**：对拟合曲线在源折线的每个采样参数处求值，量到该采样点
    ///   的距离；再对每两个相邻采样参数取中点求值，量到对应折线段的距离，
    ///   取最大。每段折线只有 2 个端点采样参与，采样点之间（尤其端点附近）
    ///   可能存在更大的真实偏差——这里的“max”只是样本上的最大，**不是**误差
    ///   上界。
    /// - **自指风险**：拟合是否被接受由
    ///   [`CurvedBooleanOptions::fit_tolerance`] 判定（`max_error <= tolerance`
    ///   才返回成功），因此本字段恒 `<= fit_tolerance`。若把
    ///   `fit_max_error@max = fit_tolerance` 写进对外“参考值”（例如
    ///   `reference.kind="occt"` 的算例 JSON），就是用参数证明自己达标：
    ///   参考值与被检验的实现共用同一阈值，**自指**，不能作为独立精度证据。
    /// - 只统计**成功**拟合的边/trim；回退折线的失败样本不在样本集里，因此
    ///   不能读成“所有输出曲线的最大偏差”。
    pub fit_max_error: f64,
    pub warnings: Vec<String>,
}

/// 一般曲面布尔结果。
#[derive(Clone, Debug, PartialEq)]
pub struct CurvedBooleanResult {
    pub brep: Brep,
    pub report: CurvedBooleanReport,
}

/// 一般曲面布尔。
pub fn boolean_curved(
    first: &Brep,
    second: &Brep,
    op: BooleanOp,
    options: &CurvedBooleanOptions,
) -> AdvResult<CurvedBooleanResult> {
    validate_options(options)?;
    check_input_solid(first, "A（first）")?;
    check_input_solid(second, "B（second）")?;
    // M6.0：解析球面的极点退化表示（半球只有一个赤道环）在进入面域分析前
    // 正规化成固定的经线切片。变换是确定性的、几何精确的，不随表示 phase
    // 改变；混合了非球面的极点实体显式报错。
    let normalized_first = normalize_pole_solid(first, "A（first）", options)?;
    let normalized_second = normalize_pole_solid(second, "B（second）", options)?;
    let mut normalization_warnings: Vec<String> = Vec::new();
    for normalized in [&normalized_first, &normalized_second]
        .into_iter()
        .flatten()
    {
        normalization_warnings.extend(normalized.1.iter().cloned());
    }
    let first = normalized_first
        .as_ref()
        .map(|(brep, _)| brep)
        .unwrap_or(first);
    let second = normalized_second
        .as_ref()
        .map(|(brep, _)| brep)
        .unwrap_or(second);
    // G-3b：`revolve_solid` / `pipe_curve` 的直线段把「管壁 + 端盖」表示成**一张
    // 闭合旋转曲面**（面环沿母线来回走一圈、UV 面积为 0）：布尔需要逐面的裁剪
    // 面域，这种表示进不了面域分析。这里按母线重建等价的「管壁面 + 平面端盖」
    // 多面实体（几何精确：旋转面与端盖都是原几何），并按有符号体积统一朝外。
    let closed_first = normalize_closed_revolve_solid(first, SolidId::First)?;
    let closed_second = normalize_closed_revolve_solid(second, SolidId::Second)?;
    let first = closed_first.as_ref().unwrap_or(first);
    let second = closed_second.as_ref().unwrap_or(second);
    // G-3f：单张 `Surface::Torus`（u/v 双周期、无边界）在平面图里追踪不出环带
    // 面域（交线沿 v 绕满一周时平面图只有外矩形）。这里按 u（绕轴）拆成 N 个
    // 「u 有界 + v 周期」的环带面（拓扑同构于圆柱侧面），几何精确、只换表示；
    // 之后照常走既有平面图，不动平面图核心。
    let torus_first = normalize_single_torus_solid(first, SolidId::First)?;
    let torus_second = normalize_single_torus_solid(second, SolidId::Second)?;
    let first = torus_first.as_ref().unwrap_or(first);
    let second = torus_second.as_ref().unwrap_or(second);
    // G-3b：把 cone/torus/revolution/extrusion 四种曲面**精确**归一化成 NURBS
    // （`geom_ops::surface_to_nurbs`），让它们直接复用既有 NURBS 数值路径
    // （UV 反解 Newton / S-S 数值交线 / 射线分类）。归一化只换参数化、不改
    // 几何；每个面转换后先做**域角点对拍**（原曲面 vs NURBS），对不上就放弃
    // 转换、退回原生数值路径（例如圆弧轮廓的角度参数被重参数化后、面自然域
    // 又是子区间的情形）。
    //
    // 另外，拉伸曲面的周期在 `v`（轮廓闭环），而面域/接缝/事件的周期机制是
    // `u` 方向的：周期方向落在 `v` 的转换结果要交换 u/v（几何不变，参数换轴）
    // 并同步交换面的记录自然域。
    let normalized_surfaces_first = normalize_numeric_surfaces(first, SolidId::First)?;
    let normalized_surfaces_second = normalize_numeric_surfaces(second, SolidId::Second)?;
    let first = normalized_surfaces_first.as_ref().unwrap_or(first);
    let second = normalized_surfaces_second.as_ref().unwrap_or(second);
    // 数值 S-S 内核按 first/second 角色不同，同一几何的结果质量也不同（实测：
    // 环面 × ybox 用「解析面在前」精度 7.6e-7，用「曲面在前」体积差 1e-3；
    // 而环面 × x≤-0.8 盒用「解析面在前」会在 v 接缝处装配出 1 条只用一次的
    // 闭合 seam 边）。这里先按固定主顺序（解析面在前）算；遇到面域/装配类
    // 失败再用相反顺序重试一次。两次尝试的先后与操作数顺序无关，最终结果
    // 仍与调用顺序无关。
    match run_analysis(first, second, op, options, &normalization_warnings, false) {
        Ok(result) => Ok(result),
        Err(primary_error) => {
            if !ss_order_sensitive_error(&primary_error) {
                return Err(primary_error);
            }
            match run_analysis(first, second, op, options, &normalization_warnings, true) {
                Ok(mut result) => {
                    result.report.warnings.push(
                        "ss-order-retry: 解析面在前的规范顺序在面域/装配阶段失败，已改用曲面在前的顺序重试成功（结果仍与操作数顺序无关）"
                            .to_string(),
                    );
                    Ok(result)
                }
                Err(_) => Err(primary_error),
            }
        }
    }
}

/// 数值 S-S 的参数顺序会改变面域图/装配结果：只有这些「切分/装配质量」类
/// 错误值得换顺序重试。输入/曲面/相切/重合等错误与顺序无关，直接返回。
fn ss_order_sensitive_error(error: &AdvError) -> bool {
    matches!(
        error.code,
        "boolean.curved-region-count"
            | "boolean.curved-region"
            | "boolean.curved-non-manifold"
            | "boolean.curved-orientation"
            | "boolean.curved-classify"
            | "boolean.curved-invalid"
    )
}

/// 一次完整分析 + 选择 + 装配（不含输入校验与曲面归一化）。
#[allow(clippy::too_many_arguments)]
fn run_analysis(
    first: &Brep,
    second: &Brep,
    op: BooleanOp,
    options: &CurvedBooleanOptions,
    normalization_warnings: &[String],
    higher_rank_first: bool,
) -> AdvResult<CurvedBooleanResult> {
    let mut analysis = Analysis::build(first, second, options, higher_rank_first)?;
    analysis
        .warnings
        .extend(normalization_warnings.iter().cloned());
    if analysis.faces.len() > 256 {
        return Err(AdvError::new(
            "boolean.curved-face-count",
            format!(
                "输入面数 {} 超过 M5.1 上限 256；请先简化或分块",
                analysis.faces.len()
            ),
        ));
    }
    let plans = analysis.split_faces(options)?;
    let kept = analysis.select(&plans, op, options)?;
    let assembled = assemble(&analysis, &plans, &kept, options)?;

    let (volume, area) = if assembled.brep.faces.is_empty() || assembled.naked_edges > 0 {
        // 空结果或非严格模式带裸边的开放壳没有封闭体积，跳过水密质量属性检查并保留诊断警告。
        (0.0, 0.0)
    } else {
        let measure = measure_brep(&assembled.brep, options.tolerance)?;
        // `measure_brep` 末尾的 `check_measure_orientation` 只拒绝「各面贡献
        // 互相抵消」（净/绝对值和 ≤ 1e-6）；「所有面法向整体朝内」时该比值仍
        // ≈ 1，会带着负体积放行。这里必须显式拒绝：用 `.abs()` 会把这个内外
        // 翻转静默翻成正体积，调用方无法察觉（B-2）。非有限值（NaN/Inf）同样
        // 不许当成功返回。
        if !measure.volume.is_finite() || measure.volume <= 0.0 {
            return Err(AdvError::new(
                "boolean.curved-orientation",
                format!(
                    "装配结果整体内外翻转：带符号体积 {:.6e}（{} 面 / {} 壳），拒绝返回绝对值",
                    measure.volume,
                    assembled.brep.faces.len(),
                    assembled.brep.shells.len()
                ),
            ));
        }
        (measure.volume, measure.area)
    };

    let mut warnings = std::mem::take(&mut analysis.warnings);
    warnings.extend(assembled.warnings.iter().cloned());
    let report = CurvedBooleanReport {
        op,
        face_count: assembled.brep.faces.len(),
        edge_count: assembled.brep.edges.len(),
        vertex_count: assembled.brep.vertices.len(),
        shell_count: assembled.brep.shells.len(),
        naked_edges: assembled.naked_edges,
        volume,
        area,
        empty: assembled.brep.faces.is_empty(),
        face_pair_intersections: analysis.face_pair_intersections,
        cut_curves: analysis.cuts.len(),
        numeric_curves: analysis.cuts.iter().filter(|cut| cut.approximate).count(),
        regions: kept.len(),
        nurbs_edges: assembled.nurbs_edges,
        nurbs_trims: assembled.nurbs_trims,
        fit_failures: assembled.fit_failures,
        fit_max_error: assembled.fit_max_error,
        warnings,
    };
    Ok(CurvedBooleanResult {
        brep: assembled.brep,
        report,
    })
}

/// 并集。
pub fn union_curved(
    first: &Brep,
    second: &Brep,
    options: &CurvedBooleanOptions,
) -> AdvResult<CurvedBooleanResult> {
    boolean_curved(first, second, BooleanOp::Union, options)
}

/// 交集。
pub fn intersection_curved(
    first: &Brep,
    second: &Brep,
    options: &CurvedBooleanOptions,
) -> AdvResult<CurvedBooleanResult> {
    boolean_curved(first, second, BooleanOp::Intersection, options)
}

/// 差集（`first - second`）。
pub fn difference_curved(
    first: &Brep,
    second: &Brep,
    options: &CurvedBooleanOptions,
) -> AdvResult<CurvedBooleanResult> {
    boolean_curved(first, second, BooleanOp::Difference, options)
}

/// 极点球面正规化的经线切片数（每张极点面）。固定值保证确定性。
pub(crate) const POLE_LUNE_COUNT: usize = 4;

struct PoleCap {
    face: usize,
    surface: Surface,
    sphere: geom_core::surface::SphereSurface,
    domain: geom_core::brep::NaturalDomain,
    north: bool,
}

/// 识别「以纬线为唯一环、自然域到达极点」的球面片。
///
/// - 自然域缺失但环是一整条纬线 → 极点侧不可判定，显式
///   `boolean.curved-pole-domain`（不猜、不按 phase 猜）；
/// - 环不是纬线（普通球面切片）→ `Ok(None)`。
fn pole_cap_of(brep: &Brep, face_index: usize, label: &str) -> AdvResult<Option<PoleCap>> {
    let face = &brep.faces[face_index];
    let surface = brep
        .surfaces
        .get(face.surface)
        .ok_or_else(|| {
            AdvError::new(
                "boolean.curved-surface",
                format!("{label} faces[{face_index}] 曲面索引越界"),
            )
        })?
        .clone();
    let sphere = match &surface {
        Surface::Sphere(sphere) => sphere.clone(),
        _ => return Ok(None),
    };
    let pole_tolerance = 1e-7;
    if let Some(domain) = brep
        .face_natural_domain(face_index)
        .filter(|domain| domain.is_valid())
    {
        let north = (domain.v[1] - std::f64::consts::FRAC_PI_2).abs() <= pole_tolerance;
        let south = (domain.v[0] + std::f64::consts::FRAC_PI_2).abs() <= pole_tolerance;
        // 只有「单极点 + 整周经度」才是极点退化面（半球的边界退化为一点）。
        // 经线切片（u 跨度 < 2π，或南北两极都覆盖）的边界是正经线/纬线，
        // 有正面积，不需要正规化。
        if north == south {
            return Ok(None);
        }
        let span = domain.u_span();
        if (span - std::f64::consts::TAU).abs() > 1e-6 {
            return Ok(None);
        }
        return Ok(Some(PoleCap {
            face: face_index,
            surface,
            sphere,
            domain,
            north,
        }));
    }
    // 没有自然域：如果环退化为一条纬线，极点侧无法从几何唯一确定。
    let mut all_latitude = true;
    let mut latitude: Option<f64> = None;
    for &loop_index in &face.loops {
        let Some(loop_object) = brep.loops.get(loop_index) else {
            return Ok(None);
        };
        for &trim_index in &loop_object.trims {
            let Some(trim) = brep.trims.get(trim_index) else {
                return Ok(None);
            };
            let Some(edge) = trim.edge else {
                return Ok(None);
            };
            let Some(edge_object) = brep.edges.get(edge) else {
                return Ok(None);
            };
            let Some(curve) = brep.curves.get(edge_object.curve) else {
                return Ok(None);
            };
            let Some(domain) = curve.natural_domain() else {
                return Ok(None);
            };
            for sample in 0..=8 {
                let t = domain[0] + (domain[1] - domain[0]) * sample as f64 / 8.0;
                let Ok(point) = geom_nurbs::evaluate_any(curve, t) else {
                    return Ok(None);
                };
                let relative = point - sphere.center;
                let v = (relative.z / sphere.radius).clamp(-1.0, 1.0).asin();
                match latitude {
                    Some(value) if (value - v).abs() <= 1e-9 => {}
                    Some(_) => all_latitude = false,
                    None => latitude = Some(v),
                }
            }
        }
    }
    if all_latitude {
        return Err(AdvError::new(
            "boolean.curved-pole-domain",
            format!(
                "{label} faces[{face_index}] 是球面极点退化面（环是纬线）但缺少自然域，\
                 无法确定极点侧；请在面属性里记录自然域或改用经线切片表示"
            ),
        ));
    }
    Ok(None)
}

/// 把「极点退化球面」实体正规化成固定经线切片；没有极点面时返回 `None`。
pub(crate) fn normalize_pole_solid(
    brep: &Brep,
    label: &str,
    _options: &CurvedBooleanOptions,
) -> AdvResult<Option<(Brep, Vec<String>)>> {
    let mut caps: Vec<PoleCap> = Vec::new();
    for face_index in 0..brep.faces.len() {
        if let Some(cap) = pole_cap_of(brep, face_index, label)? {
            caps.push(cap);
        }
    }
    if caps.is_empty() {
        return Ok(None);
    }
    if caps.len() != brep.faces.len() {
        return Err(AdvError::new(
            "boolean.curved-pole-mixed",
            format!(
                "{label} 同时含极点退化球面与其它面（极点 {} 张 / 共 {} 张）；\
                 M6.0 的极点正规化只支持全由球面极点片组成的实体（如整球）",
                caps.len(),
                brep.faces.len()
            ),
        ));
    }
    use crate::curved::{CurvedSolidBuilder, SegmentGeom};
    let mut builder = CurvedSolidBuilder::new(brep.tolerance.max(1e-9));
    builder.allow_single_edge_loops();
    let lune = POLE_LUNE_COUNT;
    for cap in &caps {
        let sphere = &cap.sphere;
        let radius = sphere.radius;
        if !radius.is_finite() || radius <= 0.0 {
            return Err(AdvError::new(
                "boolean.curved-pole-radius",
                format!("{label} 球面半径非法：{radius}"),
            ));
        }
        if brep.faces[cap.face].reversed {
            return Err(AdvError::new(
                "boolean.curved-pole-reversed",
                format!(
                    "{label} faces[{}] 是反向极点球面；M6.0 的极点正规化只处理\
                     外法向与球面法向一致的极点面",
                    cap.face
                ),
            ));
        }
        let (v_lat, v_pole) = if cap.north {
            (cap.domain.v[0], std::f64::consts::FRAC_PI_2)
        } else {
            (cap.domain.v[1], -std::f64::consts::FRAC_PI_2)
        };
        let latitude_radius = radius * v_lat.cos();
        let latitude_center = sphere.center + Vec3::Z * (radius * v_lat.sin());
        if latitude_radius <= radius * 1e-9 {
            return Err(AdvError::new(
                "boolean.curved-pole-degenerate",
                format!(
                    "{label} 的极点片面域纬线半径退化（v_lat = {v_lat}）；\
                     球冠退化为一点，无法正规化"
                ),
            ));
        }
        let u_start = cap.domain.u[0];
        let span = cap.domain.u[1] - cap.domain.u[0];
        let step = span / lune as f64;
        for sector in 0..lune {
            let u_left = u_start + step * sector as f64;
            let u_right = u_left + step;
            let x_left = Vec3::new(u_left.cos(), u_left.sin(), 0.0);
            let angle = (u_right - u_left).abs();
            let latitude = if cap.north {
                SegmentGeom::arc(
                    latitude_center,
                    latitude_radius,
                    Vec3::Z,
                    x_left,
                    0.0,
                    angle,
                )?
            } else {
                SegmentGeom::arc(
                    latitude_center,
                    latitude_radius,
                    Vec3::Z,
                    x_left,
                    angle,
                    0.0,
                )?
            };
            let meridian = |u: f64, forward: bool| -> AdvResult<SegmentGeom> {
                let x_axis = Vec3::new(u.cos(), u.sin(), 0.0);
                let normal = Vec3::new(u.sin(), -u.cos(), 0.0);
                let (start, end) = if forward {
                    (v_lat, v_pole)
                } else {
                    (v_pole, v_lat)
                };
                SegmentGeom::arc(sphere.center, radius, normal, x_axis, start, end)
            };
            let segments = if cap.north {
                vec![latitude, meridian(u_right, true)?, meridian(u_left, false)?]
            } else {
                vec![latitude, meridian(u_left, true)?, meridian(u_right, false)?]
            };
            builder.add_face_with(
                cap.surface.clone(),
                &segments,
                None,
                false,
                Some(geom_core::brep::NaturalDomain::new(
                    [u_left, u_right],
                    [v_lat.min(v_pole), v_lat.max(v_pole)],
                )),
            )?;
        }
    }
    let brep = builder.finish(true)?;
    let warning = format!(
        "pole-normalized: {label} 的 {} 张极点退化球面已按 {} 条经线确定性切片\
         （几何精确、与表示 phase 无关）",
        caps.len(),
        lune
    );
    Ok(Some((brep, vec![warning])))
}

fn validate_options(options: &CurvedBooleanOptions) -> AdvResult<()> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(AdvError::new(
            "boolean.tolerance",
            format!("tolerance 必须是有限正数，实际 {}", options.tolerance),
        ));
    }
    if !options.classification_offset.is_finite() || options.classification_offset <= 0.0 {
        return Err(AdvError::new(
            "boolean.offset",
            format!(
                "classification_offset 必须是有限正数，实际 {}",
                options.classification_offset
            ),
        ));
    }
    if options.classification_offset <= options.tolerance {
        return Err(AdvError::new(
            "boolean.offset",
            "classification_offset 必须大于 tolerance（否则分类点落在自身表面容差内）",
        ));
    }
    if !options.chord_tolerance.is_finite() || options.chord_tolerance <= 0.0 {
        return Err(AdvError::new(
            "boolean.chord",
            format!(
                "chord_tolerance 必须是有限正数，实际 {}",
                options.chord_tolerance
            ),
        ));
    }
    if !options.uv_tolerance.is_finite() || options.uv_tolerance <= 0.0 {
        return Err(AdvError::new(
            "boolean.uv-tolerance",
            format!("uv_tolerance 必须是有限正数，实际 {}", options.uv_tolerance),
        ));
    }
    if !options.fit_tolerance.is_finite() || options.fit_tolerance <= 0.0 {
        return Err(AdvError::new(
            "boolean.fit-tolerance",
            format!(
                "fit_tolerance 必须是有限正数，实际 {}",
                options.fit_tolerance
            ),
        ));
    }
    Ok(())
}

/* ───────────────────────── 内部类型 ───────────────────────── */

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SolidId {
    First,
    Second,
}

impl SolidId {
    fn index(self) -> usize {
        match self {
            Self::First => 0,
            Self::Second => 1,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum SourceKey {
    Edge { solid: u8, edge: usize },
    Cut { index: usize },
}

/// 一条参数化几何源：3D 采样折线 + 归一化参数。
#[derive(Clone, Debug)]
pub(crate) struct Source {
    pub(crate) points: Vec<Point3>,
    /// 与 `points` 对齐、单调递增的归一化参数 0..1。
    pub(crate) params: Vec<f64>,
    pub(crate) closed: bool,
    /// 事件（含 0/1），按参数升序去重；`point` 是该事件的**规范 3D 点**，
    /// 两侧片段都用它，保证装配时顶点完全一致（不依赖折线插值）。
    pub(crate) events: Vec<Event>,
    /// 折线包围盒：事件求交前先做 bbox 剪枝，避免对必然无交的两条源做
    /// O(n_a·n_b) 的段-段求交（也避免为它们建分箱索引）。
    bbox: Box3,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Event {
    pub(crate) t: f64,
    pub(crate) point: Point3,
}

impl Source {
    pub(crate) fn point_at(&self, t: f64) -> Point3 {
        let t = t.clamp(0.0, 1.0);
        if let Some(event) = self.event_at(t) {
            return event.point;
        }
        match self.params.binary_search_by(|value| value.total_cmp(&t)) {
            Ok(index) => self.points[index],
            Err(0) => self.points[0],
            Err(index) if index >= self.points.len() => *self.points.last().unwrap(),
            Err(index) => {
                let t0 = self.params[index - 1];
                let t1 = self.params[index];
                let ratio = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
                lerp_point(self.points[index - 1], self.points[index], ratio)
            }
        }
    }

    /// 参数 `t` 处的规范事件点（无事件时 `None`）。
    fn event_at(&self, t: f64) -> Option<Event> {
        // events 按 t 升序：二分到「第一个 t_event >= t - 1e-9」，窗口内若有
        // 事件，它必然就是这个（首个 >= 下界且 <= 上界）。与旧线性扫描等价。
        let position = self.events.partition_point(|event| event.t < t - 1e-9);
        let event = self.events.get(position)?;
        ((event.t - t).abs() <= 1e-9).then_some(*event)
    }

    fn range_params(&self, t0: f64, t1: f64) -> Vec<f64> {
        let mut output = vec![t0];
        for &param in &self.params {
            if param > t0 + 1e-12 && param < t1 - 1e-12 {
                output.push(param);
            }
        }
        output.push(t1);
        output
    }

    pub(crate) fn range_points(&self, t0: f64, t1: f64) -> Vec<Point3> {
        self.range_params(t0, t1)
            .into_iter()
            .map(|param| self.point_at(param))
            .collect()
    }
}

/// 一条 S-S 交线及其在两**张曲面**上的 UV。
///
/// S-S 是「曲面 vs 曲面」：同一对曲面上可能有多张面（例如球面被切成 4 片），
/// 所以交线只按曲面去重建一次，再挂到所有 bbox 相交的面配上；UV 用
/// `side = 0/1` 区分两张曲面，具体面通过 `facets` 查。
#[derive(Clone, Debug)]
pub(crate) struct Cut {
    pub(crate) source: usize,
    /// 两张曲面各自的 UV（与 source 采样对齐，u 已连续 unwrap，未做周期平移）。
    pub(crate) uv: [Vec<Uv>; 2],
    /// 每张曲面上的面（可能多张）。
    pub(crate) facets: [Vec<usize>; 2],
    /// 使用该交线的面配。
    pub(crate) pairs: Vec<(usize, usize)>,
    pub(crate) approximate: bool,
    pub(crate) analytic: Option<SsAnalytic>,
}

/// 面边界的一条使用（trim）：沿输入环顺序。
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) struct Usage {
    pub(crate) source: usize,
    forward: bool,
    /// 与 source 采样对齐的 UV（source 方向）。
    uv: Vec<Uv>,
}

/// 分析阶段的一张面。
#[derive(Clone, Debug)]
pub(crate) struct AnalysisFace {
    pub(crate) solid: SolidId,
    pub(crate) input: usize,
    pub(crate) surface_index: usize,
    pub(crate) surface: Surface,
    /// 外法向相对 `S_u × S_v` 的符号（±1）。
    pub(crate) orientation: f64,
    /// `u` 方向几何周期（周期曲面才有；plane 为 `None`）。
    pub(crate) period_u: Option<f64>,
    /// `v` 方向几何周期（双周期曲面才有，例如单张 `Surface::Torus`）。
    pub(crate) period_v: Option<f64>,
    /// 输入外环的 UV 多边形（闭合，不重复首点）。
    pub(crate) loop_uv: Vec<Uv>,
    /// `loop_uv` 的复用查询索引（包围盒 + 边表 + v 分箱），建一次供
    /// 包围盒采样网格 / 片段分类 / 区域过滤反复使用。
    pub(crate) loop_index: PolygonIndex,
    /// 输入内环（孔）的 UV 多边形；面域 = 外环内部减去这些内环内部。
    pub(crate) holes_uv: Vec<Vec<Uv>>,
    /// 内环查询索引，与 `holes_uv` 对齐。
    pub(crate) holes_index: Vec<PolygonIndex>,
    pub(crate) bbox: Box3,
    /// 面域 `u` 区间。
    pub(crate) u_range: [f64; 2],
    /// 面域 `v` 区间。
    pub(crate) v_range: [f64; 2],
    pub(crate) usages: Vec<Usage>,
    pub(crate) cuts: Vec<usize>,
}

/// 一个面片（切分后的一张面的区域）。
#[derive(Clone, Debug)]
struct Piece {
    source: usize,
    t0: f64,
    t1: f64,
    /// 与 3D 采样对齐的 UV（t0 → t1 方向）。
    uv: Vec<Uv>,
    node_a: usize,
    node_b: usize,
}

/// 面追踪得到的一个区域。
#[derive(Clone, Debug)]
struct Region {
    /// 外环：有向片段序列 `(piece, forward)`。
    outer: Vec<(usize, bool)>,
    /// 洞（LoopKind::Inner）。
    holes: Vec<Vec<(usize, bool)>>,
    /// 区域内部采样点（UV）。
    sample: Uv,
}

/// 一张面切分后的计划。
#[derive(Clone, Debug)]
#[allow(dead_code)]
struct FacePlan {
    face: usize,
    nodes: Vec<Node>,
    pieces: Vec<Piece>,
    regions: Vec<Region>,
}

#[derive(Clone, Copy, Debug)]
#[allow(dead_code)]
struct Node {
    uv: Uv,
    point: Point3,
    /// 周期方向上的放置序号（`round((u − u_min)/period)`）；非周期恒 0。
    ///
    /// 同一 3D 点落在不同 u 分支上时必须是**不同的平面图节点**，否则周期性
    /// 裁剪面域会被焊成环、追踪不出矩形面域（圆柱/环面的接缝两端）。
    placement: i64,
}

#[derive(Clone, Copy, Debug)]
#[allow(dead_code)]
struct KeptRegion {
    plan: usize,
    region: usize,
    face: usize,
    reversed: bool,
}

#[derive(Clone, Debug)]
struct OutLoop {
    kind: LoopKind,
    pieces: Vec<(usize, bool)>,
}

struct Assembled {
    brep: Brep,
    naked_edges: usize,
    nurbs_edges: usize,
    nurbs_trims: usize,
    fit_failures: usize,
    fit_max_error: f64,
    warnings: Vec<String>,
}

/* ───────────────────────── 分析 ───────────────────────── */

pub(crate) struct Analysis {
    options: CurvedBooleanOptions,
    pub(crate) faces: Vec<AnalysisFace>,
    /// 几何等价的曲面去重表（同一球面被切成多片时 `surfaces` 表里会有多份
    /// 相同曲面；S-S 必须按几何只算一次，否则会产生重复交线并互相"求交"）。
    canonical_surfaces: Vec<(SolidId, Surface)>,
    pub(crate) sources: Vec<Source>,
    source_index: HashMap<SourceKey, usize>,
    pub(crate) cuts: Vec<Cut>,
    classifiers: [SolidClassifier; 2],
    warnings: Vec<String>,
    face_pair_intersections: usize,
    /// 数值 S-S 的规范参数顺序：`true` = 种类秩高的曲面（更「曲」）当 first，
    /// `false` = 秩低的（解析面）当 first。与操作数顺序无关；两种取值都
    /// 由 [`boolean_curved`] 依次尝试（见入口的重试逻辑）。
    ss_higher_rank_first: bool,
}

impl Analysis {
    /// 只建空分析器（面域 / 交线 / 事件按需逐步加入）。布尔在 [`Self::build`]
    /// 里一次走完全部步骤；P1 `section_curves` 复用它先建面域，再按自己的
    /// 「逐面对求交 + 双向裁剪」流程加交线与事件。
    pub(crate) fn new(options: CurvedBooleanOptions, ss_higher_rank_first: bool) -> Self {
        Self {
            options,
            faces: Vec::new(),
            canonical_surfaces: Vec::new(),
            sources: Vec::new(),
            source_index: HashMap::new(),
            cuts: Vec::new(),
            classifiers: [SolidClassifier::empty(), SolidClassifier::empty()],
            warnings: Vec::new(),
            face_pair_intersections: 0,
            ss_higher_rank_first,
        }
    }

    fn build(
        first: &Brep,
        second: &Brep,
        options: &CurvedBooleanOptions,
        ss_higher_rank_first: bool,
    ) -> AdvResult<Self> {
        check_input_solid(first, "A（first）")?;
        check_input_solid(second, "B（second）")?;
        let mut analysis = Self::new(options.clone(), ss_higher_rank_first);
        analysis.add_solid(first, SolidId::First)?;
        analysis.add_solid(second, SolidId::Second)?;
        analysis.classifiers = [
            SolidClassifier::from_faces(&analysis.faces, SolidId::First),
            SolidClassifier::from_faces(&analysis.faces, SolidId::Second),
        ];
        analysis.build_cuts(first, second)?;
        analysis.build_events()?;

        Ok(analysis)
    }

    pub(crate) fn add_solid(&mut self, brep: &Brep, solid: SolidId) -> AdvResult<()> {
        let edge_sources: Vec<usize> = (0..brep.edges.len())
            .map(|edge| self.edge_source(brep, solid, edge))
            .collect::<AdvResult<Vec<_>>>()?;
        for (index, face) in brep.faces.iter().enumerate() {
            let surface = brep
                .surfaces
                .get(face.surface)
                .ok_or_else(|| {
                    AdvError::new(
                        "boolean.curved-surface",
                        format!("{} faces[{index}] 的曲面索引越界", solid_name(solid)),
                    )
                })?
                .clone();
            check_surface(&surface, solid, index)?;
            // 环分类：恰好 1 个 outer，任意个 inner（孔）。M6.0 起带孔面
            // 直接进入面域分析；分类/分裂/装配都按「外环内部减内环内部」。
            let mut outer_loop: Option<usize> = None;
            let mut inner_loops: Vec<usize> = Vec::new();
            for &loop_index in &face.loops {
                let loop_object = brep.loops.get(loop_index).ok_or_else(|| {
                    AdvError::new(
                        "boolean.curved-loop",
                        format!("{} loops[{loop_index}] 越界", solid_name(solid)),
                    )
                })?;
                match loop_object.kind {
                    LoopKind::Outer => {
                        if outer_loop.replace(loop_index).is_some() {
                            return Err(AdvError::new(
                                "boolean.curved-loop",
                                format!(
                                    "{} faces[{index}] 有多个 outer 环；一个面最多一个外环",
                                    solid_name(solid)
                                ),
                            ));
                        }
                    }
                    LoopKind::Inner => inner_loops.push(loop_index),
                }
            }
            let Some(outer_loop) = outer_loop else {
                return Err(AdvError::new(
                    "boolean.curved-loop",
                    format!("{} faces[{index}] 没有 outer 环", solid_name(solid)),
                ));
            };
            // cone/torus/revolution/extrusion 的解析闭式反解未覆盖、参数域还
            // 有无界方向：由该面的**面环采样点**推出有限参数域再走数值兜底。
            // 其余曲面忽略这些点（行为与 `Projector::new` 完全一致）。
            let samples = surface_loop_samples(brep, face);
            let mut projector = Projector::new_with_points(surface.clone(), &samples)?;
            let period_u = projector.period_u();
            // 双周期曲面（单张 `Surface::Torus` 归一化出的 NURBS）的 v 方向
            // 也能回绕：平面图节点必须按 (u_turn, v_turn) 同时分放置，否则
            // 参数矩形四个角在 3D 上重合、被焊成同一节点，环面追踪出伪区域。
            let period_v = surface
                .periodic()
                .1
                .then(|| brep.face_natural_domain(index))
                .flatten()
                .filter(|domain| domain.is_valid())
                .map(|domain| domain.v_span())
                .filter(|span| span.is_finite() && *span > 0.0);
            let natural_domain = brep
                .face_natural_domain(index)
                .filter(|domain| domain.is_valid());
            let u_hint = natural_domain
                .map(|domain| domain.u)
                .unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            let v_hint = natural_domain
                .map(|domain| domain.v)
                .unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            let (mut usages, loop_uv, mut bbox_points) = self.build_face_loop(
                brep,
                solid,
                index,
                outer_loop,
                &edge_sources,
                &mut projector,
                u_hint,
                v_hint,
            )?;
            let mut holes_uv: Vec<Vec<Uv>> = Vec::with_capacity(inner_loops.len());
            for inner_loop in inner_loops {
                let (inner_usages, inner_uv, inner_points) = self.build_face_loop(
                    brep,
                    solid,
                    index,
                    inner_loop,
                    &edge_sources,
                    &mut projector,
                    u_hint,
                    v_hint,
                )?;
                let inner_area = signed_area(&inner_uv);
                if inner_area >= 0.0 {
                    return Err(AdvError::new(
                        "boolean.curved-loop-orientation",
                        format!(
                            "{} faces[{index}] 的内环 UV 面积为 {inner_area}（应为负，\
                             即与外环反向）；无法确定孔的方向",
                            solid_name(solid)
                        ),
                    ));
                }
                usages.extend(inner_usages);
                bbox_points.extend(inner_points);
                holes_uv.push(inner_uv);
            }
            let face_loop_index = PolygonIndex::new(&loop_uv, self.options.uv_tolerance * 10.0);
            let area = signed_area(&loop_uv);
            if area.abs() <= (self.options.uv_tolerance * 1e-4).max(1e-14) {
                // 「管壁 + 端盖」被压成一张**闭合曲面**的表示（`revolve_solid` /
                // `pipe_curve` 的直线段走向）：整块曲面的边界在 UV 里沿母线来回
                // 走一圈，面积为 0，布尔无法把它裁成面域。单列一个错误码，
                // 不要混在「边界退化为一点」的普通退化里。
                let closed_surface = surface.periodic().0
                    && surface
                        .natural_domain()
                        .map(|(u, v)| u[1] - u[0] > 0.0 && v[1] - v[0] > 0.0)
                        .unwrap_or(false)
                    && matches!(
                        surface,
                        Surface::Revolution(_) | Surface::Torus(_) | Surface::Nurbs(_)
                    );
                if closed_surface {
                    return Err(AdvError::new(
                        "boolean.curved-closed-surface",
                        format!(
                            "{} faces[{index}] 的 UV 环面积为 {area}（退化）：该实体是\
                             单张闭合曲面（管壁+端盖压成一张面，如 `pipe_curve` 的直线段\
                             / `revolve_solid` 闭合母线）；曲面布尔需要逐面的裁剪面域，\
                             不支持这种闭合曲面表示——请先用 `revolve_surface` + \
                             `cap_boundaries` + `sew_faces` 拆成「管壁面 + 端盖」再求布尔",
                            solid_name(solid)
                        ),
                    ));
                }
                return Err(AdvError::new(
                    "boolean.curved-degenerate-loop",
                    format!(
                        "{} faces[{index}] 的 UV 环面积为 {area}（退化）；只有解析球面\
                         的极点退化面会被自动正规化，其它「边界退化为一点」的表示不受支持",
                        solid_name(solid)
                    ),
                ));
            }
            let orientation = if face.reversed {
                -area.signum()
            } else {
                area.signum()
            };
            // 面域参数区间：优先输入记录的未修剪自然域（球切片/圆柱侧面的
            // 周期放置靠它），缺失时退回环多边形包围盒。周期面保留环所在的
            // 周期分支（u=0 与 u=2π 等价，环可能从 2π 展开）。
            let (mut u_range, mut v_range) = polygon_ranges(&loop_uv);
            if let Some(natural) = brep
                .face_natural_domain(index)
                .filter(|domain| domain.is_valid())
            {
                if let Some(period) = period_u {
                    if (natural.u_span() - period).abs() <= self.options.uv_tolerance * 10.0 {
                        let loop_span = u_range[1] - u_range[0];
                        if (loop_span - period).abs() > self.options.uv_tolerance * 10.0 {
                            u_range = natural.u;
                        }
                        v_range = natural.v;
                    }
                } else {
                    u_range = natural.u;
                    v_range = natural.v;
                }
            }
            let holes_index: Vec<PolygonIndex> = holes_uv
                .iter()
                .map(|polygon| PolygonIndex::new(polygon, self.options.uv_tolerance * 10.0))
                .collect();
            // 包围盒补内部采样：只靠边界点会漏掉「内部鼓出边界」的面片。
            for i in 0..=6 {
                for j in 0..=6 {
                    let u = u_range[0] + (u_range[1] - u_range[0]) * i as f64 / 6.0;
                    let v = v_range[0] + (v_range[1] - v_range[0]) * j as f64 / 6.0;
                    let uv = [u, v];
                    let covered = uv_in_face_parts(
                        period_u,
                        u_range,
                        period_v,
                        v_range,
                        &face_loop_index,
                        &holes_index,
                        uv,
                        self.options.uv_tolerance * 10.0,
                    ) != Some(false);
                    if !covered {
                        continue;
                    }
                    if let Ok(point) = projector.eval(uv) {
                        bbox_points.push(point);
                    }
                }
            }
            let bbox = Box3::from_points(&bbox_points).ok_or_else(|| {
                AdvError::new(
                    "boolean.curved-bbox",
                    format!("{} faces[{index}] 没有可用包围盒", solid_name(solid)),
                )
            })?;
            let surface_index = self.canonical_surface_id(solid, &surface);
            self.faces.push(AnalysisFace {
                solid,
                input: index,
                surface_index,
                surface,
                orientation,
                period_u,
                period_v,
                loop_uv,
                loop_index: face_loop_index,
                holes_uv,
                holes_index,
                bbox,
                u_range,
                v_range,
                usages,
                cuts: Vec::new(),
            });
        }
        Ok(())
    }

    /// 几何等价的曲面归一到同一个 id（S-S 只按几何算一次）。
    fn canonical_surface_id(&mut self, solid: SolidId, surface: &Surface) -> usize {
        for (index, (existing_solid, existing_surface)) in
            self.canonical_surfaces.iter().enumerate()
        {
            if *existing_solid == solid && existing_surface == surface {
                return index;
            }
        }
        self.canonical_surfaces.push((solid, surface.clone()));
        self.canonical_surfaces.len() - 1
    }

    fn edge_source(&mut self, brep: &Brep, solid: SolidId, edge: usize) -> AdvResult<usize> {
        let key = SourceKey::Edge {
            solid: solid.index() as u8,
            edge,
        };
        if let Some(index) = self.source_index.get(&key) {
            return Ok(*index);
        }
        let edge_object = brep.edges.get(edge).ok_or_else(|| {
            AdvError::new(
                "boolean.curved-edge",
                format!("{} edges[{edge}] 越界", solid_name(solid)),
            )
        })?;
        let curve = brep.curves.get(edge_object.curve).ok_or_else(|| {
            AdvError::new(
                "boolean.curved-edge",
                format!("{} edges[{edge}].curve 越界", solid_name(solid)),
            )
        })?;
        let natural = curve.natural_domain().ok_or_else(|| {
            AdvError::new(
                "boolean.curved-edge",
                format!(
                    "{} edges[{edge}] 的曲线（{}）参数域非法",
                    solid_name(solid),
                    curve.kind()
                ),
            )
        })?;
        let domain = edge_object.domain.unwrap_or(natural);
        if !domain[0].is_finite() || !domain[1].is_finite() || domain[0] == domain[1] {
            return Err(AdvError::new(
                "boolean.curved-edge",
                format!("{} edges[{edge}] 参数域非法：{domain:?}", solid_name(solid)),
            ));
        }
        let (params, points) = sample_curve_directed(curve, domain, self.options.chord_tolerance)?;
        if points.len() < 2 {
            return Err(AdvError::new(
                "boolean.curved-edge",
                format!("{} edges[{edge}] 采样后少于 2 点", solid_name(solid)),
            ));
        }
        let closed = points[0].approx_eq(*points.last().unwrap(), self.options.tolerance * 10.0);
        let first_point = points[0];
        let last_point = *points.last().unwrap();
        let bbox = Box3::from_points(&points).unwrap_or(Box3::new(first_point, first_point));
        let index = self.sources.len();
        self.sources.push(Source {
            points,
            params,
            closed,
            events: vec![
                Event {
                    t: 0.0,
                    point: first_point,
                },
                Event {
                    t: 1.0,
                    point: last_point,
                },
            ],
            bbox,
        });
        self.source_index.insert(key, index);
        Ok(index)
    }

    #[allow(clippy::too_many_arguments)]
    fn build_face_loop(
        &mut self,
        brep: &Brep,
        solid: SolidId,
        face_index: usize,
        loop_index: usize,
        edge_sources: &[usize],
        projector: &mut Projector,
        u_range: [f64; 2],
        v_range: [f64; 2],
    ) -> AdvResult<(Vec<Usage>, Vec<Uv>, Vec<Point3>)> {
        let loop_ = brep.loops.get(loop_index).ok_or_else(|| {
            AdvError::new(
                "boolean.curved-loop",
                format!("{} loops[{loop_index}] 越界", solid_name(solid)),
            )
        })?;
        let period = projector.period_u();
        // v 方向周期（双周期曲面的第二接缝）。`period_u` 只覆盖 u 周期；
        // `Surface::Torus` 归一化出的 NURBS 在 u/v 两个方向都闭合，环里会出现
        // 两条 v 接缝（同一管圆 edge 用两次）。不做 v 展开时第二条接缝会被
        // 投影回 v=0，UV 环自交/退化，整张环面被切成多个伪面域。
        let period_v = if projector.surface().periodic().1 {
            let span = v_range[1] - v_range[0];
            (span.is_finite() && span > 0.0).then_some(span)
        } else {
            None
        };
        let mut usages: Vec<Usage> = Vec::with_capacity(loop_.trims.len());
        let mut polygon: Vec<Uv> = Vec::new();
        let mut bbox_points: Vec<Point3> = Vec::new();
        let mut previous_end: Option<Uv> = None;
        // 周期面上同一 seam edge 在同一环里出现两次（去程/回程）时，两次必须
        // 落在自然域 u 的两端，否则面域在 UV 里的宽度为 0。最简单的反例是
        // 圆锥侧壁：单调母线的回程 seam 与去程 seam 是同一条 3D 线，退化锥顶
        // trim 的 u 又不可辨认，投影会把回程 seam 也放在 u=0 —— 整个面域面积
        // 实测 -6.4e-12。这里显式把回程 seam 的起点放到自然域另一端
        // （u_min 与 u_max），后续采样沿该分支 unwrap。
        let mut seam_first_u: HashMap<usize, f64> = HashMap::new();
        for (position, trim_index) in loop_.trims.iter().enumerate() {
            let trim = brep.trims.get(*trim_index).ok_or_else(|| {
                AdvError::new(
                    "boolean.curved-trim",
                    format!("{} trims[{trim_index}] 越界", solid_name(solid)),
                )
            })?;
            let edge = trim.edge.ok_or_else(|| {
                AdvError::new(
                    "boolean.curved-trim",
                    format!(
                        "{} faces[{face_index}].loops[{loop_index}].trims[{position}] 没有 edge 引用；\
                         旧式 3dm 行（无 topology）不受支持",
                        solid_name(solid)
                    ),
                )
            })?;
            let source_index = *edge_sources.get(edge).ok_or_else(|| {
                AdvError::new(
                    "boolean.curved-edge",
                    format!("{} edges[{edge}] 没有边源", solid_name(solid)),
                )
            })?;
            let forward = self.trim_forward(brep, *trim_index, edge, source_index)?;
            let seam_first = seam_first_u.get(&edge).copied();
            let seam_target: Option<f64> = match (period, seam_first) {
                (Some(period), Some(first_u))
                    if matches!(projector.surface(), Surface::Nurbs(_))
                        && (u_range[1] - u_range[0] - period).abs() <= period * 1e-6 =>
                {
                    if (first_u - u_range[0]).abs() <= (u_range[1] - first_u).abs() {
                        Some(u_range[1])
                    } else {
                        Some(u_range[0])
                    }
                }
                _ => None,
            };
            let source = &self.sources[source_index];
            bbox_points.extend(source.points.iter().copied());
            let indices: Vec<usize> = if forward {
                (0..source.points.len()).collect()
            } else {
                (0..source.points.len()).rev().collect()
            };
            let mut uv_traversal: Vec<Uv> = Vec::with_capacity(indices.len());
            let mut first = true;
            for &sample_index in &indices {
                let point = source.points[sample_index];
                let mut uv = projector.project(point, None)?;
                if let Some(period) = period {
                    let reference = uv_traversal
                        .last()
                        .map(|last: &Uv| last[0])
                        .or_else(|| previous_end.map(|end| end[0]));
                    if let Some(reference) = reference {
                        uv[0] = unwrap_near(uv[0], reference, period);
                    } else if first {
                        uv[0] = align_into_range(uv[0], u_range, period);
                    }
                    if first {
                        if let (Some(target), Some(first_u)) = (seam_target, seam_first) {
                            // 只有投影确实还落在首次使用的那一支时才挪到另一端；
                            // 几何已经分到另一支时保留几何结论（不强行改）。
                            let around = (uv[0] - first_u).rem_euclid(period);
                            let distance = around.min(period - around);
                            if distance <= period * 0.25 {
                                uv[0] = target;
                            }
                        }
                    }
                }
                if let Some(span) = period_v {
                    // 连续展开优先跟随本 trim 上一采样，trim 首点才回到上一条
                    // trim 的末端（与 u 的口径一致）。
                    let reference = uv_traversal
                        .last()
                        .map(|last: &Uv| last[1])
                        .or_else(|| previous_end.map(|end| end[1]));
                    if let Some(reference) = reference {
                        uv[1] = unwrap_near(uv[1], reference, span);
                    }
                }
                first = false;
                uv_traversal.push(uv);
            }
            seam_first_u.entry(edge).or_insert(uv_traversal[0][0]);
            // 极点（球 v=±π/2）处经度无定义：首/末采样要沿用相邻点的 u，
            // 否则子午线的 UV 折线会从极点甩到 u=0。
            if let Some(period) = period {
                let limit = period * 0.25;
                let count = uv_traversal.len();
                if count >= 2 {
                    if (uv_traversal[0][0] - uv_traversal[1][0]).abs() > limit {
                        uv_traversal[0][0] = uv_traversal[1][0];
                    }
                    if (uv_traversal[count - 1][0] - uv_traversal[count - 2][0]).abs() > limit {
                        uv_traversal[count - 1][0] = uv_traversal[count - 2][0];
                    }
                }
            }
            let uv_source_order: Vec<Uv> = if forward {
                uv_traversal.clone()
            } else {
                uv_traversal.iter().rev().copied().collect()
            };
            previous_end = uv_traversal.last().copied();
            let mut chain = uv_traversal;
            if let (Some(last), Some(first)) = (polygon.last().copied(), chain.first().copied()) {
                if uv_distance(last, first) <= self.options.uv_tolerance {
                    chain.remove(0);
                }
            }
            polygon.extend(chain);
            usages.push(Usage {
                source: source_index,
                forward,
                uv: uv_source_order,
            });
        }
        if polygon.len() < 3 {
            return Err(AdvError::new(
                "boolean.curved-degenerate-loop",
                format!(
                    "{} faces[{face_index}] 的 UV 环只有 {} 点，无法建面域",
                    solid_name(solid),
                    polygon.len()
                ),
            ));
        }
        if let (Some(first), Some(last)) = (polygon.first().copied(), polygon.last().copied()) {
            if uv_distance(first, last) <= self.options.uv_tolerance {
                polygon.pop();
            }
        }
        Ok((usages, polygon, bbox_points))
    }

    /// trim 相对边源的方向（true = 沿 +参数）。
    fn trim_forward(
        &self,
        brep: &Brep,
        trim_index: usize,
        edge: usize,
        source_index: usize,
    ) -> AdvResult<bool> {
        let trim = &brep.trims[trim_index];
        let edge_object = &brep.edges[edge];
        let source = &self.sources[source_index];
        let tolerance = self.options.tolerance * 10.0;
        let forward = !(trim.reversed ^ edge_object.reversed_relative_to_curve());
        if !source.closed {
            let start = brep.trim_start_point(trim_index);
            let end = brep.trim_end_point(trim_index);
            let first = *source.points.first().unwrap();
            let last = *source.points.last().unwrap();
            if let (Some(start), Some(end)) = (start, end) {
                let forward_match =
                    start.approx_eq(first, tolerance) && end.approx_eq(last, tolerance);
                let backward_match =
                    start.approx_eq(last, tolerance) && end.approx_eq(first, tolerance);
                if forward_match && !backward_match {
                    return Ok(true);
                }
                if backward_match && !forward_match {
                    return Ok(false);
                }
                if !forward_match && !backward_match {
                    return Err(AdvError::new(
                        "boolean.curved-trim",
                        format!(
                            "trim {trim_index} 的 3D 端点与边源（edge {edge}）首末点不匹配；\
                             边方向/曲线方向不一致"
                        ),
                    ));
                }
            }
        }
        Ok(forward)
    }

    fn build_cuts(&mut self, first: &Brep, second: &Brep) -> AdvResult<()> {
        let _ = (first, second);
        let first_faces: Vec<usize> = self
            .faces
            .iter()
            .enumerate()
            .filter(|(_, face)| face.solid == SolidId::First)
            .map(|(index, _)| index)
            .collect();
        let second_faces: Vec<usize> = self
            .faces
            .iter()
            .enumerate()
            .filter(|(_, face)| face.solid == SolidId::Second)
            .map(|(index, _)| index)
            .collect();
        // 按「曲面对」分组：同一对曲面上的多张面共用一次 S-S。
        type SurfacePairGroup = ((usize, usize), Vec<(usize, usize)>);
        let mut groups: Vec<SurfacePairGroup> = Vec::new();
        for &first_index in &first_faces {
            for &second_index in &second_faces {
                let first_face = &self.faces[first_index];
                let second_face = &self.faces[second_index];
                if !boxes_overlap(first_face.bbox, second_face.bbox, self.options.tolerance) {
                    continue;
                }
                let key = (first_face.surface_index, second_face.surface_index);
                match groups.iter_mut().find(|(existing, _)| *existing == key) {
                    Some((_, pairs)) => pairs.push((first_index, second_index)),
                    None => groups.push((key, vec![(first_index, second_index)])),
                }
            }
        }
        let mut warnings: Vec<String> = Vec::new();
        let mut intersections = 0usize;
        for (key, pairs) in groups {
            let (first_face_index, second_face_index) = pairs[0];
            let ss_options = ss_options_for_faces(
                self.faces[first_face_index].bbox,
                self.faces[second_face_index].bbox,
                &self.options,
            );
            let (first_surface, second_surface) = {
                let first_face = &self.faces[first_face_index];
                let second_face = &self.faces[second_face_index];
                (first_face.surface.clone(), second_face.surface.clone())
            };
            // 数值 S-S 内核的结果（曲线条数、采样相位）依赖 first/second 的
            // 角色：同一个「环带 NURBS × 平面」对换顺序会返回同一条交线的
            // 两份采样链，而解析闭式对在核心里本来就按固定角色派发。布尔
            // 分析必须与操作数顺序无关，因此只对**数值对**给一个与调用顺序
            // 无关的规范顺序；解析对保持原顺序（闭式结果不依赖角色）。
            let swapped =
                surface_pair_swapped(&first_surface, &second_surface, self.ss_higher_rank_first);
            let (surface_a, surface_b) = if swapped {
                (&second_surface, &first_surface)
            } else {
                (&first_surface, &second_surface)
            };
            let result = intersect_surface_surface(surface_a, surface_b, &ss_options);
            if !result.supported {
                return Err(AdvError::new(
                    "boolean.curved-unsupported",
                    format!(
                        "{} 面 × {} 面 S-S 求交不受支持：{:?}",
                        first_surface.kind(),
                        second_surface.kind(),
                        result.warnings
                    ),
                ));
            }
            if result
                .warnings
                .iter()
                .any(|warning| warning.starts_with("coincident"))
            {
                return Err(AdvError::new(
                    "boolean.curved-coincident",
                    format!(
                        "{} 面 × {} 面重合（S-S coincident）；M5.1 不处理重合曲面\
                         （平面-平面共面也请走 `crate::boolean::boolean`）",
                        first_surface.kind(),
                        second_surface.kind()
                    ),
                ));
            }
            for warning in &result.warnings {
                // `tangent`（真正相切、无交线）显式拒绝；`tangential` 只是
                // 「沿交线法向夹角小」的诊断 warning（解析圆柱-圆柱路径对
                // 垂直轴交也会给该 warning，但采样点仍满足精度要求），放行。
                if warning.starts_with("tangent") && !warning.starts_with("tangential") {
                    // 精确指出是哪一个面对相切：相切退化的不可靠性来自
                    // `split_face`/`select` 的 ±classification_offset 采样——
                    // 接触面两侧都落在另一实体边界附近时，整张面会被误判为
                    // 内部/外部。保留显式拒绝，但把最小几何（实体、面号、
                    // 曲面种类）写进消息，便于调用方定位到具体面。
                    return Err(AdvError::new(
                        "boolean.curved-tangent",
                        format!(
                            "{} faces[{}]（{}）× {} faces[{}]（{}）相切（{warning}）：\
                             该面对的交集退化为零面积点/线，没有横截交线可把面域切出\
                             正面积区域；相切处 ±classification_offset 两个分类采样点\
                             落在另一实体曲面两侧，整张面会被误判为内部/外部，结果\
                             不可靠。因此显式拒绝，而不是给出随采样位置翻转的结果；\
                             若实体对另有横截交线，请把相切面平移或旋转一个非零距离后重试",
                            solid_name(self.faces[first_face_index].solid),
                            self.faces[first_face_index].input,
                            first_surface.kind(),
                            solid_name(self.faces[second_face_index].solid),
                            self.faces[second_face_index].input,
                            second_surface.kind(),
                        ),
                    ));
                }
                if warning.starts_with("approximate") && !self.options.allow_numeric {
                    return Err(AdvError::new(
                        "boolean.curved-numeric",
                        format!("数值 S-S 交线被 allow_numeric=false 拒绝：{warning}"),
                    ));
                }
            }
            if result.curves.iter().any(|curve| curve.approximate) {
                if !self.options.allow_numeric {
                    return Err(AdvError::new(
                        "boolean.curved-numeric",
                        "数值 S-S 交线被 allow_numeric=false 拒绝",
                    ));
                }
                warnings.push(format!(
                    "approximate: {}×{} 使用数值交线（allow_numeric=true）",
                    first_surface.kind(),
                    second_surface.kind()
                ));
            }
            if result.curves.is_empty() {
                continue;
            }
            intersections += pairs.len();
            let mut facets: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
            for (first_index, second_index) in &pairs {
                if !facets[0].contains(first_index) {
                    facets[0].push(*first_index);
                }
                if !facets[1].contains(second_index) {
                    facets[1].push(*second_index);
                }
            }
            let _ = key;
            // S-S 数值内核在 C0 曲面（折线母线的旋转面等）上会把同一条交线
            // 返回成两条几乎逐点重合的链（实测两条链的位置差 ~1e-9、采样数
            // 28 vs 30）。两条都进平面图会让同一条边界被双重使用，区域追踪
            // 出现「面积≈0」的伪环、装配后边使用次数 != 2。这里按几何去重：
            // 双向 Hausdorff 距离都 ≤ `tolerance*10` 视为同一条交线。
            let duplicate_tolerance = self.options.tolerance * 10.0;
            let mut accepted: Vec<Vec<Point3>> = Vec::new();
            let mut duplicates = 0usize;
            for curve in &result.curves {
                let points: Vec<Point3> = curve.points.iter().map(|sample| sample.point).collect();
                if accepted
                    .iter()
                    .any(|existing| polylines_coincide(existing, &points, duplicate_tolerance))
                {
                    duplicates += 1;
                    continue;
                }
                accepted.push(points);
                self.add_cut(
                    first_face_index,
                    second_face_index,
                    swapped,
                    curve,
                    &pairs,
                    &facets,
                )?;
            }
            if duplicates > 0 {
                warnings.push(format!(
                    "dedupe: {}×{} 的数值 S-S 返回了 {duplicates} 条与已接受交线几何重合的重复链，已剔除",
                    first_surface.kind(),
                    second_surface.kind()
                ));
            }
        }
        self.face_pair_intersections = intersections;
        self.warnings.extend(warnings);
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn add_cut(
        &mut self,
        first_face: usize,
        second_face: usize,
        swapped: bool,
        curve: &geom_nurbs::IntersectionCurve,
        pairs: &[(usize, usize)],
        facets: &[Vec<usize>; 2],
    ) -> AdvResult<()> {
        let mut points: Vec<Point3> = curve.points.iter().map(|sample| sample.point).collect();
        // S-S 的 `(u1,v1)` 恒属于 `surface_a`、`(u2,v2)` 属于 `surface_b`。
        // `swapped` 时 `surface_a` 是 second、`surface_b` 是 first，下面结尾
        // 再映射回实际的 first/second。
        let mut uv_a: Vec<Uv> = curve
            .points
            .iter()
            .map(|sample| [sample.u1, sample.v1])
            .collect();
        let mut uv_b: Vec<Uv> = curve
            .points
            .iter()
            .map(|sample| [sample.u2, sample.v2])
            .collect();
        if points.len() < 2 {
            return Ok(());
        }
        // 数值 S-S 的采样由**3D** 弦高驱动：交线在 3D 里是直线、在某个面的
        // 参数域里却是强弯曲曲线时（实测：平面 × 方截面环面的环带面，13 个
        // 3D 采样点的 UV 弦高 0.02），两面各自的 UV 折线会把面域切掉一块，
        // 环带面片面积少 2%、体积少 1%。这里对数值交线做**UV 自适应加密**：
        // 每段 3D 中点同时投到两张面，UV 中点偏差超过 `uv_tolerance/10` 就
        // 二分，直到 UV 折线足够贴曲线（解析交线本来就密，不加密）。
        if curve.approximate {
            // 投影残差上限 = 最粗弦长的一半（弦中点离曲面不会超过半个弦长）
            // + 建模容差；只用于让交替投影起步不被严格残差拒绝，收敛判据仍
            // 是 `chord_target/4`。
            let max_chord = points
                .windows(2)
                .map(|pair| pair[0].distance_to(pair[1]))
                .fold(0.0_f64, f64::max);
            let projection_residual = (0.5 * max_chord + self.options.tolerance).max(1e-9);
            // 加密也必须用规范顺序：交替投影对两侧的先后敏感，用操作数顺序
            // 会得到不同的细分点列（两顺序体积差 ~5e-8）。
            let (surface_a, surface_b) = {
                let a = self.faces[first_face].surface.clone();
                let b = self.faces[second_face].surface.clone();
                if swapped {
                    (b, a)
                } else {
                    (a, b)
                }
            };
            refine_cut_uv(
                &surface_a,
                &surface_b,
                &mut points,
                &mut uv_a,
                &mut uv_b,
                self.options.uv_tolerance * 0.1,
                // 3D 弦高目标：交线折线直接决定面域边界（圆锥横切的圆盘面积
                // 误差 ~ 弦高），取 chord_tolerance/4 使圆盘面积相对误差 ~3e-6。
                self.options.chord_tolerance * 0.25,
                projection_residual,
            )?;
        }
        let (mut uv_first, mut uv_second) = if swapped { (uv_b, uv_a) } else { (uv_a, uv_b) };
        let mut closed = curve.closed;
        if closed {
            let first = points[0];
            let last = *points.last().unwrap();
            if !first.approx_eq(last, self.options.tolerance * 10.0) {
                points.push(first);
                uv_first.push(uv_first[0]);
                uv_second.push(uv_second[0]);
            }
        } else if points[0].approx_eq(*points.last().unwrap(), self.options.tolerance * 10.0) {
            closed = true;
        }
        // 无界直线（plane-plane / plane-cylinder 平行等）只给代表段：按两张面的
        // 包围盒把线段延长到足够覆盖，避免切割片落在面域外。
        if !curve.bounded {
            if let Some(SsAnalytic::Line { origin, direction }) = curve.analytic {
                if let Some(direction) = direction.normalized() {
                    extend_line_uv(
                        &mut points,
                        &mut uv_first,
                        &mut uv_second,
                        origin,
                        direction,
                        &[self.faces[first_face].bbox, self.faces[second_face].bbox],
                        self.options.uv_tolerance,
                    )?;
                }
            }
        }
        // 数值 S-S 在曲面角色交换时可能把同一条交线返回成两条采样相位不同
        // 的链（实测环带 NURBS × 平面：同一椭圆环长 6.680，78/77 点各一份）。
        // `build_cuts` 的原始折线去重容差只有 `tolerance*10`，而两份采样链
        // 的点间距离由弦高决定（~1e-3 量级），会被漏掉；两条「重合」交线随后
        // 互相求交，在面域图里产生上千事件与数千伪区域。这里在加密到最终
        // 弦高后再按几何去重一次（去重容差取 4×chord_tolerance）。
        let duplicate_tolerance =
            (self.options.tolerance * 10.0).max(self.options.chord_tolerance * 4.0);
        let duplicate = self.cuts.iter().any(|existing| {
            let source = &self.sources[existing.source];
            polylines_coincide(&source.points, &points, duplicate_tolerance)
        });
        if duplicate {
            self.warnings.push(format!(
                "dedupe: 数值 S-S 返回了与已接受交线几何重合的重复链（容差 {duplicate_tolerance:.2e}），已剔除"
            ));
            return Ok(());
        }
        let count = points.len();
        let params: Vec<f64> = (0..count)
            .map(|index| index as f64 / (count - 1) as f64)
            .collect();
        // 周期曲面上把 u 连续 unwrap（不平移；平移留给每张面的每个片段）。
        for (uvs, face_index) in [(&mut uv_first, first_face), (&mut uv_second, second_face)] {
            if let Some(period) = self.faces[face_index].period_u {
                for index in 1..uvs.len() {
                    let previous = uvs[index - 1][0];
                    uvs[index][0] = unwrap_near(uvs[index][0], previous, period);
                }
            }
            // 双周期曲面（单张圆环面）上的闭合交线可能沿 v 绕满一圈：不展开
            // v 的话交线 UV 在 v=0/2π 之间来回跳，被切成互不相接的碎片。
            if let Some(period) = self.faces[face_index].period_v {
                for index in 1..uvs.len() {
                    let previous = uvs[index - 1][1];
                    uvs[index][1] = unwrap_near(uvs[index][1], previous, period);
                }
            }
        }
        let key = SourceKey::Cut {
            index: self.cuts.len(),
        };
        // 周期接缝事件：交线 UV 跨过 u/v = min + k·period（物理接缝）时在交线
        // 上补事件，把「缠绕一整圈 / 斜跨接缝」的片段切成能落进面域的子段。
        let mut seam_events: Vec<f64> = Vec::new();
        for (side, face_index) in [first_face, second_face].into_iter().enumerate() {
            let face_ref = &self.faces[face_index];
            let uvs = if side == 0 { &uv_first } else { &uv_second };
            if uvs.len() < 2 {
                continue;
            }
            for (axis, period, range) in [
                (0usize, face_ref.period_u, face_ref.u_range),
                (1usize, face_ref.period_v, face_ref.v_range),
            ] {
                let Some(period) = period else {
                    continue;
                };
                let full_period = (range[1] - range[0]) >= period * (1.0 - 1e-6);
                if !full_period || period <= 0.0 {
                    continue;
                }
                let origin = range[0];
                let lo = uvs.iter().map(|uv| uv[axis]).fold(f64::INFINITY, f64::min);
                let hi = uvs
                    .iter()
                    .map(|uv| uv[axis])
                    .fold(f64::NEG_INFINITY, f64::max);
                let first_k = ((lo - origin) / period).ceil() as i64;
                let last_k = ((hi - origin) / period).floor() as i64;
                for k in first_k..=last_k {
                    let target = origin + k as f64 * period;
                    for index in 1..uvs.len() {
                        let previous = uvs[index - 1][axis];
                        let current = uvs[index][axis];
                        if (previous - target) * (current - target) <= 0.0
                            && (current - previous).abs() > 0.0
                        {
                            let ratio =
                                ((target - previous) / (current - previous)).clamp(0.0, 1.0);
                            let t_event = ((index - 1) as f64 + ratio) / (uvs.len() - 1) as f64;
                            if t_event > 1e-9 && t_event < 1.0 - 1e-9 {
                                seam_events.push(t_event);
                            }
                        }
                    }
                }
            }
        }
        let first_point = points[0];
        let last_point = *points.last().unwrap();
        let bbox = Box3::from_points(&points).unwrap_or(Box3::new(first_point, first_point));
        let index = self.sources.len();
        self.sources.push(Source {
            points,
            params,
            closed,
            events: vec![
                Event {
                    t: 0.0,
                    point: first_point,
                },
                Event {
                    t: 1.0,
                    point: last_point,
                },
            ],
            bbox,
        });
        self.source_index.insert(key, index);
        for t_event in seam_events {
            let point = self.sources[index].point_at(t_event);
            self.add_event(index, t_event, point)?;
        }
        let cut_index = self.cuts.len();
        self.cuts.push(Cut {
            source: index,
            uv: [uv_first, uv_second],
            facets: facets.clone(),
            pairs: pairs.to_vec(),
            approximate: curve.approximate,
            analytic: curve.analytic,
        });
        // 同一张面可能出现在多组面配里（球面被切成多片时），交线只挂一次，
        // 否则同一片段会被重复构造，平面图出现多重边、装配边使用次数!=2。
        let mut touched: Vec<usize> = Vec::new();
        for (first_index, second_index) in pairs.iter().copied() {
            for face_index in [first_index, second_index] {
                if touched.contains(&face_index) {
                    continue;
                }
                touched.push(face_index);
                if !self.faces[face_index].cuts.contains(&cut_index) {
                    self.faces[face_index].cuts.push(cut_index);
                }
            }
        }
        Ok(())
    }

    pub(crate) fn build_events(&mut self) -> AdvResult<()> {
        // 交点容差要覆盖两侧折线的弦高：折线在交点附近的最近距离约等于
        // 弦高之和，取 tolerance 太紧会漏掉真实交点。
        let tolerance = (self.options.tolerance * 10.0).max(self.options.chord_tolerance * 8.0);
        let cut_count = self.cuts.len();
        for cut_index in 0..cut_count {
            let (source, pairs) = {
                let cut = &self.cuts[cut_index];
                (cut.source, cut.pairs.clone())
            };
            let mut events: Vec<(usize, f64, f64, Point3)> = Vec::new();
            let mut face_list: Vec<usize> = Vec::new();
            for (first_face, second_face) in &pairs {
                for face_index in [*first_face, *second_face] {
                    if !face_list.contains(&face_index) {
                        face_list.push(face_index);
                    }
                }
            }
            for face_index in &face_list {
                for edge_source in self.face_edge_sources(*face_index) {
                    // 交线与面边界源相距超过容差时不可能有交点：先做 O(1) 的
                    // 包围盒剪枝，跳过大部分「交线只穿过 1~2 条边」的源对。
                    if !boxes_overlap(
                        self.sources[source].bbox,
                        self.sources[edge_source].bbox,
                        tolerance,
                    ) {
                        continue;
                    }
                    let hits = polyline_intersections(
                        &self.sources[source].points,
                        &self.sources[source].params,
                        &self.sources[edge_source].points,
                        &self.sources[edge_source].params,
                        tolerance,
                    );
                    if hits.len() > 8 {
                        return Err(AdvError::new(
                            "boolean.curved-tangent",
                            format!(
                                "交线 {cut_index} 与面 {face_index} 的边界（source {edge_source}）\
                                 有 {} 个交点，疑似重合/相切；M5.1 不做相切退化布尔",
                                hits.len()
                            ),
                        ));
                    }
                    for (t_cut, t_edge, point) in hits {
                        events.push((edge_source, t_cut, t_edge, point));
                    }
                }
            }
            // 交线端点落在面边界上（周期接缝/端盖常见）：显式补端点事件。
            for &t_cut in &[0.0_f64, 1.0_f64] {
                let point = self.sources[source].point_at(t_cut);
                for face_index in &face_list {
                    for edge_source in self.face_edge_sources(*face_index) {
                        if !point_near_box(point, self.sources[edge_source].bbox, tolerance) {
                            continue;
                        }
                        let (t_edge, distance) =
                            nearest_on_source(&self.sources[edge_source], point);
                        if distance <= tolerance {
                            let canonical = self.sources[source].point_at(t_cut);
                            events.push((edge_source, t_cut, t_edge, canonical));
                        }
                    }
                }
            }

            for (edge_source, t_cut, t_edge, point) in events {
                let point = self.snap_event_point(source, t_cut, edge_source, t_edge, point);
                self.add_event(source, t_cut, point)?;
                self.add_event(edge_source, t_edge, point)?;
            }
        }
        // 共享同一张面的两条交线两两求交。
        for left in 0..cut_count {
            for right in (left + 1)..cut_count {
                let share = {
                    let a = &self.cuts[left];
                    let b = &self.cuts[right];
                    a.pairs.iter().any(|(first, second)| {
                        b.pairs.iter().any(|(other_first, other_second)| {
                            first == other_first
                                || first == other_second
                                || second == other_first
                                || second == other_second
                        })
                    })
                };
                if !share {
                    continue;
                }
                let (left_source, right_source) = (self.cuts[left].source, self.cuts[right].source);
                if !boxes_overlap(
                    self.sources[left_source].bbox,
                    self.sources[right_source].bbox,
                    tolerance,
                ) {
                    continue;
                }
                let hits = polyline_intersections(
                    &self.sources[left_source].points,
                    &self.sources[left_source].params,
                    &self.sources[right_source].points,
                    &self.sources[right_source].params,
                    tolerance,
                );
                for (t_left, t_right, point) in hits {
                    self.add_event(left_source, t_left, point)?;
                    self.add_event(right_source, t_right, point)?;
                }
            }
        }
        self.canonicalize_events();
        Ok(())
    }

    /// 全局事件点正规化：同一个拓扑顶点会同时出现在「交线源」和「面边界源」
    /// （以及同一条源被多条路径重复发现的位置），受折线弦高与 S-S 数值残差
    /// 影响，各处的 3D 点会相差 1e-6 量级。这里按 3D 近邻把事件聚成一组，
    /// 组内统一使用同一个规范点（质心），再合并同一源上参数几乎相同的重复
    /// 事件。这样两侧片段都以**同一个**点收尾，环闭合、装配顶点一致，不再
    /// 依赖焊接容差去掩盖差异。
    fn canonicalize_events(&mut self) {
        let snap = self.event_snap_distance();
        let mut entries: Vec<(usize, usize)> = Vec::new();
        for (source_index, source) in self.sources.iter().enumerate() {
            for event_index in 0..source.events.len() {
                entries.push((source_index, event_index));
            }
        }
        if entries.is_empty() {
            return;
        }
        let mut parent: Vec<usize> = (0..entries.len()).collect();
        fn find(parent: &mut [usize], index: usize) -> usize {
            let mut root = index;
            while parent[root] != root {
                root = parent[root];
            }
            let mut current = index;
            while parent[current] != root {
                let next = parent[current];
                parent[current] = root;
                current = next;
            }
            root
        }
        for left in 0..entries.len() {
            for right in (left + 1)..entries.len() {
                let (left_source, left_event) = entries[left];
                let (right_source, right_event) = entries[right];
                if left_source == right_source {
                    continue;
                }
                let left_point = self.sources[left_source].events[left_event].point;
                let right_point = self.sources[right_source].events[right_event].point;
                if left_point.distance_to(right_point) <= snap {
                    let left_root = find(&mut parent, left);
                    let right_root = find(&mut parent, right);
                    if left_root != right_root {
                        parent[right_root] = left_root;
                    }
                }
            }
        }
        // 组质心。
        let mut sums: Vec<(Point3, usize)> = vec![(Point3::ORIGIN, 0); entries.len()];
        for (index, &(source_index, event_index)) in entries.iter().enumerate() {
            let root = find(&mut parent, index);
            let point = self.sources[source_index].events[event_index].point;
            sums[root].0 = Point3::new(
                sums[root].0.x + point.x,
                sums[root].0.y + point.y,
                sums[root].0.z + point.z,
            );
            sums[root].1 += 1;
        }
        let mut canonical: Vec<Point3> = vec![Point3::ORIGIN; entries.len()];
        for (index, slot) in canonical.iter_mut().enumerate() {
            let root = find(&mut parent, index);
            let (sum, count) = sums[root];
            let count = count.max(1) as f64;
            *slot = Point3::new(sum.x / count, sum.y / count, sum.z / count);
        }
        for (point, &(source_index, event_index)) in canonical.iter().zip(entries.iter()) {
            self.sources[source_index].events[event_index].point = *point;
        }
        // 同一源上参数近似相同、点相同的重复事件合并（保留较早的参数）。
        for source in self.sources.iter_mut() {
            let closed = source.closed;
            let mut merged: Vec<Event> = Vec::with_capacity(source.events.len());
            for event in source.events.drain(..) {
                let duplicate = merged.last().map(|previous: &Event| {
                    let near_t = (event.t - previous.t).abs() <= 1e-6;
                    let near_point = event.point.distance_to(previous.point) <= snap;
                    // 闭合源的 t=0 与 t=1 是同一接缝的两个端点，不能合并。
                    let seam_pair = closed && previous.t <= 1e-9 && event.t >= 1.0 - 1e-9;
                    near_t && near_point && !seam_pair
                });
                if duplicate == Some(true) {
                    continue;
                }
                merged.push(event);
            }
            source.events = merged;
        }
    }

    /// 交线-边交点的规范 3D 点：取两侧折线最近点之间的中点；若两侧都是
    /// 「解析曲线采样」，再用两侧点平均。两侧事件用同一点，装配顶点才一致。
    fn snap_event_point(
        &self,
        cut_source: usize,
        t_cut: f64,
        edge_source: usize,
        t_edge: f64,
        _hint: Point3,
    ) -> Point3 {
        let left = self.sources[cut_source].point_at(t_cut);
        let right = self.sources[edge_source].point_at(t_edge);
        lerp_point(left, right, 0.5)
    }

    fn face_edge_sources(&self, face_index: usize) -> Vec<usize> {
        let face = &self.faces[face_index];
        let mut unique: Vec<usize> = Vec::new();
        for usage in &face.usages {
            if !unique.contains(&usage.source) {
                unique.push(usage.source);
            }
        }
        unique
    }

    fn add_event(&mut self, source: usize, param: f64, point: Point3) -> AdvResult<()> {
        let closed = self.sources[source].closed;
        let mut param = param.clamp(0.0, 1.0);
        if closed && param > 1.0 - 1e-9 {
            param = 0.0;
        }
        // 同一参数只保留一个事件；跨源/近邻的重复事件与顶点统一交给
        // `canonicalize_events` 处理（那里按 3D 距离聚类，能同时覆盖两条源
        // 折线因弦高不同而产生的 1e-6 级顶点差异）。
        let events = &mut self.sources[source].events;
        if !events.iter().any(|event| (event.t - param).abs() <= 1e-9) {
            events.push(Event { t: param, point });
            events.sort_by(|left, right| left.t.total_cmp(&right.t));
        }
        Ok(())
    }

    /// 事件正规化的 3D 距离阈值：覆盖折线弦高与 S-S 数值残差（默认
    /// `max(tolerance*10, chord_tolerance*4)`），同时远小于
    /// `classification_offset`，不会把真实的小特征事件合并掉。
    fn event_snap_distance(&self) -> f64 {
        (self.options.tolerance * 10.0).max(self.options.chord_tolerance * 4.0)
    }

    /* ───────────── 面片与区域 ───────────── */

    fn split_faces(&self, options: &CurvedBooleanOptions) -> AdvResult<Vec<FacePlan>> {
        let mut plans = Vec::with_capacity(self.faces.len());
        let mut total_regions = 0usize;
        for face_index in 0..self.faces.len() {
            let plan = self.split_face(face_index, options)?;
            let count = plan.regions.len();
            total_regions += count;
            if count > MAX_REGIONS_PER_PLAN || total_regions > MAX_REGIONS_TOTAL {
                return Err(AdvError::new(
                    "boolean.curved-region-count",
                    format!(
                        "面域切分累计已产生 {total_regions} 个区域（当前面 {} 产生 {count} 个，上限 {MAX_REGIONS_TOTAL}/{MAX_REGIONS_PER_PLAN}）：\
                         交线在参数域里很可能存在尖角/退化段导致过度切分，已中止而不是继续分类",
                        self.faces[face_index].input
                    ),
                ));
            }
            plans.push(plan);
        }
        Ok(plans)
    }

    fn split_face(&self, face_index: usize, options: &CurvedBooleanOptions) -> AdvResult<FacePlan> {
        let face = &self.faces[face_index];
        let mut pieces: Vec<Piece> = Vec::new();
        for usage in &face.usages {
            let source = &self.sources[usage.source];
            for pair in source.events.windows(2) {
                let (t0, t1) = (pair[0].t, pair[1].t);
                if t1 - t0 <= 1e-12 {
                    continue;
                }
                let uv = collect_uv(&usage.uv, &source.params, t0, t1);
                if uv.len() < 2 || piece_degenerate(source, t0, t1, &uv, options) {
                    continue;
                }
                let mut uv = uv;
                snap_piece_seam_uv(&mut uv, face, self.options.uv_tolerance * 10.0);
                pieces.push(Piece {
                    source: usage.source,
                    t0,
                    t1,
                    uv,
                    node_a: 0,
                    node_b: 0,
                });
            }
        }
        for cut_index in &face.cuts {
            let cut = &self.cuts[*cut_index];
            let side = if cut.facets[0].contains(&face_index) {
                0
            } else {
                1
            };
            let other_side = 1 - side;
            let other_facets = &cut.facets[other_side];
            let source = &self.sources[cut.source];
            for pair in source.events.windows(2) {
                let (t0, t1) = (pair[0].t, pair[1].t);
                if t1 - t0 <= 1e-12 {
                    continue;
                }
                let raw_uv = collect_uv(&cut.uv[side], &source.params, t0, t1);
                let Some(uv) = align_piece_uv(raw_uv, face, options)? else {
                    continue;
                };
                if uv.len() < 2 || piece_degenerate(source, t0, t1, &uv, options) {
                    continue;
                }
                if !piece_inside_face(&uv, face, options.uv_tolerance) {
                    continue;
                }
                // 交线片只有在**两张曲面各自的面域**内才是共享边界；只在
                // 一侧面域内时它不改变另一侧的里外判定，保留会产生裸边。
                // 同一曲面上可能有多张面（球切片），任一张包含即可。
                let raw_other = collect_uv(&cut.uv[other_side], &source.params, t0, t1);
                let mut other_ok = false;
                for other_face in other_facets {
                    let other_face_ref = &self.faces[*other_face];
                    if let Some(uv_other) =
                        align_piece_uv(raw_other.clone(), other_face_ref, options)?
                    {
                        if piece_inside_face(&uv_other, other_face_ref, options.uv_tolerance) {
                            other_ok = true;
                            break;
                        }
                    }
                }
                if !other_ok {
                    continue;
                }
                let mut uv = uv;
                snap_piece_seam_uv(&mut uv, face, self.options.uv_tolerance * 10.0);
                pieces.push(Piece {
                    source: cut.source,
                    t0,
                    t1,
                    uv,
                    node_a: 0,
                    node_b: 0,
                });
            }
        }

        let mut nodes: Vec<Node> = Vec::new();
        let mut node_index = NodeIndex::new(options.tolerance * 10.0);
        for piece in pieces.iter_mut() {
            let start = *piece.uv.first().unwrap();
            let end = *piece.uv.last().unwrap();
            let start_point = self.sources[piece.source].point_at(piece.t0);
            let end_point = self.sources[piece.source].point_at(piece.t1);
            piece.node_a = push_node(
                &mut nodes,
                &mut node_index,
                start,
                start_point,
                face,
                options,
            );
            piece.node_b = push_node(&mut nodes, &mut node_index, end, end_point, face, options);
        }

        weld_pinched_pole_nodes(&mut nodes, &mut pieces, options.tolerance * 10.0);
        let regions = trace_regions(&nodes, &pieces, face, options)?;

        Ok(FacePlan {
            face: face_index,
            nodes,
            pieces,
            regions,
        })
    }

    /* ───────────── 选择 ───────────── */

    fn select(
        &self,
        plans: &[FacePlan],
        op: BooleanOp,
        options: &CurvedBooleanOptions,
    ) -> AdvResult<Vec<KeptRegion>> {
        let mut kept: Vec<KeptRegion> = Vec::new();
        for (plan_index, plan) in plans.iter().enumerate() {
            let face = &self.faces[plan.face];
            let mut projector = Projector::new(face.surface.clone())?;
            let other = &self.classifiers[1 - face.solid.index()];
            for (region_index, region) in plan.regions.iter().enumerate() {
                let point = projector.eval(region.sample)?;
                let partials = projector.derivatives(region.sample)?;
                let normal = partials.du.cross(partials.dv).normalized().ok_or_else(|| {
                    AdvError::new(
                        "boolean.curved-normal",
                        format!("面 {} 在区域采样点处法向退化", plan.face),
                    )
                })? * face.orientation;
                let offset = options.classification_offset;
                let outside = other.contains(point + normal * offset, options.tolerance);
                let inside = other.contains(point - normal * offset, options.tolerance);
                let (Some(outside), Some(inside)) = (outside, inside) else {
                    return Err(AdvError::new(
                        "boolean.curved-classify",
                        format!(
                            "区域分类失败（面 {}，UV 采样点 {:?} 两侧射线都落在边界附近）；\
                             可调 classification_offset",
                            plan.face, region.sample
                        ),
                    ));
                };

                let keep = match (face.solid, op) {
                    (SolidId::First, BooleanOp::Union) => !outside,
                    (SolidId::First, BooleanOp::Intersection) => inside,
                    (SolidId::First, BooleanOp::Difference) => !inside,
                    (SolidId::Second, BooleanOp::Union) => !outside,
                    (SolidId::Second, BooleanOp::Intersection) => inside,
                    (SolidId::Second, BooleanOp::Difference) => outside && inside,
                };
                if !keep {
                    continue;
                }
                // 输出区域总是按**正 UV 面积**重建；输入外环可能是负面积
                // （例如带孔实体的内圆柱壁，外法向与曲面法向相反）。输出面
                // 的 `reversed` 要复现输入 face 的外法向，而不是复现输入环的
                // 绕向：orientation = ±1 就是相对 du×dv 的外法向符号。
                let op_flip = face.solid == SolidId::Second && op == BooleanOp::Difference;
                let reversed = (face.orientation < 0.0) ^ op_flip;
                kept.push(KeptRegion {
                    plan: plan_index,
                    region: region_index,
                    face: plan.face,
                    reversed,
                });
            }
        }
        Ok(kept)
    }
}

/* ───────────────────────── 平面图追踪 ───────────────────────── */

fn placement_of(uv: Uv, face: &AnalysisFace, options: &CurvedBooleanOptions) -> i64 {
    let turn_along = |value: f64, range: [f64; 2], period: Option<f64>| -> i64 {
        let Some(period) = period else {
            return 0;
        };
        if period <= 0.0 {
            return 0;
        }
        let turns = (value - range[0]) / period;
        let tolerance = options.uv_tolerance / period;
        let rounded = turns.round();
        if (turns - rounded).abs() <= tolerance.max(1e-6) {
            rounded as i64
        } else {
            0
        }
    };
    let u_turn = turn_along(uv[0], face.u_range, face.period_u);
    let v_turn = turn_along(uv[1], face.v_range, face.period_v);
    // 单 i64 编码两个方向的分支序号（只用于相等判定）：高 32 位 u、低 32 位 v。
    ((u_turn & 0xffff_ffff) << 32) | (v_turn & 0xffff_ffff)
}

/// 把片段端点的 UV 贴到周期参数域的接缝上。
///
/// 数值 S-S 的收敛残差会让「理论上落在接缝上」的交线端点差出 1e-5 量级
/// （实测圆环面 × 平面：端点 v = 2π − 4.3e-5）。节点放置序号按
/// `round((v − v_min)/period)` 计算，4.3e-5 的偏差就会把接缝端点归到 v=0
/// 分支、与另一分支的边界节点焊在一起，平面图退化成一个大环、追踪不出面域。
fn snap_piece_seam_uv(uv: &mut [Uv], face: &AnalysisFace, tolerance: f64) {
    let snap = |value: f64, range: [f64; 2]| -> f64 {
        if (value - range[0]).abs() <= tolerance {
            return range[0];
        }
        if (value - range[1]).abs() <= tolerance {
            return range[1];
        }
        value
    };
    if uv.len() < 2 {
        return;
    }
    let last = uv.len() - 1;
    for index in [0, last] {
        if face.period_u.is_some() {
            uv[index][0] = snap(uv[index][0], face.u_range);
        }
        if face.period_v.is_some() {
            uv[index][1] = snap(uv[index][1], face.v_range);
        }
    }
}

/// 节点焊接的空间哈希：旧实现每次插入都线性扫全部节点（O(n²) 次 3D 距离），
/// 节点多时（上百）会拖住切分。这里按 `weld` 尺寸把节点分格，只检查相邻
/// 27 格；代价 O(1) 且合并语义不变（同一 `placement` 且 3D 距离 <= weld，
/// 命中多个时仍返回下标最小的那个）。
struct NodeIndex {
    weld: f64,
    buckets: HashMap<(i64, i64, i64, i64), Vec<usize>>,
}

impl NodeIndex {
    fn new(weld: f64) -> Self {
        Self {
            weld: weld.max(0.0),
            buckets: HashMap::new(),
        }
    }

    fn cell(&self, point: Point3) -> (i64, i64, i64) {
        let weld = self.weld;
        (
            (point.x / weld).floor() as i64,
            (point.y / weld).floor() as i64,
            (point.z / weld).floor() as i64,
        )
    }

    fn push(
        &mut self,
        nodes: &mut Vec<Node>,
        uv: Uv,
        point: Point3,
        face: &AnalysisFace,
        options: &CurvedBooleanOptions,
    ) -> usize {
        let placement = placement_of(uv, face, options);
        let weld = options.tolerance * 10.0;
        if !weld.is_finite() || weld <= 0.0 {
            // 容差退化时回退到旧的线性扫描（正常配置不会走到）。
            for (index, existing) in nodes.iter().enumerate() {
                if existing.placement == placement && existing.point.distance_to(point) <= weld {
                    return index;
                }
            }
            nodes.push(Node {
                uv,
                point,
                placement,
            });
            return nodes.len() - 1;
        }
        if (self.weld - weld).abs() > 0.0 {
            self.weld = weld;
            self.buckets.clear();
        }
        let (cx, cy, cz) = self.cell(point);
        let mut found: Option<usize> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(indices) = self.buckets.get(&(placement, cx + dx, cy + dy, cz + dz))
                    {
                        for &index in indices {
                            let existing = &nodes[index];
                            if existing.placement == placement
                                && existing.point.distance_to(point) <= weld
                                && found.map(|best: usize| index < best).unwrap_or(true)
                            {
                                found = Some(index);
                            }
                        }
                    }
                }
            }
        }
        if let Some(index) = found {
            return index;
        }
        let index = nodes.len();
        nodes.push(Node {
            uv,
            point,
            placement,
        });
        self.buckets
            .entry((placement, cx, cy, cz))
            .or_default()
            .push(index);
        index
    }
}

fn push_node(
    nodes: &mut Vec<Node>,
    index: &mut NodeIndex,
    uv: Uv,
    point: Point3,
    face: &AnalysisFace,
    options: &CurvedBooleanOptions,
) -> usize {
    index.push(nodes, uv, point, face, options)
}

/// 退化极点（锥顶/球极）在 UV 里是**一个 3D 点、两个 u 分支**：环的两条
/// seam 在极点相遇，但它们的参数方向不可辨认（球极沿用相邻采样的 u、锥顶
/// 的接缝定位把两侧放在 u 的两端）。若按 `(placement, 3D 点)` 聚类，极点会
/// 变成两个度为 1 的节点 → 平面图不闭合、追踪不到区域。
///
/// 判据：**度为 1 且 3D 位置重合**的两个节点是同一个退化极点（正常环上同一
/// 位置的两个接缝端点度为 2；被丢弃的切割片端点不会 3D 重合）。焊上后
/// 环的多边形从两段 seam 的 uv 直接连出退化极点处的"横边"（矩形宽度由环的
/// 其余部分给出），既不改几何也不伪造边。
fn weld_pinched_pole_nodes(nodes: &mut [Node], pieces: &mut [Piece], tolerance: f64) {
    if nodes.len() < 2 || pieces.is_empty() {
        return;
    }
    let mut degree = vec![0usize; nodes.len()];
    for piece in pieces.iter() {
        if piece.node_a == piece.node_b {
            degree[piece.node_a] += 2;
        } else {
            degree[piece.node_a] += 1;
            degree[piece.node_b] += 1;
        }
    }
    let candidates: Vec<usize> = (0..nodes.len())
        .filter(|index| degree[*index] == 1)
        .collect();
    if candidates.len() < 2 {
        return;
    }
    let mut parent: Vec<usize> = (0..nodes.len()).collect();
    fn find(parent: &mut [usize], index: usize) -> usize {
        let mut root = index;
        while parent[root] != root {
            root = parent[root];
        }
        let mut current = index;
        while parent[current] != root {
            let next = parent[current];
            parent[current] = root;
            current = next;
        }
        root
    }
    for (offset, left) in candidates.iter().enumerate() {
        for right in candidates.iter().skip(offset + 1) {
            if nodes[*left].point.distance_to(nodes[*right].point) <= tolerance {
                let left_root = find(&mut parent, *left);
                let right_root = find(&mut parent, *right);
                if left_root != right_root {
                    parent[right_root] = left_root;
                }
            }
        }
    }
    for piece in pieces.iter_mut() {
        piece.node_a = find(&mut parent, piece.node_a);
        piece.node_b = find(&mut parent, piece.node_b);
    }
}

fn trace_regions(
    nodes: &[Node],
    pieces: &[Piece],
    face: &AnalysisFace,
    options: &CurvedBooleanOptions,
) -> AdvResult<Vec<Region>> {
    if pieces.is_empty() {
        return Err(AdvError::new(
            "boolean.curved-region",
            format!(
                "面 {}（{}）没有可用片段；交线可能与面域不相交",
                face.input,
                face.surface.kind()
            ),
        ));
    }
    let mut outgoing: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    let mut half_edges: Vec<(usize, bool)> = Vec::with_capacity(pieces.len() * 2);
    for (index, piece) in pieces.iter().enumerate() {
        let forward = half_edges.len();
        half_edges.push((index, true));
        half_edges.push((index, false));
        outgoing[piece.node_a].push(forward);
        outgoing[piece.node_b].push(forward + 1);
    }
    let mut angle_of: Vec<f64> = vec![0.0; half_edges.len()];
    for (half, &(piece_index, forward)) in half_edges.iter().enumerate() {
        angle_of[half] = piece_outgoing_angle(&pieces[piece_index], forward);
    }
    for list in outgoing.iter_mut() {
        list.sort_by(|left, right| angle_of[*left].total_cmp(&angle_of[*right]));
    }
    let mut position: Vec<usize> = vec![0; half_edges.len()];
    for list in &outgoing {
        for (slot, half) in list.iter().enumerate() {
            position[*half] = slot;
        }
    }
    let next_of = |half: usize| -> usize {
        let (piece_index, forward) = half_edges[half];
        let piece = &pieces[piece_index];
        let end_node = if forward { piece.node_b } else { piece.node_a };
        let twin = if forward { half + 1 } else { half - 1 };
        let list = &outgoing[end_node];
        if list.len() <= 1 {
            return twin;
        }
        let slot = position[twin];
        list[(slot + list.len() - 1) % list.len()]
    };
    let mut visited = vec![false; half_edges.len()];
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    for start in 0..half_edges.len() {
        if visited[start] {
            continue;
        }
        let mut cycle: Vec<usize> = Vec::new();
        let mut current = start;
        let mut guard = 0usize;
        loop {
            if visited[current] {
                break;
            }
            visited[current] = true;
            cycle.push(current);
            current = next_of(current);
            guard += 1;
            if current == start || guard > half_edges.len() + 2 {
                break;
            }
        }
        if current == start && !cycle.is_empty() {
            cycles.push(cycle);
        }
    }
    struct Cycle {
        half_edges: Vec<usize>,
        polygon: Vec<Uv>,
        area: f64,
        left_sample: Option<Uv>,
    }
    let mut traced: Vec<Cycle> = Vec::new();
    let mut positive_count = 0usize;
    for cycle in &cycles {
        let polygon = cycle_polygon(&half_edges, pieces, cycle);
        if polygon.len() < 3 {
            continue;
        }
        let area = signed_area(&polygon);
        if area.abs() <= 1e-14 {
            continue;
        }
        if area > 0.0 {
            positive_count += 1;
            if positive_count > MAX_REGIONS_PER_PLAN {
                return Err(AdvError::new(
                    "boolean.curved-region-count",
                    format!(
                        "面 {}（{}）面域切分区域数超过单面上限 {MAX_REGIONS_PER_PLAN}（共 {} 个候选环）：\
                         交线在参数域里很可能存在尖角/退化段导致过度切分，已提前中止",
                        face.input,
                        face.surface.kind(),
                        cycles.len()
                    ),
                ));
            }
        }
        let left_sample = side_sample(&half_edges, pieces, cycle, &polygon, area > 0.0);
        traced.push(Cycle {
            half_edges: cycle.clone(),
            polygon,
            area,
            left_sample,
        });
    }

    let positive: Vec<usize> = (0..traced.len())
        .filter(|index| traced[*index].area > 0.0)
        .collect();
    let negative: Vec<usize> = (0..traced.len())
        .filter(|index| traced[*index].area < 0.0)
        .collect();
    if positive.is_empty() {
        return Err(AdvError::new(
            "boolean.curved-region",
            format!(
                "面 {}（{}）追踪不到正面积区域；片段可能没有闭合（交线不在面内）",
                face.input,
                face.surface.kind()
            ),
        ));
    }
    // 洞归属：负环的**左侧**采样点（有界区域一侧）落在某个正环内，且面积
    // 严格更小。反向同一段边界（无切割面时）的外环也满足“包含”，但面积相等，
    // 用相对 epsilon 排除，避免浮点误差把外环误挂成洞。
    let mut hole_owner: Vec<Option<usize>> = vec![None; traced.len()];
    for &hole in &negative {
        let hole_area = traced[hole].area.abs();
        let Some(sample) = traced[hole].left_sample else {
            continue;
        };
        let mut best: Option<(usize, f64)> = None;
        for &outer in &positive {
            if traced[outer].area <= hole_area * (1.0 + 1e-9) {
                continue;
            }
            // 洞/外环数量都很小（个位数），逐对做单遍判定比给所有正环建索引便宜。
            if point_in_polygon_fast(sample, &traced[outer].polygon)
                && best
                    .map(|(_, best_area)| traced[outer].area < best_area)
                    .unwrap_or(true)
            {
                best = Some((outer, traced[outer].area));
            }
        }
        if let Some((outer, _)) = best {
            hole_owner[hole] = Some(outer);
        }
    }

    let mut regions: Vec<Region> = Vec::new();
    for &outer in &positive {
        // 区域分类采样点：优先取多边形内部「离边界最远」的点（近似不可达
        // 极点），而不是第一条片段的左侧偏移点。两条交线在切点处相切时，
        // 片段端点可能恰好落在切点附近，偏移 1e-5 的两点会同时落在另一实体
        // 表面的一侧 → 分类翻转（垂直轴交圆柱并/差曾因此把「内部带」留下，
        // 边使用次数变成 3）。网格采样只依赖区域多边形本身，与片段顺序无关。
        let holes: Vec<Vec<(usize, bool)>> = negative
            .iter()
            .filter(|hole| hole_owner[**hole] == Some(outer))
            .map(|hole| cycle_to_pieces(&half_edges, &traced[*hole].half_edges))
            .collect();
        let hole_polygons: Vec<Vec<Uv>> = negative
            .iter()
            .filter(|hole| hole_owner[**hole] == Some(outer))
            .map(|hole| cycle_polygon(&half_edges, pieces, &traced[*hole].half_edges))
            .collect();
        let sample = pole_of_inaccessibility(&traced[outer].polygon, &hole_polygons)
            .or(traced[outer].left_sample);
        let Some(sample) = sample else {
            continue;
        };
        regions.push(Region {
            outer: cycle_to_pieces(&half_edges, &traced[outer].half_edges),
            holes,
            sample,
        });
    }

    // 区域必须落在面域内（周期面把采样点平移进面域）。
    let mut filtered: Vec<Region> = Vec::new();
    for region in regions {
        let sample = region.sample;
        match face_contains_uv(face, sample, options.uv_tolerance * 10.0) {
            Some(false) => {}
            _ => filtered.push(region),
        }
    }
    if filtered.is_empty() {
        return Err(AdvError::new(
            "boolean.curved-region",
            format!(
                "面 {}（{}）的区域都不在面域内；交线可能与面域不相交",
                face.input,
                face.surface.kind()
            ),
        ));
    }
    Ok(filtered)
}

/// 环的有向边界内侧/外侧采样点：`left = true` 取左法向（有界面一侧）。
///
/// 每个片段只取若干「弧长比例中点」作为候选（不再遍历片段的每个采样点），
/// 每条候选只做一次点在多边形内判定；否则上千采样点的交线片段会让
/// `O(采样点 × 多边形点数)` 的判定主导布尔耗时。
fn side_sample(
    half_edges: &[(usize, bool)],
    pieces: &[Piece],
    cycle: &[usize],
    polygon: &[Uv],
    want_inside: bool,
) -> Option<Uv> {
    let (u_min, u_max, v_min, v_max) = polygon_extent(polygon);
    let epsilon = (((u_max - u_min).max(v_max - v_min)) * 1e-4).max(1e-12);
    for &half in cycle {
        let (piece_index, forward) = half_edges[half];
        let piece = &pieces[piece_index];
        for fraction in [0.5_f64, 0.25, 0.75, 0.1, 0.9] {
            let Some((middle, tangent)) = polyline_query_directed(&piece.uv, forward, fraction)
            else {
                continue;
            };
            let length = (tangent[0] * tangent[0] + tangent[1] * tangent[1]).sqrt();
            if length <= 0.0 {
                continue;
            }
            let left_normal = [-tangent[1] / length, tangent[0] / length];
            let candidate = [
                middle[0] + left_normal[0] * epsilon,
                middle[1] + left_normal[1] * epsilon,
            ];
            // 正环：左法向在环内；负环（洞/外环反向）左法向在环外。按期望
            // 语义接受，避免在第一个片段就失败后把整个大环扫一遍。
            // 这里通常只查 1~2 个候选就返回，建索引不划算，用单遍融合判定。
            if point_in_polygon_fast(candidate, polygon) == want_inside {
                return Some(candidate);
            }
        }
    }
    let center = centroid(polygon);
    point_in_polygon_fast(center, polygon).then_some(center)
}

/// 折线上按弧长比例取点与切向（`forward = false` 时按反向遍历）。
///
/// 不再为反向片段 clone 一份点列：`forward` 决定窗口的取向与顺序，运算与
/// 「先反转点列再调用旧实现」逐位一致（每段长度对称，累加/取点顺序不变）。
fn polyline_query_directed(points: &[Uv], forward: bool, fraction: f64) -> Option<(Uv, Uv)> {
    if points.len() < 2 {
        return None;
    }
    let count = points.len();
    let segment = |index: usize| -> (Uv, Uv) {
        if forward {
            (points[index], points[index + 1])
        } else {
            (points[count - 1 - index], points[count - 2 - index])
        }
    };
    let mut total = 0.0;
    for index in 0..count - 1 {
        let (start, end) = segment(index);
        total += uv_distance(start, end);
    }
    if total <= 0.0 {
        return None;
    }
    let mut remaining = total * fraction.clamp(0.0, 1.0);
    for index in 0..count - 1 {
        let (start, end) = segment(index);
        let length = uv_distance(start, end);
        if remaining <= length {
            let ratio = if length > 0.0 {
                remaining / length
            } else {
                0.0
            };
            let point = [
                start[0] + (end[0] - start[0]) * ratio,
                start[1] + (end[1] - start[1]) * ratio,
            ];
            return Some((point, [end[0] - start[0], end[1] - start[1]]));
        }
        remaining -= length;
    }
    let (start, end) = segment(count - 2);
    Some((end, [end[0] - start[0], end[1] - start[1]]))
}

/// 多边形内部离边界最远点的近似（网格采样）：用于区域分类的稳定内点。
///
/// 只依赖多边形本身；与片段/事件顺序无关，避免在两条交线相切处因片段的
/// 首个偏移点落在切点附近而得到错误的里外判定。
fn pole_of_inaccessibility(polygon: &[Uv], holes: &[Vec<Uv>]) -> Option<Uv> {
    if polygon.len() < 3 {
        return None;
    }
    let (u_min, u_max, v_min, v_max) = polygon_extent(polygon);
    let (du, dv) = (u_max - u_min, v_max - v_min);
    if du <= 0.0 || dv <= 0.0 {
        return None;
    }
    // 交线片段的多边形动辄上千个点；判别内点只需要区域的「形状」，因此
    // 用抽稀后的边界做网格打分，最后再用完整多边形复核候选点，避免
    // O(网格 × 全部采样点) 把布尔耗时放大一个量级。
    let step = (polygon.len() / 96).max(1);
    let coarse: Vec<Uv> = polygon.iter().step_by(step).copied().collect();
    if coarse.len() < 3 {
        return None;
    }
    const GRID: usize = 16;
    // 同一 coarse 多边形在 256 个网格点上反复判定：建一次边表/分箱索引。
    let coarse_index = PolygonIndex::new(&coarse, 1e-12);
    let hole_index: Vec<PolygonIndex> = holes
        .iter()
        .filter(|hole| hole.len() >= 3)
        .map(|hole| PolygonIndex::new(hole, 1e-12))
        .collect();
    let mut best: Option<(f64, Uv)> = None;
    for i in 0..GRID {
        for j in 0..GRID {
            let u = u_min + du * (i as f64 + 0.5) / GRID as f64;
            let v = v_min + dv * (j as f64 + 0.5) / GRID as f64;
            let candidate = [u, v];
            if !coarse_index.inside_or_boundary(candidate) {
                continue;
            }
            // 带孔区域（例如盒面上的球形洞）的内点必须落在所有洞之外，
            // 否则分类会把「洞内」当成区域内部。
            if hole_index
                .iter()
                .any(|hole| hole.inside_or_boundary(candidate))
            {
                continue;
            }
            // 内点必然不在边界上：一次全边表遍历同时得到 clearance
            // （旧实现是「点内判定」+「边界距离」两次 O(n) 遍历）。
            let clearance = coarse_index.min_distance_sq_all(candidate).sqrt();
            if best
                .map(|(best_clearance, _)| clearance > best_clearance)
                .unwrap_or(true)
            {
                best = Some((clearance, candidate));
            }
        }
    }
    // 网格可能落在很窄的区域外（或抽稀后形状失真）；用完整多边形复核，
    // 退化时交由调用方回退到片段偏移点。
    let best = best.map(|(_, point)| point)?;
    if !point_in_polygon_fast(best, polygon)
        || holes
            .iter()
            .any(|hole| hole.len() >= 3 && point_in_polygon_fast(best, hole))
    {
        return None;
    }
    Some(best)
}

fn cycle_to_pieces(half_edges: &[(usize, bool)], cycle: &[usize]) -> Vec<(usize, bool)> {
    cycle.iter().map(|half| half_edges[*half]).collect()
}

fn cycle_polygon(half_edges: &[(usize, bool)], pieces: &[Piece], cycle: &[usize]) -> Vec<Uv> {
    let mut polygon: Vec<Uv> = Vec::new();
    for &half in cycle {
        let (piece_index, forward) = half_edges[half];
        let uv = &pieces[piece_index].uv;
        // 直接按方向写出（不再为每个片段 clone 一份点列）；只对每个片段的
        // 首点做与旧实现相同的「与上一段末点重合则跳过」判定。
        if forward {
            for (index, &point) in uv.iter().enumerate() {
                if index == 0 {
                    if let Some(last) = polygon.last().copied() {
                        if uv_distance(last, point) <= 1e-12 {
                            continue;
                        }
                    }
                }
                polygon.push(point);
            }
        } else {
            for (index, &point) in uv.iter().rev().enumerate() {
                if index == 0 {
                    if let Some(last) = polygon.last().copied() {
                        if uv_distance(last, point) <= 1e-12 {
                            continue;
                        }
                    }
                }
                polygon.push(point);
            }
        }
    }
    polygon
}

fn piece_outgoing_angle(piece: &Piece, forward: bool) -> f64 {
    // 不再 clone 整条片段：正/反向各按窗口顺序取「第一个长度 > 1e-12 的方向」。
    let uv = &piece.uv;
    let start = if forward { uv[0] } else { uv[uv.len() - 1] };
    let mut found = None;
    if forward {
        for point in uv.iter().skip(1) {
            let du = point[0] - start[0];
            let dv = point[1] - start[1];
            if du * du + dv * dv > 1e-24 {
                found = Some(dv.atan2(du));
                break;
            }
        }
    } else {
        for point in uv.iter().rev().skip(1) {
            let du = point[0] - start[0];
            let dv = point[1] - start[1];
            if du * du + dv * dv > 1e-24 {
                found = Some(dv.atan2(du));
                break;
            }
        }
    }
    if let Some(angle) = found {
        return angle;
    }
    let first = uv[0];
    let last = uv[uv.len() - 1];
    let angle = (last[1] - first[1]).atan2(last[0] - first[0]);
    if forward {
        angle
    } else {
        angle + std::f64::consts::PI
    }
}

fn centroid(polygon: &[Uv]) -> Uv {
    if polygon.is_empty() {
        return [0.0, 0.0];
    }
    let mut sum = [0.0, 0.0];
    for uv in polygon {
        sum[0] += uv[0];
        sum[1] += uv[1];
    }
    let count = polygon.len() as f64;
    [sum[0] / count, sum[1] / count]
}

fn polygon_ranges(polygon: &[Uv]) -> ([f64; 2], [f64; 2]) {
    let mut u = [f64::INFINITY, f64::NEG_INFINITY];
    let mut v = [f64::INFINITY, f64::NEG_INFINITY];
    for uv in polygon {
        u[0] = u[0].min(uv[0]);
        u[1] = u[1].max(uv[0]);
        v[0] = v[0].min(uv[1]);
        v[1] = v[1].max(uv[1]);
    }
    (u, v)
}

fn polygon_extent(polygon: &[Uv]) -> (f64, f64, f64, f64) {
    let (u, v) = polygon_ranges(polygon);
    (u[0], u[1], v[0], v[1])
}

/* ───────────────────────── 装配 ───────────────────────── */

fn assemble(
    analysis: &Analysis,
    plans: &[FacePlan],
    kept: &[KeptRegion],
    options: &CurvedBooleanOptions,
) -> AdvResult<Assembled> {
    let mut builder = OutputBuilder::new(options);
    for kept_region in kept {
        let plan = &plans[kept_region.plan];
        let region = &plan.regions[kept_region.region];
        let mut loops: Vec<OutLoop> = Vec::new();
        loops.push(OutLoop {
            kind: LoopKind::Outer,
            pieces: region.outer.clone(),
        });
        for hole in &region.holes {
            loops.push(OutLoop {
                kind: LoopKind::Inner,
                pieces: hole.clone(),
            });
        }
        builder.add_face(analysis, plan, kept_region.reversed, &loops)?;
    }
    builder.finish(options)
}

/// 球极点处经度无定义：混合从极点到非极点的采样时，把极点采样的 `u`
/// 贴到相邻非极点采样上。否则 2D trim 折线会在极点处出现 π/2 量级的 `u`
/// 跳变（3D 几何没问题，但 pcurve 不可导/不可拟合）。
fn normalize_pole_uv(surface: &Surface, uv: &mut [Uv]) {
    let Surface::Sphere(_) = surface else {
        return;
    };
    let pole = std::f64::consts::FRAC_PI_2 - 1e-9;
    if uv.len() < 2 {
        return;
    }
    let count = uv.len();
    for index in 0..count {
        if uv[index][1].abs() < pole {
            continue;
        }
        let replacement = (0..count)
            .filter(|other| (*other as i64 - index as i64).abs() <= 4 && *other != index)
            .filter(|other| uv[*other][1].abs() < pole)
            .min_by_key(|other| (*other as i64 - index as i64).unsigned_abs())
            .map(|other| uv[other][0]);
        if let Some(value) = replacement {
            uv[index][0] = value;
        }
    }
}

struct OutputBuilder {
    tolerance: f64,
    /// `Some(tol)` 时把边/trim 拟合为 NURBS；`None` 保持折线。
    fit_tolerance: Option<f64>,
    nurbs_edges: usize,
    nurbs_trims: usize,
    fit_failures: usize,
    fit_max_error: f64,
    surfaces: Vec<Surface>,
    vertices: Vec<Point3>,
    curves: Vec<Curve>,
    edges: Vec<Edge>,
    edge_map: HashMap<(usize, u64, u64), usize>,
    edge_uses: Vec<usize>,
    edge_faces: Vec<Vec<(usize, bool)>>,
    trims: Vec<Trim>,
    loops: Vec<Loop>,
    faces: Vec<Face>,
    attributes: Vec<geom_core::brep::FaceAttributes>,
    warnings: Vec<String>,
}

impl OutputBuilder {
    fn new(options: &CurvedBooleanOptions) -> Self {
        Self {
            tolerance: options.tolerance,
            fit_tolerance: options.fit_nurbs.then_some(options.fit_tolerance),
            nurbs_edges: 0,
            nurbs_trims: 0,
            fit_failures: 0,
            fit_max_error: 0.0,
            surfaces: Vec::new(),
            vertices: Vec::new(),
            curves: Vec::new(),
            edges: Vec::new(),
            edge_map: HashMap::new(),
            edge_uses: Vec::new(),
            edge_faces: Vec::new(),
            trims: Vec::new(),
            loops: Vec::new(),
            faces: Vec::new(),
            attributes: Vec::new(),
            warnings: Vec::new(),
        }
    }

    fn add_face(
        &mut self,
        analysis: &Analysis,
        plan: &FacePlan,
        reversed: bool,
        loops: &[OutLoop],
    ) -> AdvResult<()> {
        let face = &analysis.faces[plan.face];
        let surface_index = match self.surfaces.iter().position(|s| *s == face.surface) {
            Some(index) => index,
            None => {
                self.surfaces.push(face.surface.clone());
                self.surfaces.len() - 1
            }
        };
        let mut loop_indices: Vec<usize> = Vec::with_capacity(loops.len());
        for out_loop in loops {
            let mut trim_indices: Vec<usize> = Vec::with_capacity(out_loop.pieces.len());
            for &(piece_index, forward) in &out_loop.pieces {
                let piece = &plan.pieces[piece_index];
                let trim = self.add_piece_trim(analysis, plan.face, piece, forward)?;
                trim_indices.push(trim);
            }
            if trim_indices.is_empty() {
                continue;
            }
            let loop_index = self.loops.len();
            self.loops.push(Loop {
                kind: out_loop.kind,
                trims: trim_indices,
            });
            loop_indices.push(loop_index);
        }
        if loop_indices.is_empty() {
            return Ok(());
        }
        self.faces.push(Face {
            surface: surface_index,
            loops: loop_indices,
            reversed,
        });
        self.attributes
            .push(geom_core::brep::FaceAttributes::default());
        Ok(())
    }

    fn add_piece_trim(
        &mut self,
        analysis: &Analysis,
        face_index: usize,
        piece: &Piece,
        forward: bool,
    ) -> AdvResult<usize> {
        let source = &analysis.sources[piece.source];
        let key = (
            piece.source,
            (piece.t0 * 1e12).round() as u64,
            (piece.t1 * 1e12).round() as u64,
        );
        let edge_index = match self.edge_map.get(&key).copied() {
            Some(index) => index,
            None => {
                let points = source.range_points(piece.t0, piece.t1);
                if points.len() < 2 {
                    return Err(AdvError::new(
                        "boolean.curved-edge",
                        "片段采样少于 2 点，无法建边",
                    ));
                }
                let closed = points[0].approx_eq(*points.last().unwrap(), self.tolerance * 10.0);
                let edge_curve = self.edge_curve(&points, closed);
                let curve_index = self.curves.len();
                self.curves.push(edge_curve);
                let start = self.weld_vertex(points[0]);
                let end = self.weld_vertex(*points.last().unwrap());
                let edge_index = self.edges.len();
                self.edges.push(Edge {
                    curve: curve_index,
                    vertex_start: Some(start),
                    vertex_end: Some(end),
                    tolerance: self.tolerance * 10.0,
                    domain: None,
                });
                self.edge_map.insert(key, edge_index);
                self.edge_uses.push(0);
                self.edge_faces.push(Vec::new());
                edge_index
            }
        };
        self.edge_uses[edge_index] += 1;
        self.edge_faces[edge_index].push((face_index, forward));
        let mut uv: Vec<Uv> = piece.uv.clone();
        if !forward {
            uv.reverse();
        }
        normalize_pole_uv(&analysis.faces[face_index].surface, &mut uv);
        let closed = uv
            .first()
            .zip(uv.last())
            .map(|(first, last)| uv_distance(*first, *last) <= self.tolerance * 10.0)
            .unwrap_or(false);
        let trim_curve = self.trim_curve(&uv, closed);
        let curve_2d = self.curves.len();
        self.curves.push(trim_curve);
        let curve_3d = self.edges[edge_index].curve;
        self.trims.push(Trim {
            curve_2d: Some(curve_2d),
            curve_3d: Some(curve_3d),
            edge: Some(edge_index),
            reversed: !forward,
            tolerance: self.tolerance * 10.0,
            start: None,
            end: None,
        });
        Ok(self.trims.len() - 1)
    }

    /// 输出 3D 边曲线：`fit_nurbs` 开启时尝试 NURBS，失败回退折线 + warning。
    fn edge_curve(&mut self, points: &[Point3], closed: bool) -> Curve {
        if let Some(tolerance) = self.fit_tolerance {
            match crate::nurbs_fit::fit_curve(points, tolerance) {
                Ok(result) => {
                    self.nurbs_edges += 1;
                    self.fit_max_error = self.fit_max_error.max(result.max_error);
                    return result.curve;
                }
                Err(failure) => {
                    self.fit_failures += 1;
                    if self.fit_failures <= 8 {
                        self.warnings.push(format!(
                            "fit-fallback: 3D 边（{} 点）拟合失败，回退折线：{}",
                            points.len(),
                            failure.message
                        ));
                    }
                }
            }
        }
        Curve::Polyline(PolylineCurve {
            reversed: false,
            points: points.to_vec(),
            closed,
        })
    }

    /// 输出 2D trim 曲线：与 3D 边同口径拟合；失败回退折线 + warning。
    fn trim_curve(&mut self, uv: &[Uv], closed: bool) -> Curve {
        if let Some(tolerance) = self.fit_tolerance {
            match crate::nurbs_fit::fit_curve_2d(uv, tolerance) {
                Ok(result) => {
                    self.nurbs_trims += 1;
                    self.fit_max_error = self.fit_max_error.max(result.max_error);
                    return result.curve;
                }
                Err(failure) => {
                    self.fit_failures += 1;
                    if self.fit_failures <= 8 {
                        self.warnings.push(format!(
                            "fit-fallback: 2D trim（{} 点）拟合失败，回退折线：{}",
                            uv.len(),
                            failure.message
                        ));
                    }
                }
            }
        }
        Curve::Polyline(PolylineCurve {
            reversed: false,
            points: uv.iter().map(|p| Point3::new(p[0], p[1], 0.0)).collect(),
            closed,
        })
    }

    fn weld_vertex(&mut self, point: Point3) -> usize {
        let tolerance = self.tolerance * 10.0;
        for (index, existing) in self.vertices.iter().enumerate() {
            if existing.distance_to(point) <= tolerance {
                return index;
            }
        }
        self.vertices.push(point);
        self.vertices.len() - 1
    }

    fn finish(&mut self, options: &CurvedBooleanOptions) -> AdvResult<Assembled> {
        let naked_edges = self.edge_uses.iter().filter(|uses| **uses != 2).count();
        if naked_edges != 0 && options.strict {
            return Err(AdvError::new(
                "boolean.curved-non-manifold",
                format!(
                    "装配后 {naked_edges} 条边使用次数 != 2（结果不水密）；\
                     输入可能有相切/重合面，或交线未在面域内闭合"
                ),
            ));
        }
        let mut brep = Brep::new(self.tolerance.max(1e-9));
        brep.surfaces = std::mem::take(&mut self.surfaces);
        brep.curves = std::mem::take(&mut self.curves);
        brep.trims = std::mem::take(&mut self.trims);
        brep.loops = std::mem::take(&mut self.loops);
        brep.faces = std::mem::take(&mut self.faces);
        brep.edges = std::mem::take(&mut self.edges);
        brep.vertices = std::mem::take(&mut self.vertices)
            .into_iter()
            .map(|point| Vertex {
                point,
                tolerance: self.tolerance * 10.0,
            })
            .collect();
        brep.face_attributes = std::mem::take(&mut self.attributes);
        if !brep.faces.is_empty() {
            brep.shells = connected_shells(&brep, naked_edges == 0);
            brep.flags.closed = brep.shells.iter().all(|shell| shell.closed);
            brep.flags.solid = brep.flags.closed;
            brep.flags.topology_complete = true;
            brep.validate().map_err(|errors| {
                AdvError::new(
                    "boolean.curved-invalid",
                    format!("装配结果未通过 Brep::validate：{errors}"),
                )
            })?;
            if naked_edges != 0 {
                self.warnings
                    .push(format!("非严格模式：{naked_edges} 条边使用次数 != 2"));
            }
        }
        if self.fit_failures > 0 {
            let failures = self.fit_failures;
            self.warnings.push(format!(
                "fit-fallback: 共 {failures} 条边/trim 拟合失败并回退折线"
            ));
        }
        Ok(Assembled {
            brep,
            naked_edges,
            nurbs_edges: self.nurbs_edges,
            nurbs_trims: self.nurbs_trims,
            fit_failures: self.fit_failures,
            fit_max_error: self.fit_max_error,
            warnings: std::mem::take(&mut self.warnings),
        })
    }
}

/* ───────────────────────── 分类器 ───────────────────────── */

#[derive(Clone)]
struct SolidClassifier {
    bbox: Box3,
    faces: Vec<ClassifierFace>,
}

#[derive(Clone)]
struct ClassifierFace {
    surface: Surface,
    /// 面域 UV 多边形的复用查询索引。
    region: PolygonIndex,
    /// 内环（孔）的查询索引。
    holes: Vec<PolygonIndex>,
    period_u: Option<f64>,
    period_v: Option<f64>,
    u_range: [f64; 2],
    v_range: [f64; 2],
    uv_scale: f64,
}

impl SolidClassifier {
    fn empty() -> Self {
        Self {
            bbox: Box3::new(Point3::ORIGIN, Point3::ORIGIN),
            faces: Vec::new(),
        }
    }

    fn from_faces(faces: &[AnalysisFace], solid: SolidId) -> Self {
        let mut points: Vec<Point3> = Vec::new();
        let mut classifier_faces: Vec<ClassifierFace> = Vec::new();
        for face in faces.iter().filter(|face| face.solid == solid) {
            points.push(face.bbox.min);
            points.push(face.bbox.max);
            let mut uv_scale: f64 = 1.0;
            for uv in &face.loop_uv {
                uv_scale = uv_scale.max(uv[0].abs()).max(uv[1].abs());
            }
            // 分类容差是 `uv_scale * 1e-9`。分析阶段的 loop_index 用
            // `uv_tolerance * 10` 建桶；只要它不小于分类容差，就能直接复用
            // （桶放大只会多查候选，不改变判定）。极端尺度下退回自建。
            let classifier_band = uv_scale * 1e-9;
            let region = if classifier_band <= face.loop_index.band() {
                face.loop_index.clone()
            } else {
                PolygonIndex::new(&face.loop_uv, classifier_band)
            };
            let holes = face
                .holes_uv
                .iter()
                .map(|polygon| PolygonIndex::new(polygon, classifier_band))
                .collect();
            classifier_faces.push(ClassifierFace {
                surface: face.surface.clone(),
                region,
                holes,
                period_u: face.period_u,
                period_v: face.period_v,
                u_range: face.u_range,
                v_range: face.v_range,
                uv_scale,
            });
        }
        Self {
            bbox: Box3::from_points(&points).unwrap_or(Box3::new(Point3::ORIGIN, Point3::ORIGIN)),
            faces: classifier_faces,
        }
    }

    fn contains(&self, point: Point3, tolerance: f64) -> Option<bool> {
        if self.faces.is_empty() {
            return Some(false);
        }
        let margin = tolerance * 10.0;
        if point.x < self.bbox.min.x - margin
            || point.x > self.bbox.max.x + margin
            || point.y < self.bbox.min.y - margin
            || point.y > self.bbox.max.y + margin
            || point.z < self.bbox.min.z - margin
            || point.z > self.bbox.max.z + margin
        {
            return Some(false);
        }
        for raw in RAY_DIRECTIONS {
            let direction = Vec3::new(raw[0], raw[1], raw[2]).normalized()?;
            if let Some(inside) = self.ray_parity(point, direction, tolerance) {
                return Some(inside);
            }
        }
        None
    }

    fn ray_parity(&self, point: Point3, direction: Vec3, tolerance: f64) -> Option<bool> {
        let mut crossings = 0usize;
        for face in &self.faces {
            let uv_tolerance = face.uv_scale * 1e-9;
            match &face.surface {
                Surface::Plane(plane) => {
                    let denominator = direction.dot(plane.normal);
                    if denominator.abs() <= 1e-12 {
                        continue;
                    }
                    let t = (plane.origin - point).dot(plane.normal) / denominator;
                    if t <= tolerance * 10.0 {
                        continue;
                    }
                    let uv = geom_ops::uv_project::plane_uv(plane, point + direction * t);
                    match face.region_test(uv, uv_tolerance) {
                        Some(true) => crossings += 1,
                        Some(false) => {}
                        None => return None,
                    }
                }
                Surface::Cylinder(cylinder) => {
                    let axis = cylinder.axis.normalized()?;
                    let x_axis = cylinder.x_axis.normalized()?;
                    let y_axis = axis.cross(x_axis);
                    let relative = point - cylinder.origin;
                    let radial = relative - axis * relative.dot(axis);
                    let direction_radial = direction - axis * direction.dot(axis);
                    let a = direction_radial.length_squared();
                    if a <= 1e-28 {
                        continue;
                    }
                    let b = 2.0 * radial.dot(direction_radial);
                    let c = radial.length_squared() - cylinder.radius * cylinder.radius;
                    let discriminant = b * b - 4.0 * a * c;
                    if discriminant < 0.0 {
                        continue;
                    }
                    let root = discriminant.sqrt();
                    for t in [(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)] {
                        if t <= tolerance * 10.0 {
                            continue;
                        }
                        let local = point + direction * t - cylinder.origin;
                        let v = local.dot(axis);
                        let radial_hit = local - axis * v;
                        let u = radial_hit.dot(y_axis).atan2(radial_hit.dot(x_axis));
                        let uv = [u.rem_euclid(std::f64::consts::TAU), v];
                        match face.region_test(uv, uv_tolerance) {
                            Some(true) => crossings += 1,
                            Some(false) => {}
                            None => return None,
                        }
                    }
                }
                Surface::Sphere(sphere) => {
                    let relative = point - sphere.center;
                    let a = direction.length_squared();
                    let b = 2.0 * relative.dot(direction);
                    let c = relative.length_squared() - sphere.radius * sphere.radius;
                    let discriminant = b * b - 4.0 * a * c;
                    if discriminant < 0.0 {
                        continue;
                    }
                    let root = discriminant.sqrt();
                    for t in [(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)] {
                        if t <= tolerance * 10.0 {
                            continue;
                        }
                        let local = point + direction * t - sphere.center;
                        let v = (local.z / sphere.radius).clamp(-1.0, 1.0).asin();
                        let u = local.y.atan2(local.x).rem_euclid(std::f64::consts::TAU);
                        match face.region_test([u, v], uv_tolerance) {
                            Some(true) => crossings += 1,
                            Some(false) => {}
                            None => return None,
                        }
                    }
                }
                Surface::Nurbs(_)
                | Surface::Cone(_)
                | Surface::Torus(_)
                | Surface::Revolution(_)
                | Surface::Extrusion(_) => {
                    let length = self.bbox.size().length() * 4.0 + 1.0;
                    let curve = Curve::Polyline(PolylineCurve {
                        reversed: false,
                        points: vec![point, point + direction * length],
                        closed: false,
                    });
                    let options = geom_nurbs::IntersectOptions {
                        tolerance: tolerance.max(1e-9),
                        ..geom_nurbs::IntersectOptions::default()
                    };
                    let hits = match intersect_curve_surface(&curve, &face.surface, &options) {
                        Ok(hits) => hits,
                        Err(_) => return None,
                    };
                    for hit in hits {
                        if hit.t * length <= tolerance * 10.0 {
                            continue;
                        }
                        match face.region_test([hit.u, hit.v], uv_tolerance) {
                            Some(true) => crossings += 1,
                            Some(false) => {}
                            None => return None,
                        }
                    }
                }
            }
        }
        Some(crossings % 2 == 1)
    }
}

impl ClassifierFace {
    fn region_test(&self, uv: Uv, tolerance: f64) -> Option<bool> {
        let mut uv = uv;
        if let Some(period) = self.period_u {
            let center = 0.5 * (self.u_range[0] + self.u_range[1]);
            uv[0] = unwrap_near(uv[0], center, period);
        }
        if let Some(period) = self.period_v {
            let center = 0.5 * (self.v_range[0] + self.v_range[1]);
            uv[1] = unwrap_near(uv[1], center, period);
        }
        if uv[1] < self.v_range[0] - tolerance * 10.0 || uv[1] > self.v_range[1] + tolerance * 10.0
        {
            return Some(false);
        }
        uv_in_face_parts(
            None,
            [0.0, 0.0],
            None,
            [0.0, 0.0],
            &self.region,
            &self.holes,
            uv,
            tolerance,
        )
    }
}

/* ───────── 点在多边形内：单遍融合 + 可复用的边表索引 ───────── */

/// 多边形查询索引的最小边数：更小的多边形用单遍直接判定，省掉建表开销。
const POLYGON_INDEX_MIN_EDGES: usize = 16;

/// 点到线段的平方距离。运算顺序与 `geom_ops::uv::distance_point_segment` 的
/// 内部一致（只把最后的 `sqrt` 推迟到比较处），因此 `sqrt(结果)` 与旧距离
/// 逐位相同。
#[inline]
fn point_segment_distance_sq(point: Uv, start: Uv, end: Uv) -> f64 {
    let delta = [end[0] - start[0], end[1] - start[1]];
    let len_sq = delta[0] * delta[0] + delta[1] * delta[1];
    let (du, dv) = (point[0] - start[0], point[1] - start[1]);
    if len_sq <= 0.0 {
        return du * du + dv * dv;
    }
    let t = ((du * delta[0] + dv * delta[1]) / len_sq).clamp(0.0, 1.0);
    let closest = [start[0] + delta[0] * t, start[1] + delta[1] * t];
    let ex = point[0] - closest[0];
    let ey = point[1] - closest[1];
    ex * ex + ey * ey
}

/// 射线法单边判定：`start = polygon[i]`、`end = polygon[i + 1]`，但按旧
/// `point_in_polygon` 的 `(current = i + 1, previous = i)` 取向计算交点横坐标，
/// 保证浮点比较逐位一致。
#[inline]
fn edge_crosses(start: Uv, end: Uv, point: Uv, inside: &mut bool) {
    if (end[1] > point[1]) != (start[1] > point[1]) {
        let x = (start[0] - end[0]) * (point[1] - end[1]) / (start[1] - end[1]) + end[0];
        if point[0] < x {
            *inside = !*inside;
        }
    }
}

/// 点在多边形内（含边界 1e-12）：一次遍历同时做射线奇偶与最近边距离，
/// 取代旧实现「先一遍边界距离（每边 sqrt）、再一遍射线法」。
fn point_in_polygon_fast(point: Uv, polygon: &[Uv]) -> bool {
    let count = polygon.len();
    if count < 3 {
        return false;
    }
    let mut inside = false;
    let mut min_distance_sq = f64::INFINITY;
    for index in 0..count {
        let start = polygon[index];
        let end = polygon[(index + 1) % count];
        edge_crosses(start, end, point, &mut inside);
        let distance_sq = point_segment_distance_sq(point, start, end);
        if distance_sq < min_distance_sq {
            min_distance_sq = distance_sq;
        }
    }
    inside || min_distance_sq.sqrt() <= 1e-12
}

/// 多边形的一条边（自然取向 `polygon[i] → polygon[i + 1]`）。
#[derive(Clone, Debug)]
struct QueryEdge {
    start: Uv,
    end: Uv,
}

impl QueryEdge {
    fn new(start: Uv, end: Uv) -> Self {
        Self { start, end }
    }

    #[inline]
    fn distance_sq(&self, point: Uv) -> f64 {
        point_segment_distance_sq(point, self.start, self.end)
    }
}

/// 多边形查询索引：包围盒 + 边表 + 按 v 的均匀分箱。
///
/// 同一多边形会被反复查询（分类网格 49 点/面、区域分类、洞归属、极点搜索
/// 256 网格点），旧实现每次都要 O(n) 甚至 2n（边界距离 + 射线）扫全部边。
/// 这里把边表与「按 v 分箱」建一次：
/// - 射线奇偶只扫 `v` 所在桶（跨过该 v 的边必定在该桶）；
/// - 边界距离只扫 `|dv| <= tolerance` 的桶（距离 <= tolerance 的边必在其中），
/// - 极点搜索的 clearance 用全边表一次遍历（本来就要精确最小距离）。
///
/// 所有判定与原实现逐位一致（射线交点用原取向公式、距离用原运算顺序），
/// 只是少扫边。
#[derive(Clone, Debug)]
pub(crate) struct PolygonIndex {
    min: Uv,
    max: Uv,
    band: f64,
    edges: Vec<QueryEdge>,
    bin_min: f64,
    bin_inv: f64,
    bin_count: usize,
    starts: Vec<u32>,
    entries: Vec<u32>,
}

impl PolygonIndex {
    fn new(polygon: &[Uv], band: f64) -> Self {
        let band = band.max(1e-12);
        let count = polygon.len();
        let mut min = [f64::INFINITY; 2];
        let mut max = [f64::NEG_INFINITY; 2];
        for point in polygon {
            min[0] = min[0].min(point[0]);
            min[1] = min[1].min(point[1]);
            max[0] = max[0].max(point[0]);
            max[1] = max[1].max(point[1]);
        }
        let mut edges = Vec::with_capacity(count);
        for index in 0..count {
            let start = polygon[index];
            let end = polygon[(index + 1) % count];
            edges.push(QueryEdge::new(start, end));
        }
        let mut index = Self {
            min,
            max,
            band,
            edges,
            bin_min: 0.0,
            bin_inv: 0.0,
            bin_count: 0,
            starts: Vec::new(),
            entries: Vec::new(),
        };
        if count >= POLYGON_INDEX_MIN_EDGES {
            index.build_bins();
        }
        index
    }

    fn build_bins(&mut self) {
        let count = self.edges.len();
        let bin_count = count.clamp(POLYGON_INDEX_MIN_EDGES, 512);
        let bin_min = self.min[1] - self.band;
        let span = (self.max[1] + self.band) - bin_min;
        if span <= 0.0 {
            return;
        }
        let bin_inv = bin_count as f64 / span;
        let range = |edge: &QueryEdge| -> (usize, usize) {
            let low = edge.start[1].min(edge.end[1]) - self.band;
            let high = edge.start[1].max(edge.end[1]) + self.band;
            let first = (((low - bin_min) * bin_inv).floor() as i64).clamp(0, bin_count as i64 - 1)
                as usize;
            let last = (((high - bin_min) * bin_inv).floor() as i64).clamp(0, bin_count as i64 - 1)
                as usize;
            (first.min(last), first.max(last))
        };
        let mut starts = vec![0u32; bin_count + 1];
        for edge in &self.edges {
            let (first, last) = range(edge);
            for bin in first..=last {
                starts[bin + 1] += 1;
            }
        }
        for bin in 0..bin_count {
            starts[bin + 1] += starts[bin];
        }
        let mut cursor = starts.clone();
        let mut entries = vec![0u32; starts[bin_count] as usize];
        for (edge_index, edge) in self.edges.iter().enumerate() {
            let (first, last) = range(edge);
            for bin in first..=last {
                entries[cursor[bin] as usize] = edge_index as u32;
                cursor[bin] += 1;
            }
        }
        self.bin_min = bin_min;
        self.bin_inv = bin_inv;
        self.bin_count = bin_count;
        self.starts = starts;
        self.entries = entries;
    }

    /// 建桶时的边界容差（调用方据此判断能否复用）。
    fn band(&self) -> f64 {
        self.band
    }

    #[inline]
    fn bin_of(&self, v: f64) -> usize {
        (((v - self.bin_min) * self.bin_inv).floor() as i64).clamp(0, self.bin_count as i64 - 1)
            as usize
    }

    /// 小多边形（未建桶）的一次遍历：同时求射线奇偶与最小平方距离。
    fn parity_and_min_distance_sq(&self, point: Uv) -> (bool, f64) {
        let mut inside = false;
        let mut best = f64::INFINITY;
        for edge in &self.edges {
            edge_crosses(edge.start, edge.end, point, &mut inside);
            let distance_sq = edge.distance_sq(point);
            if distance_sq < best {
                best = distance_sq;
            }
        }
        (inside, best)
    }

    fn parity(&self, point: Uv) -> bool {
        let mut inside = false;
        if self.bin_count == 0 {
            for edge in &self.edges {
                edge_crosses(edge.start, edge.end, point, &mut inside);
            }
        } else {
            let bin = self.bin_of(point[1]);
            let start = self.starts[bin] as usize;
            let end = self.starts[bin + 1] as usize;
            for &edge_index in &self.entries[start..end] {
                let edge = &self.edges[edge_index as usize];
                edge_crosses(edge.start, edge.end, point, &mut inside);
            }
        }
        inside
    }

    /// 到任意边的最小平方距离（用于极点搜索的 clearance）。
    fn min_distance_sq_all(&self, point: Uv) -> f64 {
        let mut best = f64::INFINITY;
        for edge in &self.edges {
            let distance_sq = edge.distance_sq(point);
            if distance_sq < best {
                best = distance_sq;
            }
        }
        best
    }

    /// `|dv| <= reach` 的桶内边的最小平方距离（`reach <= band`）。
    fn min_distance_sq_near(&self, point: Uv, reach: f64) -> f64 {
        let mut best = f64::INFINITY;
        if self.bin_count == 0 {
            for edge in &self.edges {
                let distance_sq = edge.distance_sq(point);
                if distance_sq < best {
                    best = distance_sq;
                }
            }
            return best;
        }
        let first = self.bin_of(point[1] - reach);
        let last = self.bin_of(point[1] + reach);
        for bin in first.min(last)..=first.max(last) {
            let start = self.starts[bin] as usize;
            let end = self.starts[bin + 1] as usize;
            for &edge_index in &self.entries[start..end] {
                let edge = &self.edges[edge_index as usize];
                let distance_sq = edge.distance_sq(point);
                if distance_sq < best {
                    best = distance_sq;
                }
            }
        }
        best
    }

    /// `polygon_contains` 等价：边界 `tolerance` 内返回 `None`，否则 `Some(内)`。
    fn contains(&self, point: Uv, tolerance: f64) -> Option<bool> {
        if self.edges.len() < 3 {
            return Some(false);
        }
        // `band` 是建表时的边界容差；调用方传入的 tolerance 不得超过它
        // （AnalysisFace 的索引与所有 `polygon_contains` 调用点用同一容差）。
        let reach = self.band.max(tolerance).max(1e-12);
        if point[0] < self.min[0] - reach
            || point[0] > self.max[0] + reach
            || point[1] < self.min[1] - reach
            || point[1] > self.max[1] + reach
        {
            return Some(false);
        }
        // tolerance 超过建桶容差时（正常调用点不会发生，防御性兜底）退回
        // 全边表单遍，保证桶不会漏掉本应在容差内的边。
        let (inside, min_distance_sq) = if self.bin_count == 0 || tolerance > self.band {
            self.parity_and_min_distance_sq(point)
        } else {
            (self.parity(point), self.min_distance_sq_near(point, reach))
        };
        let distance = min_distance_sq.sqrt();
        if distance <= tolerance {
            return None;
        }
        Some(inside || distance <= 1e-12)
    }

    /// `point_in_polygon` 等价：边界 1e-12 内也算在内部。
    fn inside_or_boundary(&self, point: Uv) -> bool {
        if self.edges.len() < 3 {
            return false;
        }
        let reach = self.band.max(1e-12);
        if point[0] < self.min[0] - reach
            || point[0] > self.max[0] + reach
            || point[1] < self.min[1] - reach
            || point[1] > self.max[1] + reach
        {
            return false;
        }
        let (inside, min_distance_sq) = if self.bin_count == 0 {
            self.parity_and_min_distance_sq(point)
        } else {
            (self.parity(point), self.min_distance_sq_near(point, reach))
        };
        inside || min_distance_sq.sqrt() <= 1e-12
    }
}

const RAY_DIRECTIONS: [[f64; 3]; 3] = [
    [
        0.267_261_241_912_424_4,
        0.534_522_483_824_848_8,
        0.801_783_725_737_273_2,
    ],
    [
        0.534_522_483_824_848_8,
        -0.267_261_241_912_424_4,
        0.801_783_725_737_273_2,
    ],
    [
        0.801_783_725_737_273_2,
        0.267_261_241_912_424_4,
        -0.534_522_483_824_848_8,
    ],
];

/* ───────────────────────── 曲面投影 ───────────────────────── */

/// 曲面 `(u, v)` 反解器：薄包装 [`UvProjector`]（实现见
/// `geom_ops::uv_project`），并把错误码翻译回 `geom-adv` 原有对外码。
struct Projector(UvProjector);

impl Projector {
    fn new(surface: Surface) -> AdvResult<Self> {
        UvProjector::new(surface).map(Self).map_err(to_adv)
    }

    /// 质量属性入口：带面环采样点，给 cone/torus/revolution/extrusion 的通用
    /// 数值反解兜底提供有限参数域（无界方向由采样点包围盒反推）。
    fn new_with_residual(surface: Surface, residual_tolerance: f64) -> AdvResult<Self> {
        UvProjector::new_with_residual(surface, residual_tolerance)
            .map(Self)
            .map_err(to_adv)
    }

    fn new_with_residual_and_points(
        surface: Surface,
        residual_tolerance: f64,
        points: &[Point3],
    ) -> AdvResult<Self> {
        UvProjector::new_with_residual_and_points(surface, residual_tolerance, points)
            .map(Self)
            .map_err(to_adv)
    }

    /// 带面环采样点的构造器：cone/torus/revolution/extrusion 的数值反解要
    /// 靠它推出有限参数域（其余曲面忽略采样点）。
    fn new_with_points(surface: Surface, points: &[Point3]) -> AdvResult<Self> {
        UvProjector::new_with_points(surface, points)
            .map(Self)
            .map_err(to_adv)
    }

    fn period_u(&self) -> Option<f64> {
        self.0.period_u()
    }

    fn period_v(&self) -> Option<f64> {
        self.0.period_v()
    }

    fn domain(&self) -> Option<([f64; 2], [f64; 2])> {
        self.0.domain()
    }

    fn surface(&self) -> &Surface {
        self.0.surface()
    }

    fn project(&mut self, point: Point3, seed: Option<Uv>) -> AdvResult<Uv> {
        self.0.project(point, seed).map_err(to_adv)
    }

    fn eval(&mut self, uv: Uv) -> AdvResult<Point3> {
        self.0.eval(uv).map_err(to_adv)
    }

    fn derivatives(&mut self, uv: Uv) -> AdvResult<geom_nurbs::SurfacePartials> {
        self.0.derivatives(uv).map_err(to_adv)
    }
}

/// 把 `uv-project.*` 错误码翻译回 `geom-adv` 原有对外错误码；来自
/// `geom-nurbs` 的直通码原样保留（与下沉前 `AdvError::from` 的行为一致）。
fn to_adv(error: geom_ops::OpsError) -> AdvError {
    let code = match error.code {
        "uv-project.unsupported-surface" => "boolean.curved-unsupported-surface",
        "uv-project.nurbs-convergence" | "uv-project.numeric-convergence" => {
            "boolean.curved-project"
        }
        "uv-project.cylinder-axis" | "uv-project.nurbs-domain" => "boolean.curved-surface",
        _ => error.code,
    };
    AdvError::new(code, error.message)
}

/* ───────────────────────── 闭合旋转曲面实体归一化 ───────────────────────── */

/// 「管壁 + 端盖」被压成**一张闭合旋转曲面**的实体（`revolve_solid` /
/// `pipe_curve` 的直线段）重建为等价的「管壁面 + 平面端盖」多面实体。
///
/// 触发条件（其余情况原样返回 `None`，不猜几何）：
/// - 实体只有一张面，曲面是**整周**（`u_domain` 缺省或跨度 2π）`Revolution`；
/// - 母线是**闭合折线**，恰好两个顶点落在旋转轴上（两端盖的圆心）；
/// - 轴上两点之间的路径除端点外全部离轴（管壁），没有中途回到轴上。
///
/// 重建：`revolve_surface(管壁母线) → cap_boundaries → sew_faces`，再按
/// **有符号**质量属性统一朝外（`revolve_surface + cap_boundaries` 装出来的是
/// 内翻壳），并用体积/面积对拍原实体（相对差 ≤ 1e-6）；对不上就显式报错，
/// 不返回「看起来成功」的近似体。
pub(crate) fn normalize_closed_revolve_solid(
    brep: &Brep,
    solid: SolidId,
) -> AdvResult<Option<Brep>> {
    if brep.faces.len() != 1 {
        return Ok(None);
    }
    let face = &brep.faces[0];
    let Some(surface) = brep.surfaces.get(face.surface) else {
        return Ok(None);
    };
    let revolution = match surface {
        Surface::Revolution(revolution) => revolution,
        _ => return Ok(None),
    };
    let Some(axis) = revolution.axis_direction.normalized() else {
        return Ok(None);
    };
    let span = revolution.u_domain.unwrap_or([0.0, std::f64::consts::TAU]);
    if (span[1] - span[0] - std::f64::consts::TAU).abs() > 1e-9 {
        return Ok(None);
    }
    let profile = match &revolution.curve {
        Curve::Polyline(polyline) if polyline.closed => polyline,
        _ => return Ok(None),
    };
    let origin = revolution.axis_origin;
    let scale = profile
        .points
        .iter()
        .map(|point| point.distance_to(origin))
        .fold(0.0_f64, f64::max)
        .max(1.0);
    let axis_tolerance = brep.tolerance.max(scale * 1e-9);
    let radius_of = |point: Point3| -> f64 {
        let relative = point - origin;
        let axial = axis * relative.dot(axis);
        (relative - axial).length()
    };
    let axial_of = |point: Point3| -> f64 {
        let relative = point - origin;
        relative.dot(axis)
    };
    let on_axis: Vec<usize> = profile
        .points
        .iter()
        .enumerate()
        .filter(|(_, point)| radius_of(**point) <= axis_tolerance)
        .map(|(index, _)| index)
        .collect();
    let count = profile.points.len();
    // 母线形态决定重建方式（全部只用构造器，不手拼拓扑）：
    // - 无轴点：纯闭合母线（方截面环面 / 空心环），逐段 `revolve_surface` 后焊；
    // - 两个轴点：端盖圆心。轴点之间的路径离轴的段是管壁；只有一个离轴点时
    //   该段是**锥面侧壁**（母线末端落在轴上：锥顶/锥底是退化圆），用
    //   `revolve_surface(侧壁) + cap_boundaries` 重建（转轴处退化为一个顶点，
    //   由 `cap_boundaries` 保留为面环上的退化边，不伪造面）。
    let rebuilt = if on_axis.is_empty() {
        rebuild_closed_profile_segments(profile, origin, revolution.axis_direction, brep.tolerance)?
    } else if on_axis.len() == 2 {
        let (first_axis, second_axis) = (on_axis[0], on_axis[1]);
        let forward: Vec<usize> = (0..count)
            .map(|step| (first_axis + step) % count)
            .take_while(|index| *index != second_axis)
            .collect();
        let mut backward: Vec<usize> = (0..count)
            .map(|step| (second_axis + step) % count)
            .take_while(|index| *index != first_axis)
            .collect();
        backward.reverse();
        let path = [forward, backward]
            .into_iter()
            .find(|path| {
                path.iter()
                    .filter(|index| **index != first_axis && **index != second_axis)
                    .all(|index| radius_of(profile.points[*index]) > axis_tolerance)
            })
            .unwrap_or_default();
        let off_axis: Vec<usize> = path
            .iter()
            .copied()
            .filter(|index| radius_of(profile.points[*index]) > axis_tolerance)
            .collect();
        let tube: Option<Vec<Point3>> = if off_axis.len() >= 2 {
            let start = path.iter().position(|index| *index == off_axis[0]);
            let end = path
                .iter()
                .position(|index| *index == *off_axis.last().unwrap());
            match (start, end) {
                (Some(start), Some(end)) => Some(
                    path[start..=end]
                        .iter()
                        .map(|index| profile.points[*index])
                        .collect(),
                ),
                _ => None,
            }
        } else if off_axis.len() == 1 {
            // 单离轴点：与它**轴向坐标相同**的那一段是端盖径向边（回转成平面
            // 端盖）；轴向坐标不同的那一段是锥面侧壁。侧壁必须包含轴上的锥顶。
            let single = profile.points[off_axis[0]];
            let first = profile.points[first_axis];
            let second = profile.points[second_axis];
            let radial_to_first = (axial_of(single) - axial_of(first)).abs() <= axis_tolerance;
            let radial_to_second = (axial_of(single) - axial_of(second)).abs() <= axis_tolerance;
            match (radial_to_first, radial_to_second) {
                (true, false) => Some(vec![single, second]),
                (false, true) => Some(vec![first, single]),
                // 两段都不是径向（双锥形）或都径向（退化），不做猜测。
                _ => None,
            }
        } else {
            None
        };
        match tube {
            Some(tube) => rebuild_wall_and_caps(&tube, origin, revolution, brep)?,
            None => None,
        }
    } else {
        None
    };
    let Some(mut rebuilt) = rebuilt else {
        return Ok(None);
    };
    if !geom_ops::naked_edges(&rebuilt).is_empty() {
        return Err(AdvError::new(
            "boolean.curved-closed-surface",
            format!(
                "{} 的闭合旋转曲面重建后仍有裸边（{} 条）；拒绝用不水密的替身做布尔",
                solid_name(solid),
                geom_ops::naked_edges(&rebuilt).len()
            ),
        ));
    }
    // 重建壳的**环序**由构造器给出，未必与曲面法向一致：按有符号体积统一
    // 朝外（与 `revolve_surface` 装出来的内翻壳同一处理）。`revolve_surface`
    // 的环是"点序即母线方向"、没有方向信息，单面时 validate 也看不出问题；
    // 布尔需要**逐面**的外法向，所以这里必须先定号。
    let signed = measure_brep(&rebuilt, 1e-7)?.volume;
    if signed < 0.0 {
        for face_index in 0..rebuilt.faces.len() {
            reverse_face_loops(&mut rebuilt, face_index)?;
        }
    }
    rebuilt.validate().map_err(|error| {
        AdvError::new(
            "boolean.curved-closed-surface",
            format!(
                "{} 的闭合旋转曲面重建结果未通过 validate：{}",
                solid_name(solid),
                error
            ),
        )
    })?;
    // 原实体用 `geom_ops` 的质量属性做参照：闭合旋转面（尤其锥顶处整条 u 线
    // 塌缩）的 pcurve 数值积分不可靠（实测圆锥 `trimmed_solid_volume` 3.164633
    // vs 解析 π，偏 0.73%），而 `geom_ops::solid_volume/solid_area` 对
    // `revolve_solid` 的三种母线都是精确的（既有 M4.2 回归）。
    let original_volume = geom_ops::solid_volume(brep, 1e-9).map_err(to_adv)?;
    let original_area = geom_ops::solid_area(brep, 1e-9).map_err(to_adv)?;
    let replacement = measure_brep(&rebuilt, 1e-7)?;
    if replacement.volume <= 0.0 {
        return Err(AdvError::new(
            "boolean.curved-closed-surface",
            format!(
                "{} 的闭合旋转曲面重建后仍是内翻壳（带符号体积 {:.6e}）",
                solid_name(solid),
                replacement.volume
            ),
        ));
    }
    let relative =
        |left: f64, right: f64| (left - right).abs() / left.abs().max(right.abs()).max(1e-12);
    if relative(original_volume.abs(), replacement.volume) > 1e-6
        || relative(original_area, replacement.area) > 1e-6
    {
        return Err(AdvError::new(
            "boolean.curved-closed-surface",
            format!(
                "{} 的闭合旋转曲面重建后质量属性不一致（体积 {} vs {}，面积 {} vs {}）；                 拒绝用不等价的替身做布尔",
                solid_name(solid),
                original_volume,
                replacement.volume,
                original_area,
                replacement.area
            ),
        ));
    }
    Ok(Some(rebuilt))
}

/// 无轴点的闭合母线（环面/空心环）：逐段 `revolve_surface`（每段一张精确
/// 旋转面：径向段是平面环/盘，轴向段是柱面）后 `sew_faces` 焊成多面实体。
///
/// 全部落在轴上的段（零半径）退化成轴线段，回转面积为 0，跳过。
#[allow(clippy::too_many_arguments)]
fn rebuild_closed_profile_segments(
    profile: &geom_core::curve::PolylineCurve,
    origin: Point3,
    axis_direction: Vec3,
    tolerance: f64,
) -> AdvResult<Option<Brep>> {
    let count = profile.points.len();
    if count < 3 {
        return Ok(None);
    }
    let mut faces = Vec::with_capacity(count);
    for index in 0..count {
        let start = profile.points[index];
        let end = profile.points[(index + 1) % count];
        if start.distance_to(end) <= tolerance.max(1e-12) {
            continue;
        }
        let segment = Curve::Line(geom_core::curve::LineCurve {
            reversed: false,
            start,
            end,
        });
        faces.push(
            geom_ops::construct::revolve_surface(
                &segment,
                origin,
                axis_direction,
                std::f64::consts::TAU,
            )
            .map_err(to_adv)?,
        );
    }
    if faces.is_empty() {
        return Ok(None);
    }
    let rebuilt = geom_ops::sew_faces(&faces, tolerance.max(1e-9)).map_err(to_adv)?;
    Ok(Some(rebuilt))
}

/// 「管壁母线 + 平面端盖」重建：`revolve_surface(管壁) → cap_boundaries →
/// sew_faces`。管壁母线允许以轴上的点收尾（锥顶）：`cap_boundaries` 只在
/// 半径非零的端圆上补平面端盖，锥顶留作面环上的退化顶点。
fn rebuild_wall_and_caps(
    tube: &[Point3],
    origin: Point3,
    revolution: &geom_core::surface::RevolutionSurface,
    brep: &Brep,
) -> AdvResult<Option<Brep>> {
    if tube.len() < 2 {
        return Ok(None);
    }
    let tube_profile = if tube.len() == 2 {
        Curve::Line(geom_core::curve::LineCurve {
            reversed: false,
            start: tube[0],
            end: tube[1],
        })
    } else {
        Curve::Polyline(PolylineCurve {
            reversed: false,
            points: tube.to_vec(),
            closed: false,
        })
    };
    let wall = geom_ops::construct::revolve_surface(
        &tube_profile,
        origin,
        revolution.axis_direction,
        std::f64::consts::TAU,
    )
    .map_err(to_adv)?;
    let capped =
        geom_ops::cap_boundaries(&wall, geom_ops::CapOptions::default()).map_err(to_adv)?;
    let rebuilt = geom_ops::sew_faces(&[capped], brep.tolerance.max(1e-9)).map_err(to_adv)?;
    Ok(Some(rebuilt))
}

/// 反转一张面的环方向：环内 trim 顺序、每条 trim 的 3D 方向、以及它对应的
/// **pcurve 方向**同时翻转（布尔按 3D 点投影、质量属性走 pcurve，两者必须一致）。
fn reverse_face_loops(brep: &mut Brep, face_index: usize) -> AdvResult<()> {
    let loop_indices = brep
        .faces
        .get(face_index)
        .map(|face| face.loops.clone())
        .unwrap_or_default();
    for loop_index in loop_indices {
        let Some(loop_object) = brep.loops.get_mut(loop_index) else {
            continue;
        };
        loop_object.trims.reverse();
        let trims = loop_object.trims.clone();
        for trim_index in trims {
            if let Some(trim) = brep.trims.get_mut(trim_index) {
                trim.reversed = !trim.reversed;
            }
            let curve_2d = brep.trims.get(trim_index).and_then(|trim| trim.curve_2d);
            if let Some(index) = curve_2d {
                if let Some(curve) = brep.curves.get(index) {
                    let reversed = geom_ops::reverse_curve(curve).map_err(to_adv)?;
                    brep.curves[index] = reversed;
                }
            }
        }
    }
    Ok(())
}

/* ───────────────────── 单张环面拆面归一化（G-3f） ───────────────────── */

/// 单张环面按 `u`（绕轴）拆成的环带面数（任务书要求 `N ≥ 2`）。
const TORUS_U_SEGMENTS: usize = 2;

/// 把「单张 `Surface::Torus`（u/v 双周期、无边界）」实体重建为 **N 个
/// 「u 有界 + v 周期」的环带面**（每面拓扑同构于圆柱侧面/环形带）。
///
/// 触发条件（其余情况返回 `Ok(None)`，保持原行为、让原错误照常报出）：
/// - 实体只有一张面、曲面是 `Surface::Torus`、面只有一个外环；
/// - 面记录自然域覆盖完整的 u/v 周期（有裁剪的环面片不猜几何）；
/// - 环面参数有效（有限正半径、`r < R`、参考轴与轴正交）。
///
/// 重建几何（**不手拼封闭拓扑**，用 `revolve_surface` + `sew_faces` 现成路径）：
/// - 沿环面的 `u`（绕轴）在 `u = 2πk/N` 处切成 N 段，`u ∈ [0, 2π/N]`（每段
///   用自己的局部 u，几何上对应 `[2πk/N, 2π(k+1)/N]`）；
/// - `v`（绕管）仍是整圈周期；每段的母线取「从内赤道起算的整圆」，使 v 接缝
///   落在**内赤道**而不是外赤道——这样通常位置的平面切割（例如本任务的
///   y=-1.4）不会跨 v 接缝，避免走 M5.1 尚未覆盖的「交线跨 v 接缝」路径；
/// - 相邻段在共享的整圈管圆（外法向边界）处由 `sew_faces` 缝成真实共享边；
/// - 每段的 v 接缝是同一条内赤道弧正反各用一次（`analytic_cylinder_brep`
///   的 seam 约定）。
///
/// 曲面归一化：`revolve_surface` 给的是 `Surface::Revolution`，逐面
/// `geom_ops::surface_to_nurbs` 精确换成 NURBS（参数化不变），并把 **v 方向
/// 标成周期**（母线是闭合整圆；`revolution_to_nurbs` 一律标 `periodic_v=false`，
/// 不显式标出来布尔的 v 接缝展开不会生效）。U 方向有界、v 方向周期，正好是
/// `Analysis` 里既有的「u 有界 + v 周期」支持。
///
/// 安全性：`sew_faces` 已保证水密 + `validate`；再按**有符号体积**统一朝外，
/// 并与原实体对拍 `geom_ops::solid_volume/solid_area`（rel ≤ 1e-9）与
/// `trimmed_solid_volume/area`（vs ops ≤ 1e-6）。对不上显式报错，不返回
/// 「看起来成功」的替身。
pub(crate) fn normalize_single_torus_solid(brep: &Brep, solid: SolidId) -> AdvResult<Option<Brep>> {
    use std::f64::consts::TAU;

    if brep.faces.len() != 1 {
        return Ok(None);
    }
    let face = &brep.faces[0];
    let Some(surface) = brep.surfaces.get(face.surface) else {
        return Ok(None);
    };
    let Surface::Torus(torus) = surface else {
        return Ok(None);
    };
    if face.loops.len() != 1 {
        return Ok(None);
    }
    let Some(domain) = brep
        .face_natural_domain(0)
        .filter(|domain| domain.is_valid())
    else {
        return Ok(None);
    };
    if (domain.u_span() - TAU).abs() > 1e-6 || (domain.v_span() - TAU).abs() > 1e-6 {
        // 裁剪过的环面片：拆面边界不唯一，不猜几何（保留原错误）。
        return Ok(None);
    }
    let Some(axis) = torus.axis.normalized() else {
        return Ok(None);
    };
    let Some(x_axis) = torus.x_axis.normalized() else {
        return Ok(None);
    };
    // 与 `geom_nurbs` 的环面求值一致：y = axis × x，radial = x cos u + y sin u。
    // 参考轴与轴不正交时环面参数化退化，不猜几何。
    if x_axis.dot(axis).abs() > 1e-9 {
        return Ok(None);
    }
    let y_axis = axis.cross(x_axis);
    if (y_axis.length() - 1.0).abs() > 1e-9 {
        return Ok(None);
    }
    let major = torus.major_radius;
    let minor = torus.minor_radius;
    if !major.is_finite() || !minor.is_finite() || major <= 0.0 || minor <= 0.0 || minor >= major {
        return Ok(None);
    }

    let tolerance = brep.tolerance.max(1e-9);
    let step = TAU / TORUS_U_SEGMENTS as f64;
    // 相邻段共用同一个径向向量：u=2πk/N 处的管圆在两面之间逐位相同。
    let mut radials: Vec<Vec3> = (0..TORUS_U_SEGMENTS)
        .map(|segment| {
            let angle = step * segment as f64;
            x_axis * angle.cos() + y_axis * angle.sin()
        })
        .collect();
    // 闭合回绕：最后一条边界（u=2π）就是 u=0 的那条，避免 2π 的三角函数误差。
    radials.push(radials[0]);
    let mut bands = Vec::with_capacity(TORUS_U_SEGMENTS);
    for (segment, pair) in radials.windows(2).enumerate() {
        let radial = pair[0];
        // 母线：圆心在 `center + R·radial`、半径 r 的整圆。x_axis 取 **-radial**
        // （v=0 在内赤道），normal = x_axis × axis，使 v 增大方向为 +axis。
        let profile = Curve::Arc(geom_core::curve::ArcCurve {
            reversed: false,
            center: torus.center + radial * major,
            radius: minor,
            normal: (-radial).cross(axis),
            x_axis: -radial,
            start_angle: 0.0,
            end_angle: TAU,
        });
        let band = geom_ops::construct::revolve_surface(&profile, torus.center, axis, step)
            .map_err(|error| {
                AdvError::new(
                    "boolean.curved-torus",
                    format!(
                        "{} 的单张环面拆面（第 {segment} 段）旋转曲面构造失败：{}",
                        solid_name(solid),
                        error
                    ),
                )
            })?;
        bands.push(band);
    }
    let mut rebuilt = geom_ops::sew_faces(&bands, tolerance).map_err(|error| {
        AdvError::new(
            "boolean.curved-torus",
            format!("{} 的单张环面拆面后缝合失败：{}", solid_name(solid), error),
        )
    })?;
    if !geom_ops::naked_edges(&rebuilt).is_empty() {
        return Err(AdvError::new(
            "boolean.curved-torus",
            format!(
                "{} 的单张环面拆面后仍有 {} 条裸边；拒绝用不水密的替身做布尔",
                solid_name(solid),
                geom_ops::naked_edges(&rebuilt).len()
            ),
        ));
    }
    // 环序由构造器给出，未必与曲面法向一致：按有符号体积统一朝外。
    let signed = measure_brep(&rebuilt, 1e-7)?.volume;
    if signed < 0.0 {
        for face_index in 0..rebuilt.faces.len() {
            reverse_face_loops(&mut rebuilt, face_index)?;
        }
    }
    rebuilt.validate().map_err(|error| {
        AdvError::new(
            "boolean.curved-torus",
            format!(
                "{} 的单张环面拆面结果未通过 validate：{}",
                solid_name(solid),
                error
            ),
        )
    })?;
    // 逐面把 Revolution 精确归一化成 NURBS（参数化不变），并显式标出 v 周期：
    // 母线是闭合整圆，v 方向几何闭合；`revolution_to_nurbs` 恒标
    // `periodic_v=false`，不标出来布尔的 v 接缝展开不生效。
    let mut converted: Vec<Surface> = Vec::new();
    for face_index in 0..rebuilt.faces.len() {
        let face_surface = rebuilt.surfaces[rebuilt.faces[face_index].surface].clone();
        let Surface::Revolution(_) = face_surface else {
            return Err(AdvError::new(
                "boolean.curved-torus",
                format!(
                    "{} 的单张环面拆面后 faces[{face_index}] 不是 Revolution 曲面（{}）",
                    solid_name(solid),
                    face_surface.kind()
                ),
            ));
        };
        let Some(face_domain) = rebuilt
            .face_natural_domain(face_index)
            .filter(|domain| domain.is_valid())
        else {
            return Err(AdvError::new(
                "boolean.curved-torus",
                format!(
                    "{} 的单张环面拆面后 faces[{face_index}] 没有有限自然域",
                    solid_name(solid)
                ),
            ));
        };
        let nurbs = match geom_ops::surface_to_nurbs(
            &face_surface,
            Some(face_domain.u),
            Some(face_domain.v),
        )
        .map_err(to_adv)?
        {
            Surface::Nurbs(mut nurbs) => {
                if !same_at_domain_corners(
                    &face_surface,
                    &Surface::Nurbs(nurbs.clone()),
                    face_domain,
                ) {
                    return Err(AdvError::new(
                        "boolean.curved-torus",
                        format!(
                            "{} 的单张环面拆面后 faces[{face_index}] 的 NURBS 归一化在域角点上\
                             与原曲面不一致；拒绝用不等价的替身做布尔",
                            solid_name(solid)
                        ),
                    ));
                }
                // 闭合母线 ⇒ v 方向几何周期（面自然域 v 跨度就是整周期）。
                nurbs.periodic_v = true;
                nurbs
            }
            other => {
                return Err(AdvError::new(
                    "boolean.curved-torus",
                    format!(
                        "{} 的单张环面拆面后 faces[{face_index}] 归一化得到 {} 曲面",
                        solid_name(solid),
                        other.kind()
                    ),
                ));
            }
        };
        let new_index = rebuilt.surfaces.len() + converted.len();
        rebuilt.faces[face_index].surface = new_index;
        converted.push(Surface::Nurbs(nurbs));
    }
    rebuilt.surfaces.extend(converted);
    rebuilt.validate().map_err(|error| {
        AdvError::new(
            "boolean.curved-torus",
            format!(
                "{} 的单张环面拆面（NURBS 归一化后）未通过 validate：{}",
                solid_name(solid),
                error
            ),
        )
    })?;
    // 与几何精确的原实体对拍（拆面只换表示，几何/质量属性不得变）。
    let original_volume = geom_ops::solid_volume(brep, 1e-9).map_err(to_adv)?;
    let original_area = geom_ops::solid_area(brep, 1e-9).map_err(to_adv)?;
    let replacement = measure_brep(&rebuilt, 1e-9)?;
    if replacement.volume <= 0.0 {
        return Err(AdvError::new(
            "boolean.curved-torus",
            format!(
                "{} 的单张环面拆面后仍是内翻壳（带符号体积 {:.6e}）",
                solid_name(solid),
                replacement.volume
            ),
        ));
    }
    let relative =
        |left: f64, right: f64| (left - right).abs() / left.abs().max(right.abs()).max(1e-12);
    if relative(original_volume.abs(), replacement.volume) > 1e-9
        || relative(original_area, replacement.area) > 1e-9
    {
        return Err(AdvError::new(
            "boolean.curved-torus",
            format!(
                "{} 的单张环面拆面后质量属性不一致（体积 {} vs {}，面积 {} vs {}）；\
                 拒绝用不等价的替身做布尔",
                solid_name(solid),
                original_volume,
                replacement.volume,
                original_area,
                replacement.area
            ),
        ));
    }
    // adv 的 trimmed 质量属性（走 pcurve）与 geom_ops 一致（≤1e-6）才算可进布尔。
    let ops_volume = geom_ops::solid_volume(&rebuilt, 1e-9).map_err(to_adv)?;
    let ops_area = geom_ops::solid_area(&rebuilt, 1e-9).map_err(to_adv)?;
    let trimmed_volume = trimmed_solid_volume(&rebuilt, 1e-9)?;
    let trimmed_area = trimmed_solid_area(&rebuilt, 1e-9)?;
    if relative(trimmed_volume, ops_volume) > 1e-6 || relative(trimmed_area, ops_area) > 1e-6 {
        return Err(AdvError::new(
            "boolean.curved-torus",
            format!(
                "{} 的单张环面拆面后 trimmed 质量属性与 geom_ops 不一致\
                 （trimmed {} vs ops {} 体积，trimmed {} vs ops {} 面积）",
                solid_name(solid),
                trimmed_volume,
                ops_volume,
                trimmed_area,
                ops_area
            ),
        ));
    }
    Ok(Some(rebuilt))
}

/* ───────────────────────── 曲面归一化 ───────────────────────── */

/// 把 cone/torus/revolution/extrusion 曲面精确归一化成 NURBS（逐面），并
/// 把周期方向换到 `u`（布尔的面域/接缝/事件机制只处理 u 周期）。
///
/// 返回 `None` 表示输入里没有可归一化的曲面（原 Brep 原样返回）。
///
/// 安全性：
/// - 每个面转换后用**域角点对拍**（原曲面 vs NURBS）确认参数域仍然对应同一块
///   面片；对不上就放弃该面的转换（保留原曲面，走原生数值路径）。
/// - 交换 u/v 后同步交换面的记录自然域，两者都仍然描述同一块面片。
/// - 3D 边界/pcurve 不需要改写——布尔只按 3D 采样点重新投影，pcurve 从不参与。
pub(crate) fn normalize_numeric_surfaces(brep: &Brep, solid: SolidId) -> AdvResult<Option<Brep>> {
    if !brep
        .faces
        .iter()
        .filter_map(|face| brep.surfaces.get(face.surface))
        .any(geom_ops::needs_normalize)
    {
        return Ok(None);
    }
    let mut output = brep.clone();
    output.ensure_face_attributes();
    let mut converted_surfaces: Vec<Surface> = Vec::new();
    for face_index in 0..brep.faces.len() {
        let surface_index = brep.faces[face_index].surface;
        let surface = brep
            .surfaces
            .get(surface_index)
            .ok_or_else(|| {
                AdvError::new(
                    "boolean.curved-surface",
                    format!(
                        "{} faces[{face_index}] 的曲面索引 {surface_index} 越界",
                        solid_name(solid)
                    ),
                )
            })?
            .clone();
        check_surface(&surface, solid, face_index)?;
        if !geom_ops::needs_normalize(&surface) {
            continue;
        }
        let Some(domain) = brep
            .face_natural_domain(face_index)
            .filter(|d| d.is_valid())
        else {
            return Err(AdvError::new(
                "boolean.curved-surface-domain",
                format!(
                    "{} faces[{face_index}] 是 {} 曲面，但没有记录有限的面自然域；\
                     无界参数方向无法归一化",
                    solid_name(solid),
                    surface.kind()
                ),
            ));
        };
        let converted =
            geom_ops::surface_to_nurbs(&surface, Some(domain.u), Some(domain.v)).map_err(to_adv)?;
        let nurbs = match converted {
            Surface::Nurbs(nurbs) => nurbs,
            _ => continue,
        };
        // 域角点对拍：参数化被重排（圆弧角度 → 有理参数）时，子区间面片的
        // 自然域会失真。四个角点都对上才接受转换。
        let mut nurbs_surface = Surface::Nurbs(nurbs);
        if !same_at_domain_corners(&surface, &nurbs_surface, domain) {
            continue;
        }
        let mut domain = domain;
        if !nurbs_closed_along_u(match &nurbs_surface {
            Surface::Nurbs(nurbs) => nurbs,
            _ => unreachable!(),
        }) && nurbs_closed_along_v(match &nurbs_surface {
            Surface::Nurbs(nurbs) => nurbs,
            _ => unreachable!(),
        }) {
            nurbs_surface = Surface::Nurbs(transpose_nurbs(match &nurbs_surface {
                Surface::Nurbs(nurbs) => nurbs,
                _ => unreachable!("刚构造的 NURBS"),
            }));
            domain = geom_core::brep::NaturalDomain::new(domain.v, domain.u);
        }
        output.face_attributes[face_index].natural_domain = Some(domain);
        let new_index = output.surfaces.len() + converted_surfaces.len();
        output.faces[face_index].surface = new_index;
        converted_surfaces.push(nurbs_surface);
    }
    if converted_surfaces.is_empty() {
        return Ok(None);
    }
    output.surfaces.extend(converted_surfaces);
    Ok(Some(output))
}

/// 原曲面与 NURBS 在自然域四角点与域中心是否逐点一致（同一块面片的必要条件）。
fn same_at_domain_corners(
    surface: &Surface,
    nurbs: &Surface,
    domain: geom_core::brep::NaturalDomain,
) -> bool {
    let u_mid = 0.5 * (domain.u[0] + domain.u[1]);
    let v_mid = 0.5 * (domain.v[0] + domain.v[1]);
    let samples = [
        (domain.u[0], domain.v[0]),
        (domain.u[0], domain.v[1]),
        (domain.u[1], domain.v[0]),
        (domain.u[1], domain.v[1]),
        (u_mid, v_mid),
    ];
    for (u, v) in samples {
        let (Ok(expected), Ok(actual)) = (
            geom_nurbs::evaluate_surface(surface, u, v),
            geom_nurbs::evaluate_surface(nurbs, u, v),
        ) else {
            return false;
        };
        let scale = expected.to_vec3().length().max(1.0);
        if expected.distance_to(actual) > 1e-9 * scale {
            return false;
        }
    }
    true
}

/// NURBS 在 `u` 方向是否几何闭合（域两端重合）。
fn nurbs_closed_along_u(nurbs: &geom_core::surface::NurbsSurface) -> bool {
    let Some((u, v)) = nurbs.knot_domain() else {
        return false;
    };
    for fraction in [0.0, 0.5, 1.0] {
        let v_value = v[0] + (v[1] - v[0]) * fraction;
        let left = geom_nurbs::evaluate_surface(&Surface::Nurbs(nurbs.clone()), u[0], v_value);
        let right = geom_nurbs::evaluate_surface(&Surface::Nurbs(nurbs.clone()), u[1], v_value);
        let (Ok(left), Ok(right)) = (left, right) else {
            return false;
        };
        if left.distance_to(right) > 1e-9 * left.to_vec3().length().max(1.0) {
            return false;
        }
    }
    true
}

/// NURBS 在 `v` 方向是否几何闭合（域两端重合）。
fn nurbs_closed_along_v(nurbs: &geom_core::surface::NurbsSurface) -> bool {
    let Some((u, v)) = nurbs.knot_domain() else {
        return false;
    };
    for fraction in [0.0, 0.5, 1.0] {
        let u_value = u[0] + (u[1] - u[0]) * fraction;
        let bottom = geom_nurbs::evaluate_surface(&Surface::Nurbs(nurbs.clone()), u_value, v[0]);
        let top = geom_nurbs::evaluate_surface(&Surface::Nurbs(nurbs.clone()), u_value, v[1]);
        let (Ok(bottom), Ok(top)) = (bottom, top) else {
            return false;
        };
        if bottom.distance_to(top) > 1e-9 * bottom.to_vec3().length().max(1.0) {
            return false;
        }
    }
    true
}

/// NURBS 曲面交换 `u`/`v` 参数方向（几何不变，参数化换轴）。
fn transpose_nurbs(nurbs: &geom_core::surface::NurbsSurface) -> geom_core::surface::NurbsSurface {
    let columns = nurbs.control_points.first().map_or(0, |row| row.len());
    let mut control_points = Vec::with_capacity(columns);
    let mut weights = Vec::with_capacity(columns);
    for column in 0..columns {
        control_points.push(
            nurbs
                .control_points
                .iter()
                .map(|row| row[column])
                .collect::<Vec<_>>(),
        );
        weights.push(
            nurbs
                .weights
                .iter()
                .map(|row| row.get(column).copied().unwrap_or(1.0))
                .collect::<Vec<_>>(),
        );
    }
    geom_core::surface::NurbsSurface {
        degree_u: nurbs.degree_v,
        degree_v: nurbs.degree_u,
        knots_u: nurbs.knots_v.clone(),
        knots_v: nurbs.knots_u.clone(),
        control_points,
        weights,
        rational: nurbs.rational,
        periodic_u: nurbs.periodic_v,
        periodic_v: nurbs.periodic_u,
    }
}

/* ───────────────────────── 几何工具 ───────────────────────── */

pub(crate) fn solid_name(solid: SolidId) -> &'static str {
    match solid {
        SolidId::First => "A（first）",
        SolidId::Second => "B（second）",
    }
}

/// S-S 数值内核的解析闭式对矩阵（与 `geom_nurbs::surface_surface` 内部
/// 判定一致）。解析对在核心里按固定角色派发（例如
/// `(Cylinder, Plane)` 与 `(Plane, Cylinder)` 都走 `plane_cylinder(plane,
/// cylinder)`），结果不依赖操作数顺序；数值对则依 first/second 角色不同。
fn is_analytic_surface_pair(first: &Surface, second: &Surface) -> bool {
    use Surface::*;
    matches!(
        (first, second),
        (Plane(_), Plane(_))
            | (Plane(_), Cylinder(_))
            | (Cylinder(_), Plane(_))
            | (Plane(_), Cone(_))
            | (Cone(_), Plane(_))
            | (Plane(_), Sphere(_))
            | (Sphere(_), Plane(_))
            | (Plane(_), Torus(_))
            | (Torus(_), Plane(_))
            | (Sphere(_), Sphere(_))
            | (Cylinder(_), Cylinder(_))
    )
}

/// 曲面种类的确定性排序秩（只用于规范数值 S-S 的参数顺序）。
fn surface_kind_rank(surface: &Surface) -> u8 {
    match surface {
        Surface::Plane(_) => 0,
        Surface::Cylinder(_) => 1,
        Surface::Cone(_) => 2,
        Surface::Sphere(_) => 3,
        Surface::Torus(_) => 4,
        Surface::Nurbs(_) => 5,
        Surface::Revolution(_) => 6,
        Surface::Extrusion(_) => 7,
    }
}

/// 数值 S-S 的规范参数顺序：与调用方的操作数顺序无关，只取决于两张曲面
/// 自身。返回 `true` 表示应交换（让 `second` 作为 S-S 的 first）。
///
/// 种类不同时按秩；同种曲面按 `Debug`（包含全部几何字段）做确定性比较，
/// 相同字符串视为等价曲面（两侧都返回 `false`，参数相同不影响结果）。
pub(crate) fn surface_pair_swapped(
    first: &Surface,
    second: &Surface,
    higher_rank_first: bool,
) -> bool {
    if is_analytic_surface_pair(first, second) {
        return false;
    }
    let (first_rank, second_rank) = (surface_kind_rank(first), surface_kind_rank(second));
    if first_rank != second_rank {
        return (first_rank < second_rank) == higher_rank_first;
    }
    // 同种曲面按 `Debug`（含全部几何字段）确定性比较；主/备顺序只作用在
    // 种类秩上，同种曲面的兜底顺序固定。
    format!("{second:?}") > format!("{first:?}")
}

/// 面能被曲面布尔安全处理的能力判定（唯一白名单）。
///
/// 解析闭式覆盖的 plane/cylinder/sphere 与 NURBS 走既有精确路径；
/// cone/torus/revolution/extrusion 走数值路径（UV 反解 + S-S 求交 + 射线
/// 分类都有对应的数值分支）。白名单**不是**「什么都能吃」：不在表里的曲面
/// （将来 `Surface` 新增的类型）仍然由 [`check_surface`] 显式拒绝。
pub(crate) fn surface_supported(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
            | Surface::Nurbs(_)
            | Surface::Revolution(_)
            | Surface::Extrusion(_)
    )
}

pub(crate) fn check_surface(surface: &Surface, solid: SolidId, face: usize) -> AdvResult<()> {
    if surface_supported(surface) {
        return Ok(());
    }
    Err(AdvError::new(
        "boolean.curved-unsupported-surface",
        format!(
            "{} faces[{face}] 是 {} 曲面；曲面布尔支持 plane/cylinder/cone/sphere/             torus/NURBS/revolution/extrusion（新增曲面类型需要接入 \
             boolean_curved::surface_supported 的数值路径）",
            solid_name(solid),
            surface.kind()
        ),
    ))
}

/// 只统计**被面环引用**的 trim 对应边的使用次数：孤立 trim（面被删掉但
/// trims 表还留着）不算，避免把开放壳误判成闭合。
fn edge_uses_from_faces(brep: &Brep) -> Vec<usize> {
    let mut uses = vec![0usize; brep.edges.len()];
    for face in &brep.faces {
        for loop_index in &face.loops {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            for trim_index in &loop_.trims {
                if let Some(edge) = brep.trims.get(*trim_index).and_then(|trim| trim.edge) {
                    if let Some(slot) = uses.get_mut(edge) {
                        *slot += 1;
                    }
                }
            }
        }
    }
    uses
}

pub(crate) fn check_input_solid(brep: &Brep, label: &str) -> AdvResult<()> {
    if brep.faces.is_empty() {
        return Err(AdvError::new(
            "boolean.curved-empty",
            format!("{label} 没有面"),
        ));
    }
    if brep.edges.is_empty() || brep.vertices.is_empty() {
        return Err(AdvError::new(
            "boolean.curved-open",
            format!("{label} 没有 edges/vertices（缺完整拓扑），不是封闭实体"),
        ));
    }
    let uses = edge_uses_from_faces(brep);
    let naked = uses.iter().filter(|count| **count != 2).count();
    if naked != 0 {
        return Err(AdvError::new(
            "boolean.curved-open",
            format!(
                "{label} 有 {naked} 条边使用次数 != 2（开壳/非流形输入）；\
                 M5.1 只接受封闭实体（naked_edges=0）"
            ),
        ));
    }
    if !brep.tolerance.is_finite() || brep.tolerance <= 0.0 {
        return Err(AdvError::new(
            "boolean.curved-tolerance",
            format!("{label} 的 Brep 容差非法：{}", brep.tolerance),
        ));
    }
    Ok(())
}

/// 包围盒对角线长度（交线采样密度估计用）。
pub(crate) fn bbox_diagonal(bbox: Box3) -> f64 {
    let delta = bbox.max - bbox.min;
    delta.length()
}

/// 一对面的 S-S 选项：采样密度由两张面的包围盒尺度与弦高目标反解。
///
/// 闭式交线（圆/椭圆）的采样点数要满足弦高目标：圆半径 R 的最大弦高约
/// R·π²/(2n²)，反解 n ≥ π·√(R/(2·target_chord))。M5.0 默认 256 点对半径 ~1
/// 的圆弦高约 7.5e-5，比 `chord_tolerance` 大一个数量级；弦高过大时
/// 「交线-边界」折线求交的最近距离会随相位在 4e-5 附近浮动、事件时有时无
/// ——这正是球切片 phase 敏感的根因。这里取 2×`chord_tolerance` 作为弦高目标
/// （事件求交容差为 4×`chord_tolerance`，留 2 倍余量），兼顾稳定性与 O(n·m)
/// 求交成本。
///
/// 布尔（`Analysis::build_cuts`）与 P1 截面（`section_curves`）共用。
pub(crate) fn ss_options_for_faces(
    first_bbox: Box3,
    second_bbox: Box3,
    options: &CurvedBooleanOptions,
) -> SsOptions {
    let radius_bound = (0.5 * bbox_diagonal(first_bbox).max(bbox_diagonal(second_bbox)))
        .max(options.chord_tolerance);
    let target_chord = (2.0 * options.chord_tolerance).max(1e-12);
    let needed = std::f64::consts::PI * (radius_bound / (2.0 * target_chord)).sqrt();
    SsOptions {
        tolerance: options.tolerance.min(1e-8),
        closed_samples: (needed.ceil() as usize).clamp(256, 4096),
        ..SsOptions::default()
    }
}

pub(crate) fn boxes_overlap(a: Box3, b: Box3, margin: f64) -> bool {
    a.min.x <= b.max.x + margin
        && b.min.x <= a.max.x + margin
        && a.min.y <= b.max.y + margin
        && b.min.y <= a.max.y + margin
        && a.min.z <= b.max.z + margin
        && b.min.z <= a.max.z + margin
}

/// 点是否落在包围盒（按 `margin` 扩张）内。
#[inline]
fn point_near_box(point: Point3, bbox: Box3, margin: f64) -> bool {
    point.x >= bbox.min.x - margin
        && point.x <= bbox.max.x + margin
        && point.y >= bbox.min.y - margin
        && point.y <= bbox.max.y + margin
        && point.z >= bbox.min.z - margin
        && point.z <= bbox.max.z + margin
}

fn uv_distance(a: Uv, b: Uv) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

/// 面域判定（外环内部减内环内部），周期方向先平移到面域中心附近。
///
/// 返回 `None` 表示点落在某个环的边界容差内（分类歧义），与
/// [`PolygonIndex::contains`] 同口径。
#[allow(clippy::too_many_arguments)]
fn uv_in_face_parts(
    period_u: Option<f64>,
    u_range: [f64; 2],
    period_v: Option<f64>,
    v_range: [f64; 2],
    outer: &PolygonIndex,
    holes: &[PolygonIndex],
    uv: Uv,
    tolerance: f64,
) -> Option<bool> {
    let mut uv = uv;
    if let Some(period) = period_u {
        let center = 0.5 * (u_range[0] + u_range[1]);
        uv[0] = unwrap_near(uv[0], center, period);
    }
    if let Some(period) = period_v {
        let center = 0.5 * (v_range[0] + v_range[1]);
        uv[1] = unwrap_near(uv[1], center, period);
    }
    match outer.contains(uv, tolerance) {
        Some(false) => Some(false),
        None => None,
        Some(true) => {
            for hole in holes {
                match hole.contains(uv, tolerance) {
                    Some(true) => return Some(false),
                    None => return None,
                    Some(false) => {}
                }
            }
            Some(true)
        }
    }
}

/// [`AnalysisFace`] 的面域判定（含孔）。
fn face_contains_uv(face: &AnalysisFace, uv: Uv, tolerance: f64) -> Option<bool> {
    uv_in_face_parts(
        face.period_u,
        face.u_range,
        face.period_v,
        face.v_range,
        &face.loop_index,
        &face.holes_index,
        uv,
        tolerance,
    )
}

fn lerp_point(a: Point3, b: Point3, t: f64) -> Point3 {
    Point3::new(
        a.x + (b.x - a.x) * t,
        a.y + (b.y - a.y) * t,
        a.z + (b.z - a.z) * t,
    )
}

/// 把周期参数 `value` 平移到 `range` 内（多个候选时取最接近原值者）。
fn align_into_range(value: f64, range: [f64; 2], period: f64) -> f64 {
    if period <= 0.0 || !range[0].is_finite() || !range[1].is_finite() {
        return value;
    }
    let tolerance = period * 1e-6;
    let mut best: Option<(f64, f64)> = None;
    for turns in -3..=3 {
        let candidate = value + turns as f64 * period;
        if candidate >= range[0] - tolerance && candidate <= range[1] + tolerance {
            let deviation = (candidate - value).abs();
            if best
                .map(|(_, best_deviation)| deviation < best_deviation)
                .unwrap_or(true)
            {
                best = Some((candidate, deviation));
            }
        }
    }
    best.map(|(candidate, _)| candidate).unwrap_or(value)
}

fn sample_curve_directed(
    curve: &Curve,
    domain: [f64; 2],
    tolerance: f64,
) -> AdvResult<(Vec<f64>, Vec<Point3>)> {
    let tolerance = tolerance.max(1e-12);
    let start = geom_nurbs::evaluate_any(curve, domain[0]).map_err(AdvError::from)?;
    let end = geom_nurbs::evaluate_any(curve, domain[1]).map_err(AdvError::from)?;
    let mut output: Vec<(f64, Point3)> = vec![(domain[0], start)];
    let mut budget = 8192usize;
    subdivide_curve(
        curve,
        domain[0],
        start,
        domain[1],
        end,
        tolerance,
        0,
        &mut budget,
        &mut output,
    )?;
    let span = domain[1] - domain[0];
    let params = output
        .iter()
        .map(|(param, _)| (param - domain[0]) / span)
        .collect();
    let points = output.into_iter().map(|(_, point)| point).collect();
    Ok((params, points))
}

#[allow(clippy::too_many_arguments)]
fn subdivide_curve(
    curve: &Curve,
    t0: f64,
    p0: Point3,
    t1: f64,
    p1: Point3,
    tolerance: f64,
    depth: usize,
    budget: &mut usize,
    output: &mut Vec<(f64, Point3)>,
) -> AdvResult<()> {
    let middle = 0.5 * (t0 + t1);
    let pm = geom_nurbs::evaluate_any(curve, middle).map_err(AdvError::from)?;
    let chord_middle = lerp_point(p0, p1, 0.5);
    let deviation = pm.distance_to(chord_middle);
    if deviation <= tolerance || depth >= 20 || *budget == 0 {
        output.push((t1, p1));
        return Ok(());
    }
    *budget -= 1;
    subdivide_curve(
        curve,
        t0,
        p0,
        middle,
        pm,
        tolerance,
        depth + 1,
        budget,
        output,
    )?;
    subdivide_curve(
        curve,
        middle,
        pm,
        t1,
        p1,
        tolerance,
        depth + 1,
        budget,
        output,
    )
}

/* ───────── 折线求交：包围盒分箱候选 + 量化参数去重 ───────── */

/// 折线求交的结构性统计（性能回归用；正常路径上编译器会把纯写入丢弃）。
#[derive(Debug, Default, Clone, Copy)]
#[allow(dead_code)]
pub(crate) struct PolylineIntersectionStats {
    pub(crate) segments_a: usize,
    pub(crate) segments_b: usize,
    pub(crate) brute_force: bool,
    /// 经过包围盒分箱索引筛出、并去掉跨桶重复后的候选段对数。
    pub(crate) candidate_pairs: usize,
    /// 通过精确 3D 包围盒判定的段对数（真正进入 `segment_closest` 的数量）。
    pub(crate) aabb_passed: usize,
    pub(crate) hits: usize,
    /// 去重哈希表实际占用的桶数。
    pub(crate) dedup_buckets: usize,
}

/// 参数 `1e-9` 去重窗口（与旧实现的 `(existing_a - ta).abs() <= 1e-9` 一致）。
const DEDUP_PARAMETER_SCALE: f64 = 1e9;

/// 按参数 `1e-9` 量化后的去重表。
///
/// 语义与旧的线性扫描完全一致：任一新交点若与**已接受**交点的 A 参数相差
/// `<= 1e-9` 就丢弃（保留先出现的那个，输出顺序不变）。差别只在查询：
/// 两个相差不超过一个量化单位的参数必然落在量化键 `k-1..=k+1` 内，因此
/// 只查相邻 3 个桶即可，避免交点很多时的 O(k²)。
struct ParameterDedup {
    buckets: HashMap<i64, Vec<u32>>,
}

impl ParameterDedup {
    fn new() -> Self {
        Self {
            buckets: HashMap::new(),
        }
    }

    #[inline]
    fn key(param: f64) -> i64 {
        (param * DEDUP_PARAMETER_SCALE).floor() as i64
    }

    fn duplicate(&self, param: f64, output: &[(f64, f64, Point3)]) -> bool {
        let key = Self::key(param);
        for offset in -1..=1 {
            if let Some(indices) = self.buckets.get(&(key + offset)) {
                for &index in indices {
                    if (output[index as usize].0 - param).abs() <= 1e-9 {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn record(&mut self, param: f64, index: u32) {
        self.buckets
            .entry(Self::key(param))
            .or_default()
            .push(index);
    }

    fn bucket_count(&self) -> usize {
        self.buckets.len()
    }
}

/// 第 `index` 段的轴对齐包围盒（`[min; 3]`、`[max; 3]`）。
#[inline]
fn segment_box(points: &[Point3], index: usize) -> ([f64; 3], [f64; 3]) {
    let a = points[index];
    let b = points[index + 1];
    (
        [a.x.min(b.x), a.y.min(b.y), a.z.min(b.z)],
        [a.x.max(b.x), a.y.max(b.y), a.z.max(b.z)],
    )
}

/// 折线段包围盒的轴向均匀分箱索引。
///
/// 只用于把「可能相交」的段对筛出来：桶按 `tolerance` 扩张，查询时取 A 段
/// 覆盖的桶；桶内段再走原样的精确 3D 包围盒判定。因此候选集是原 O(n·m)
/// 段对集合的**超集**，交点、参数与顺序都不受影响。分箱轴取 B 包围盒跨度
/// 最大的轴，折线沿该轴天然局部化；桶数约为 `4·√n`（上限 512）。
struct SegmentBins {
    axis: usize,
    origin: f64,
    inv_cell: f64,
    bin_count: usize,
    starts: Vec<u32>,
    entries: Vec<u32>,
    boxes: Vec<([f64; 3], [f64; 3])>,
}

impl SegmentBins {
    fn build(points_b: &[Point3], tolerance: f64) -> Self {
        let count = points_b.len().saturating_sub(1);
        let boxes: Vec<([f64; 3], [f64; 3])> = (0..count)
            .map(|index| segment_box(points_b, index))
            .collect();
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for (box_min, box_max) in &boxes {
            for axis in 0..3 {
                low[axis] = low[axis].min(box_min[axis]);
                high[axis] = high[axis].max(box_max[axis]);
            }
        }
        let mut axis = 0usize;
        let mut largest = high[0] - low[0];
        for candidate in 1..3 {
            let extent = high[candidate] - low[candidate];
            if extent > largest {
                largest = extent;
                axis = candidate;
            }
        }
        // 桶数：每桶约 1/4·√n 段；至少 1，至多 512（避免小输入的桶初始化开销）。
        let bin_count = (((count as f64).sqrt() * 4.0).ceil() as usize)
            .clamp(1, 512)
            .min(count.max(1));
        let origin = low[axis] - tolerance;
        let span = (high[axis] + tolerance - origin).max(0.0);
        let inv_cell = if bin_count > 1 && span > 0.0 {
            bin_count as f64 / span
        } else {
            0.0
        };
        let bin_range = |box_min: &[f64; 3], box_max: &[f64; 3]| -> (usize, usize) {
            if inv_cell <= 0.0 {
                return (0, bin_count - 1);
            }
            let first = (((box_min[axis] - tolerance - origin) * inv_cell).floor() as i64)
                .clamp(0, bin_count as i64 - 1) as usize;
            let last = (((box_max[axis] + tolerance - origin) * inv_cell).floor() as i64)
                .clamp(0, bin_count as i64 - 1) as usize;
            (first.min(last), first.max(last))
        };
        let mut starts = vec![0u32; bin_count + 1];
        for (box_min, box_max) in &boxes {
            let (first, last) = bin_range(box_min, box_max);
            for bin in first..=last {
                starts[bin + 1] += 1;
            }
        }
        for bin in 0..bin_count {
            starts[bin + 1] += starts[bin];
        }
        let total = starts[bin_count] as usize;
        let mut cursor = starts.clone();
        let mut entries = vec![0u32; total];
        for (index, (box_min, box_max)) in boxes.iter().enumerate() {
            let (first, last) = bin_range(box_min, box_max);
            for bin in first..=last {
                entries[cursor[bin] as usize] = index as u32;
                cursor[bin] += 1;
            }
        }
        Self {
            axis,
            origin,
            inv_cell,
            bin_count,
            starts,
            entries,
            boxes,
        }
    }

    /// 把 A 段包围盒（按 `tolerance` 扩张）覆盖的桶内段索引追加到 `out`。
    fn candidates(&self, a_min: &[f64; 3], a_max: &[f64; 3], tolerance: f64, out: &mut Vec<u32>) {
        out.clear();
        if self.inv_cell <= 0.0 {
            out.extend(0..self.boxes.len() as u32);
            return;
        }
        let first = (((a_min[self.axis] - tolerance - self.origin) * self.inv_cell).floor() as i64)
            .clamp(0, self.bin_count as i64 - 1) as usize;
        let last = (((a_max[self.axis] + tolerance - self.origin) * self.inv_cell).floor() as i64)
            .clamp(0, self.bin_count as i64 - 1) as usize;
        for bin in first.min(last)..=first.max(last) {
            let start = self.starts[bin] as usize;
            let end = self.starts[bin + 1] as usize;
            out.extend_from_slice(&self.entries[start..end]);
        }
    }
}

/// 两条 3D 折线的交点：返回 `(参数A, 参数B, 交点)`。
///
/// 旧实现是 O(n_a·n_b) 双重循环（每对都重算 B 段包围盒）+ O(k²) 线性去重。
/// 现在：B 段包围盒只算一次，按跨度最大轴分箱，A 段只查覆盖到的桶；段对仍按
/// `i`、`j` 升序处理，交点/参数计算与旧实现逐位相同；去重改用 `1e-9` 量化
/// 参数哈希（相邻 3 桶精确比较），语义不变。
/// 点到 3D 折线的最短距离。
pub(crate) fn point_polyline_distance(point: Point3, polyline: &[Point3]) -> f64 {
    let mut best = f64::INFINITY;
    if polyline.len() == 1 {
        return polyline[0].distance_to(point);
    }
    for window in polyline.windows(2) {
        let start = window[0];
        let end = window[1];
        let delta = end - start;
        let length_squared = delta.dot(delta);
        let offset = point - start;
        let parameter = if length_squared <= 0.0 {
            0.0
        } else {
            (offset.dot(delta) / length_squared).clamp(0.0, 1.0)
        };
        let closest = start + delta * parameter;
        best = best.min(closest.distance_to(point));
    }
    best
}

/// 数值交线的**自适应加密**：同时控制两个误差源。
///
/// 1. **UV 参数中点偏差**（`uv_target`）：交线在 3D 里是直线、在某面参数域里
///    强弯曲时（平面 × 环带面），UV 折线会把面域切掉一块。
/// 2. **3D 弦高**（`chord_target`）：数值 marching 的步长按转角自适应，与
///    `chord_tolerance` 无关——实测圆锥（已转 NURBS）× 水平面得到半径 0.5
///    的圆只有 62 段，弦高 1.05e-3。这既让交线离周期 seam 边 1e-3（折线求交
///    找不到交点 → 面域 T 型节点 → 装配不闭合），也让圆盘面积少 0.19%
///    （圆锥横切交集体积直接差 1e-3 量级）。
///
/// 细分点用**交替投影**求交线上的真实点（而不是 3D 弦中点），投影失败就按
/// 原折线接受（不伪造点）。
/// 单面允许的最大切分区域数与整次布尔允许的最大总区域数。
///
/// 阈值依据（实测）：corpus 全量 200 例的最大总区域数 = 29（单面最多 9）；
/// ybox/cone/cyl 三个探针用例分别为 12/9/13。这里留一个数量级以上余量。
/// 在 `trace_regions` 与 `split_faces` 中就地早退，避免病态切分在 O(N²) 环包含
/// 判定或下游 `select` 射线分类上空耗/挂死。
const MAX_REGIONS_PER_PLAN: usize = 256;
const MAX_REGIONS_TOTAL: usize = 512;

/// 数值交线加密的总细分调用上限（跨全部切线段累计）。
///
/// 取值依据（实测）：环面 ybox 的每条交线用到 7687 / 7777 / 7596 次细分；
/// 取 60_000 约 8 倍余量。超出即说明交线存在尖角/退化段，应当报错而非挂住。
///
/// **注意**：这条守卫**没有**修好环面 xbox（seam 方向）的挂死——实测该用例
/// refine 阶段只用 7.7k 次、<1 s 就跑完，挂在下游（平面图/装配/measure）。
/// 它的价值是把「refine 侧的指数爆炸」这类未来故障从挂死转成显式错误。
const REFINE_CALL_BUDGET: usize = 60_000;

#[allow(clippy::too_many_arguments)]
fn refine_cut_uv(
    first_surface: &Surface,
    second_surface: &Surface,
    points: &mut Vec<Point3>,
    uv_first: &mut Vec<Uv>,
    uv_second: &mut Vec<Uv>,
    uv_target: f64,
    chord_target: f64,
    projection_residual: f64,
) -> AdvResult<()> {
    refine_cut_uv_with_budget(
        first_surface,
        second_surface,
        points,
        uv_first,
        uv_second,
        uv_target,
        chord_target,
        projection_residual,
        REFINE_CALL_BUDGET,
    )
}

#[allow(clippy::too_many_arguments)]
fn refine_cut_uv_with_budget(
    first_surface: &Surface,
    second_surface: &Surface,
    points: &mut Vec<Point3>,
    uv_first: &mut Vec<Uv>,
    uv_second: &mut Vec<Uv>,
    uv_target: f64,
    chord_target: f64,
    projection_residual: f64,
    call_budget: usize,
) -> AdvResult<()> {
    if points.len() < 2 || !uv_target.is_finite() || uv_target <= 0.0 {
        return Ok(());
    }
    if !chord_target.is_finite() || chord_target <= 0.0 {
        return Ok(());
    }
    // 反解允许的 3D 残差要覆盖「弦中点离曲面半个弦高」：否则交替投影第一步
    // 就被严格残差拒绝，`intersection_midpoint` 恒返回 None，3D 弦高加密被
    // 静默跳过（实测平面×圆锥的数值交线只剩 60 点，接缝交点事件漏掉）。
    let mut first = Projector::new_with_residual(first_surface.clone(), projection_residual)?;
    let mut second = Projector::new_with_residual(second_surface.clone(), projection_residual)?;
    let first_periods = [first.period_u(), first.period_v()];
    let second_periods = [second.period_u(), second.period_v()];
    let mut output: Vec<(Point3, Uv, Uv)> = Vec::with_capacity(points.len() * 2);
    output.push((points[0], uv_first[0], uv_second[0]));
    // 全局细分预算：`refine_cut_segment` 单条路径有 MAX_DEPTH，但**每条切线段**
    // 都会各自细分，总调用数按段数 × 2^MAX_DEPTH 增长；在交线 UV 出现「尖角」
    // （例如环面被平面切、seam 方向）时判据长期不满足，实测会挂死（CTO 复验：
    // 给 180 秒硬超时仍无输出）。预算耗尽转成**显式错误**，而不是挂住或静默
    // 交出错误几何。
    let mut refine_budget = call_budget;
    let mut refine_exhausted = false;
    for index in 1..points.len() {
        let start = (points[index - 1], uv_first[index - 1], uv_second[index - 1]);
        let end = (points[index], uv_first[index], uv_second[index]);
        refine_cut_segment(
            &mut first,
            &mut second,
            start,
            end,
            uv_target,
            chord_target,
            first_periods,
            second_periods,
            0,
            &mut output,
            &mut refine_budget,
            &mut refine_exhausted,
        );
        if refine_exhausted {
            break;
        }
        output.push(end);
    }
    if refine_exhausted {
        return Err(AdvError::new(
            "boolean.curved-refine-budget",
            format!(
                "数值交线加密超出预算（{call_budget} 次细分，交线 {} 段）：\
                 交线在参数域很可能存在尖角/退化段，已中止而不是继续挂住",
                points.len().saturating_sub(1)
            ),
        ));
    }
    points.clear();
    uv_first.clear();
    uv_second.clear();
    for (point, uv_a, uv_b) in output {
        points.push(point);
        uv_first.push(uv_a);
        uv_second.push(uv_b);
    }
    Ok(())
}

/// [`refine_cut_uv`] 的单段递归：成功细分时把内部点（不含末点）追加到 `output`。
#[allow(clippy::too_many_arguments)]
fn refine_cut_segment(
    first: &mut Projector,
    second: &mut Projector,
    start: (Point3, Uv, Uv),
    end: (Point3, Uv, Uv),
    uv_target: f64,
    chord_target: f64,
    first_periods: [Option<f64>; 2],
    second_periods: [Option<f64>; 2],
    depth: usize,
    output: &mut Vec<(Point3, Uv, Uv)>,
    budget: &mut usize,
    exhausted: &mut bool,
) {
    const MAX_DEPTH: usize = 12;
    if *budget == 0 {
        *exhausted = true;
        return;
    }
    *budget -= 1;
    let middle_point = lerp_point(start.0, end.0, 0.5);
    // 参数中点必须按**周期就近**取：S-S 每个采样点的周期 u/v 是回绕到 [0,2π)
    // 的原始值，直接算术平均会在跨接缝的段上取到对跖点（实测圆锥横切：
    // 分段插入点被放到圆对面，交线点序来回折返、折线面积≈0、面域成为
    // 退化环，装配缺面）。
    let middle_uv_first = uv_midpoint(start.1, end.1, first_periods);
    let middle_uv_second = uv_midpoint(start.2, end.2, second_periods);
    // 弦中点通常**不在**曲面上（差一个弦高），严格残差的投影会直接失败；
    // UV 判据只在投影成功时可用（3D 直线的交线弦中点恰在曲面上，此时成立）。
    let projected_first = first.project(middle_point, Some(middle_uv_first)).ok();
    let projected_second = second.project(middle_point, Some(middle_uv_second)).ok();
    let deviation = match (projected_first, projected_second) {
        (Some(projected_first), Some(projected_second)) => {
            uv_deviation(projected_first, middle_uv_first, first_periods).max(uv_deviation(
                projected_second,
                middle_uv_second,
                second_periods,
            ))
        }
        _ => 0.0,
    };
    // 交线上的真实中点：从 A 的参数中点（严格在 A 上）出发交替投影。数值
    // marching 的步长与弦高无关，只有把真实点找出来才能判断 3D 弦高、并用它
    // 当细分点。
    // 交替投影的种子优先取**弦中点各自投影到曲面的参数**：UV 算术中点
    // 在交线 UV 曲率大处（例如圆环面被平面切出的「尖角」附近）离真实中点
    // 很远，从它出发的交替投影可能收敛到另一侧的点，插入后折线在 UV 里
    // 来回折返、自交，面积/体积积分被这种折返污染。弦中点本身离真实交线
    // 不超过一个弦高，它的两曲面投影是可靠得多的种子。
    let (seed_first, seed_second) = match (projected_first, projected_second) {
        (Some(projected_first), Some(projected_second)) => (projected_first, projected_second),
        _ => (middle_uv_first, middle_uv_second),
    };
    let on_curve = intersection_midpoint(first, second, seed_first, seed_second, chord_target);
    let sag = on_curve
        .map(|(point, _, _)| (point - middle_point).length())
        .unwrap_or(0.0);
    let needs_uv = deviation.is_finite() && deviation > uv_target;
    let needs_chord = sag.is_finite() && sag > chord_target;
    if !(needs_uv || needs_chord) || depth >= MAX_DEPTH {
        return;
    }
    let split = match on_curve {
        Some(point) => point,
        None => match (projected_first, projected_second) {
            (Some(projected_first), Some(projected_second)) => {
                (middle_point, projected_first, projected_second)
            }
            _ => return,
        },
    };
    // 细分点贴到端点上就停（避免无限递归）。
    if (split.0 - start.0).length() <= 1e-12 || (split.0 - end.0).length() <= 1e-12 {
        return;
    }
    refine_cut_segment(
        first,
        second,
        start,
        split,
        uv_target,
        chord_target,
        first_periods,
        second_periods,
        depth + 1,
        output,
        budget,
        exhausted,
    );
    output.push(split);
    refine_cut_segment(
        first,
        second,
        split,
        end,
        uv_target,
        chord_target,
        first_periods,
        second_periods,
        depth + 1,
        output,
        budget,
        exhausted,
    );
}

/// 交线上弦中点附近的**真实点**：交替投影到两张曲面，直到两曲面的间隙收敛。
///
/// 收敛判据用 `residual`（远小于弦高目标即可定位真实点），最多 16 轮；两张
/// 曲面在该点附近相切/不收敛时返回 `None`，调用方退回弦中点（不伪造点）。
fn intersection_midpoint(
    first: &mut Projector,
    second: &mut Projector,
    hint_first: Uv,
    hint_second: Uv,
    residual: f64,
) -> Option<(Point3, Uv, Uv)> {
    let limit = (residual * 0.25).max(1e-12);
    // 从 A 的参数中点出发：这个点**严格在 A 上**，到 B 的距离是交线弯曲的
    // 一小部分，后续投影残差始终很小；直接从弦中点起步会因残差超限失败
    // （弦中点离曲面一个弦高，严格残差的投影直接 Err）。
    let mut uv_first = wrap_hint(first, hint_first);
    let mut uv_second = hint_second;
    let mut on_first = first.eval(uv_first).ok()?;
    for _ in 0..16 {
        let projected_second = second.project(on_first, Some(uv_second)).ok()?;
        let on_second = second.eval(projected_second).ok()?;
        let projected_first = first.project(on_second, Some(uv_first)).ok()?;
        let next_first = first.eval(projected_first).ok()?;
        uv_first = projected_first;
        uv_second = projected_second;
        let gap = (next_first - on_second).length();
        let step = (next_first - on_first).length();
        on_first = next_first;
        if gap <= limit || step <= 1e-13 {
            return Some((on_first, uv_first, uv_second));
        }
    }
    None
}

/// 把参数 hint 的周期 u/v 回绕进曲面自然域，避免 unwrap 后的参数落在结点域外。
fn wrap_hint(projector: &Projector, hint: Uv) -> Uv {
    let mut wrapped = hint;
    let Some((u_range, v_range)) = projector.domain() else {
        return wrapped;
    };
    for (axis, period, range) in [
        (0usize, projector.period_u(), u_range),
        (1usize, projector.period_v(), v_range),
    ] {
        if let Some(period) = period {
            if period > 0.0 && range[1] > range[0] {
                wrapped[axis] = range[0] + (hint[axis] - range[0]).rem_euclid(period);
            }
        }
    }
    wrapped
}

fn periodic_axis_midpoint(start: f64, end: f64, period: Option<f64>) -> f64 {
    let delta = match period {
        Some(period) if period > 0.0 => {
            let mut delta = (end - start).rem_euclid(period);
            if delta > 0.5 * period {
                delta -= period;
            }
            delta
        }
        _ => end - start,
    };
    start + 0.5 * delta
}

fn periodic_axis_deviation(projected: f64, expected: f64, period: Option<f64>) -> f64 {
    match period {
        Some(period) if period > 0.0 => {
            let around = (projected - expected).rem_euclid(period);
            around.min(period - around)
        }
        _ => (projected - expected).abs(),
    }
}

/// 参数中点：周期方向按「两点间最短位移的一半」取，避免跨接缝时取到另一支。
fn uv_midpoint(start: Uv, end: Uv, periods: [Option<f64>; 2]) -> Uv {
    [
        periodic_axis_midpoint(start[0], end[0], periods[0]),
        periodic_axis_midpoint(start[1], end[1], periods[1]),
    ]
}

fn uv_deviation(projected: Uv, expected: Uv, periods: [Option<f64>; 2]) -> f64 {
    periodic_axis_deviation(projected[0], expected[0], periods[0]).max(periodic_axis_deviation(
        projected[1],
        expected[1],
        periods[1],
    ))
}

/// 两条 3D 折线是否在同一几何上（双向 Hausdorff 距离都 ≤ `tolerance`）。
pub(crate) fn polylines_coincide(left: &[Point3], right: &[Point3], tolerance: f64) -> bool {
    if left.is_empty() || right.is_empty() {
        return false;
    }
    let (Some(left_box), Some(right_box)) = (Box3::from_points(left), Box3::from_points(right))
    else {
        return false;
    };
    if !boxes_overlap(left_box, right_box, tolerance) {
        return false;
    }
    left.iter()
        .all(|point| point_polyline_distance(*point, right) <= tolerance)
        && right
            .iter()
            .all(|point| point_polyline_distance(*point, left) <= tolerance)
}

fn polyline_intersections(
    points_a: &[Point3],
    params_a: &[f64],
    points_b: &[Point3],
    params_b: &[f64],
    tolerance: f64,
) -> Vec<(f64, f64, Point3)> {
    let mut stats = PolylineIntersectionStats::default();
    polyline_intersections_with_stats(
        points_a, params_a, points_b, params_b, tolerance, &mut stats,
    )
}

/// `polyline_intersections` 的带统计版本（回归测试用，正常路径丢弃 `stats`）。
pub(crate) fn polyline_intersections_with_stats(
    points_a: &[Point3],
    params_a: &[f64],
    points_b: &[Point3],
    params_b: &[f64],
    tolerance: f64,
    stats: &mut PolylineIntersectionStats,
) -> Vec<(f64, f64, Point3)> {
    let mut output: Vec<(f64, f64, Point3)> = Vec::new();
    let segments_a = points_a.len().saturating_sub(1);
    let segments_b = points_b.len().saturating_sub(1);
    stats.segments_a = segments_a;
    stats.segments_b = segments_b;
    if segments_a == 0 || segments_b == 0 {
        return output;
    }
    // 小规模直接双层循环：省掉索引构建/排序，和旧实现同一路径。
    let brute_force = segments_a.min(segments_b) <= 2 || segments_a * segments_b <= 1024;
    stats.brute_force = brute_force;
    let index = if brute_force {
        None
    } else {
        Some(SegmentBins::build(points_b, tolerance))
    };
    let mut candidates: Vec<u32> = Vec::new();
    let mut dedup = ParameterDedup::new();
    for i in 0..segments_a {
        let a0 = points_a[i];
        let a1 = points_a[i + 1];
        let a_min = [a0.x.min(a1.x), a0.y.min(a1.y), a0.z.min(a1.z)];
        let a_max = [a0.x.max(a1.x), a0.y.max(a1.y), a0.z.max(a1.z)];
        if let Some(index) = &index {
            index.candidates(&a_min, &a_max, tolerance, &mut candidates);
            candidates.sort_unstable();
            candidates.dedup();
        } else {
            candidates.clear();
            candidates.extend(0..segments_b as u32);
        }
        stats.candidate_pairs += candidates.len();
        for &j in &candidates {
            let j = j as usize;
            let b0 = points_b[j];
            let b1 = points_b[j + 1];
            let (b_min, b_max) = match &index {
                Some(index) => index.boxes[j],
                None => segment_box(points_b, j),
            };
            if a_max[0] + tolerance < b_min[0]
                || a_min[0] - tolerance > b_max[0]
                || a_max[1] + tolerance < b_min[1]
                || a_min[1] - tolerance > b_max[1]
                || a_max[2] + tolerance < b_min[2]
                || a_min[2] - tolerance > b_max[2]
            {
                continue;
            }
            stats.aabb_passed += 1;
            let (s, t, point, distance) = segment_closest(a0, a1, b0, b1);
            if distance > tolerance {
                continue;
            }
            let ta = params_a[i] + (params_a[i + 1] - params_a[i]) * s;
            if dedup.duplicate(ta, &output) {
                continue;
            }
            let tb = params_b[j] + (params_b[j + 1] - params_b[j]) * t;
            let index = output.len() as u32;
            output.push((ta, tb, point));
            dedup.record(ta, index);
            stats.hits += 1;
        }
    }
    stats.dedup_buckets = dedup.bucket_count();
    output
}

/// 线段-线段最近点（返回参数 s, t、最近点、距离）。
fn segment_closest(a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> (f64, f64, Point3, f64) {
    let u = a1 - a0;
    let v = b1 - b0;
    let w = a0 - b0;
    let a = u.dot(u);
    let b = u.dot(v);
    let c = v.dot(v);
    let d = u.dot(w);
    let e = v.dot(w);
    let denominator = a * c - b * b;
    let mut s;
    let mut t;
    if denominator.abs() <= 1e-30 {
        s = 0.0;
        t = if c > 0.0 {
            (e / c).clamp(0.0, 1.0)
        } else {
            0.0
        };
    } else {
        s = ((b * e - c * d) / denominator).clamp(0.0, 1.0);
        t = ((a * e - b * d) / denominator).clamp(0.0, 1.0);
    }
    for _ in 0..3 {
        let pa = a0 + u * s;
        if c > 0.0 {
            t = ((pa - b0).dot(v) / c).clamp(0.0, 1.0);
        }
        let pb = b0 + v * t;
        if a > 0.0 {
            s = ((pb - a0).dot(u) / a).clamp(0.0, 1.0);
        }
    }
    let pa = a0 + u * s;
    let pb = b0 + v * t;
    (s, t, lerp_point(pa, pb, 0.5), pa.distance_to(pb))
}

fn nearest_on_source(source: &Source, point: Point3) -> (f64, f64) {
    let mut best = (f64::INFINITY, 0.0);
    for index in 0..source.points.len().saturating_sub(1) {
        let (s, _t, _p, _distance) =
            segment_closest(source.points[index], source.points[index + 1], point, point);
        let closest = lerp_point(source.points[index], source.points[index + 1], s);
        let actual = closest.distance_to(point);
        if actual < best.0 {
            best = (
                actual,
                source.params[index] + (source.params[index + 1] - source.params[index]) * s,
            );
        }
    }
    (best.1, best.0)
}

pub(crate) fn collect_uv(uvs: &[Uv], params: &[f64], t0: f64, t1: f64) -> Vec<Uv> {
    if uvs.len() != params.len() || uvs.is_empty() {
        return Vec::new();
    }
    let mut output: Vec<Uv> = vec![uv_interpolate(uvs, params, t0)];
    for (index, &param) in params.iter().enumerate() {
        if param > t0 + 1e-12 && param < t1 - 1e-12 {
            output.push(uvs[index]);
        }
    }
    output.push(uv_interpolate(uvs, params, t1));
    output
}

fn uv_interpolate(uvs: &[Uv], params: &[f64], t: f64) -> Uv {
    if uvs.len() != params.len() || uvs.is_empty() {
        return [0.0, 0.0];
    }
    match params.binary_search_by(|value| value.total_cmp(&t)) {
        Ok(index) => uvs[index],
        Err(0) => uvs[0],
        Err(index) if index >= uvs.len() => *uvs.last().unwrap(),
        Err(index) => {
            let t0 = params[index - 1];
            let t1 = params[index];
            let ratio = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
            [
                uvs[index - 1][0] + (uvs[index][0] - uvs[index - 1][0]) * ratio,
                uvs[index - 1][1] + (uvs[index][1] - uvs[index - 1][1]) * ratio,
            ]
        }
    }
}

/// UV 折线按长度一半处的点。
fn polyline_midpoint(points: &[Uv]) -> Uv {
    if points.len() < 2 {
        return points.first().copied().unwrap_or([0.0, 0.0]);
    }
    // 两遍遍历、不分配：先求总弧长（累加顺序与旧实现相同），再定位中点。
    let mut total = 0.0;
    for pair in points.windows(2) {
        total += uv_distance(pair[0], pair[1]);
    }
    if total <= 0.0 {
        return points[0];
    }
    let mut remaining = total * 0.5;
    for index in 0..points.len() - 1 {
        let length = uv_distance(points[index], points[index + 1]);
        if remaining <= length {
            let ratio = if length > 0.0 {
                remaining / length
            } else {
                0.0
            };
            return [
                points[index][0] + (points[index + 1][0] - points[index][0]) * ratio,
                points[index][1] + (points[index + 1][1] - points[index][1]) * ratio,
            ];
        }
        remaining -= length;
    }
    *points.last().unwrap()
}

/// 片段退化：3D 弦长与 UV 尺寸都在容差内（重复事件产生的针状片）。
fn piece_degenerate(
    source: &Source,
    t0: f64,
    t1: f64,
    uv: &[Uv],
    options: &CurvedBooleanOptions,
) -> bool {
    if source.closed && t0 <= 1e-9 && t1 >= 1.0 - 1e-9 {
        // 整条闭合边（例如端盖整圆）：首末点相同但并非退化。
        return false;
    }
    let chord = source.point_at(t0).distance_to(source.point_at(t1));
    let uv_span = uv_distance(uv[0], *uv.last().unwrap());
    chord <= options.tolerance * 10.0 && uv_span <= options.uv_tolerance * 10.0
}

/// 把无界直线段延长到覆盖给定包围盒，并按直线参数**仿射**外推两面的 UV。
///
/// 直线同时落在两张解析曲面上时，`(u, v)` 沿直线参数仿射（平面仿射；
/// 圆柱上的直线只能是母线或等 v 圆，也是仿射）——这里校验这一点，不满足时
/// 显式报错，不做非线性外推。
fn extend_line_uv(
    points: &mut Vec<Point3>,
    uv_first: &mut Vec<Uv>,
    uv_second: &mut Vec<Uv>,
    origin: Point3,
    direction: Vec3,
    boxes: &[Box3; 2],
    uv_tolerance: f64,
) -> AdvResult<()> {
    if points.len() < 2 || uv_first.len() != points.len() || uv_second.len() != points.len() {
        return Ok(());
    }
    let params: Vec<f64> = points
        .iter()
        .map(|point| (*point - origin).dot(direction))
        .collect();
    let (t_first, t_last) = (params[0], *params.last().unwrap());
    if (t_last - t_first).abs() <= 1e-12 {
        return Ok(());
    }
    // 校验 UV 沿参数仿射。
    let check = |uvs: &[Uv]| -> bool {
        let (u0, u1) = (uvs[0], *uvs.last().unwrap());
        for (uv, &t) in uvs.iter().zip(params.iter()) {
            let ratio = (t - t_first) / (t_last - t_first);
            let predicted = [
                u0[0] + (u1[0] - u0[0]) * ratio,
                u0[1] + (u1[1] - u0[1]) * ratio,
            ];
            if uv_distance(predicted, *uv) > uv_tolerance * 100.0 {
                return false;
            }
        }
        true
    };
    if !check(uv_first) || !check(uv_second) {
        return Err(AdvError::new(
            "boolean.curved-line-uv",
            "无界交线在曲面参数域内不是仿射的，无法安全延长；M5.1 不做非线性外推",
        ));
    }
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for bbox in boxes {
        for x in [bbox.min.x, bbox.max.x] {
            for y in [bbox.min.y, bbox.max.y] {
                for z in [bbox.min.z, bbox.max.z] {
                    let t = (Point3::new(x, y, z) - origin).dot(direction);
                    low = low.min(t);
                    high = high.max(t);
                }
            }
        }
    }
    if !low.is_finite() || !high.is_finite() || high <= low {
        return Ok(());
    }
    let margin = (high - low) * 0.1 + 1e-6;
    low -= margin;
    high += margin;
    let ratio_low = (low - t_first) / (t_last - t_first);
    let ratio_high = (high - t_first) / (t_last - t_first);
    let (u0, u1) = (uv_first[0], *uv_first.last().unwrap());
    let (w0, w1) = (uv_second[0], *uv_second.last().unwrap());
    let uv_low = [
        u0[0] + (u1[0] - u0[0]) * ratio_low,
        u0[1] + (u1[1] - u0[1]) * ratio_low,
    ];
    let uv_high = [
        u0[0] + (u1[0] - u0[0]) * ratio_high,
        u0[1] + (u1[1] - u0[1]) * ratio_high,
    ];
    let vw_low = [
        w0[0] + (w1[0] - w0[0]) * ratio_low,
        w0[1] + (w1[1] - w0[1]) * ratio_low,
    ];
    let vw_high = [
        w0[0] + (w1[0] - w0[0]) * ratio_high,
        w0[1] + (w1[1] - w0[1]) * ratio_high,
    ];
    *points = vec![origin + direction * low, origin + direction * high];
    *uv_first = vec![uv_low, uv_high];
    *uv_second = vec![vw_low, vw_high];
    Ok(())
}

pub(crate) fn piece_inside_face(uv: &[Uv], face: &AnalysisFace, uv_tolerance: f64) -> bool {
    // 折线长度中点（不是下标中点：两点的短片段下标中点就是端点）。
    let middle = polyline_midpoint(uv);
    // 同时要求两个端点也在面域内（周期平移在 `face_contains_uv` 内处理）。
    let mut endpoints_ok = true;
    for uv in [uv[0], *uv.last().unwrap()] {
        if face_contains_uv(face, uv, uv_tolerance * 10.0) == Some(false) {
            endpoints_ok = false;
        }
    }
    endpoints_ok && face_contains_uv(face, middle, uv_tolerance * 10.0).unwrap_or(false)
}

/// 把一段片段 UV 平移到面的参数区间（u/v 周期方向各自对齐）：返回 `None`
/// 表示该片段属于同曲面的另一张面（周期方向只覆盖部分周期时）。
pub(crate) fn align_piece_uv(
    mut uv: Vec<Uv>,
    face: &AnalysisFace,
    options: &CurvedBooleanOptions,
) -> AdvResult<Option<Vec<Uv>>> {
    if uv.is_empty() {
        return Ok(None);
    }
    for (axis, period, range) in [
        (0usize, face.period_u, face.u_range),
        (1usize, face.period_v, face.v_range),
    ] {
        let Some(period) = period else {
            continue;
        };
        if !align_piece_axis(&mut uv, axis, period, range, options)? {
            return Ok(None);
        }
    }
    Ok(Some(uv))
}

fn align_piece_axis(
    uv: &mut [Uv],
    axis: usize,
    period: f64,
    range: [f64; 2],
    options: &CurvedBooleanOptions,
) -> AdvResult<bool> {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for point in uv.iter() {
        min = min.min(point[axis]);
        max = max.max(point[axis]);
    }
    let span = max - min;
    let tolerance = options.uv_tolerance * 100.0;
    if span > period + tolerance {
        return Err(AdvError::new(
            "boolean.curved-seam",
            format!(
                "交线片段在周期方向跨度为 {span}（周期 {period}）；M5.1 显式不支持\
                 跨接缝缠绕超过一周的交线"
            ),
        ));
    }
    let full_period = (range[1] - range[0]) >= period * (1.0 - 1e-6);
    let center = 0.5 * (range[0] + range[1]);
    let mut best: Option<(f64, f64)> = None;
    for turns in -4..=4 {
        let shift = turns as f64 * period;
        if min + shift >= range[0] - tolerance && max + shift <= range[1] + tolerance {
            let distance = (0.5 * (min + max) + shift - center).abs();
            if best
                .map(|(_, best_distance)| distance < best_distance)
                .unwrap_or(true)
            {
                best = Some((shift, distance));
            }
        }
    }
    match best {
        Some((shift, _)) => {
            for point in uv.iter_mut() {
                point[axis] += shift;
            }
            Ok(true)
        }
        None if full_period => Err(AdvError::new(
            "boolean.curved-seam",
            format!(
                "交线片段 UV 跨度 [{min}, {max}] 无法平移进面域区间 [{}, {}]；\
                 交线可能越过周期接缝",
                range[0], range[1]
            ),
        )),
        None => Ok(false),
    }
}

/* ───────────────────────── 质量属性 ───────────────────────── */

/// 公开质量属性入口的拓扑前置校验（G-2 在 adv 侧的对应项）。
///
/// 为什么放在**公开包装**里而不是 `measure_brep` 本体：`measure_brep` 有 4 个内部
/// 调用点，其中 `boolean_curved` 对**自己刚拼出来的产物**取质量属性。那种产物是
/// 机器生成的，未必带 `flags.topology_complete` 或记录自然域；把校验塞进本体
/// 会连带约束内部产物（可能误杀布尔自己的输出）。
///
/// 因此公开入口与 `geom_ops::solid_volume/area` 保持同一口径：非法 Brep 报错，
/// 错误码 `measure.topology`，消息带首条校验错误的 code 与 path。
fn validate_measure_topology(brep: &Brep) -> AdvResult<()> {
    let errors = geom_core::validate::validate_topology(brep)
        .and_then(|()| geom_core::validate::validate_closed_shell_topology(brep));
    let Err(errors) = errors else {
        return Ok(());
    };
    let detail = match errors.as_slice().first() {
        Some(error) => format!(
            "首条校验错误 {} at {}（共 {} 条）",
            error.code,
            error.path,
            errors.len()
        ),
        None => "拓扑校验失败".to_string(),
    };
    Err(AdvError::new(
        "measure.topology",
        format!("Brep 拓扑非法，无法计算质量属性：{detail}"),
    ))
}

/// 带 trim 的封闭 Brep 体积（散度定理 + UV 三角形 Gauss 积分）。
///
/// 这里返回**绝对值**是有意的：质量属性惯例上按正体积报告。但正因为绝对值
/// 抹掉了符号，本函数无法发现「整体内外翻转」；需要该判定的调用方应显式检查
/// 带符号体积（`boolean_curved` 用 `boolean.curved-orientation` 拒绝全局反向）。
///
/// 与 `geom_ops::solid_volume` 一样，非法拓扑先拒绝（`measure.topology`）。
pub fn trimmed_solid_volume(brep: &Brep, tolerance: f64) -> AdvResult<f64> {
    // 顺序有意：先跑 measure，让 `measure.naked-edge` / `measure.empty` /
    // `measure.tolerance` 这些**更具体**的诊断先给出；全通过了再判拓扑，
    // 补上「能算但与几何不符」的那类（如 `shell.orientation` 不一致）。
    let measure = measure_brep(brep, tolerance)?;
    validate_measure_topology(brep)?;
    Ok(measure.volume.abs())
}

/// 带 trim 的封闭 Brep 表面积。
///
/// 与 `geom_ops::solid_area` 一样，非法拓扑先拒绝（`measure.topology`）。
pub fn trimmed_solid_area(brep: &Brep, tolerance: f64) -> AdvResult<f64> {
    let measure = measure_brep(brep, tolerance)?;
    validate_measure_topology(brep)?;
    Ok(measure.area)
}

struct Measure {
    volume: f64,
    area: f64,
}

/// Brep 是否含「解析闭式反解未覆盖」的曲面（cone/torus/revolution/extrusion）。
///
/// 这类 Brep 在通用数值反解兜底之前，`measure_brep` 必然在投影阶段报
/// `boolean.curved-unsupported-surface`；因此只对它们启用的「pcurve 精确采样」
/// 快路不会改变任何既有可测输入的数值。
fn brep_needs_numeric_projection(brep: &Brep) -> bool {
    brep.surfaces.iter().any(|surface| {
        matches!(
            surface,
            Surface::Cone(_) | Surface::Torus(_) | Surface::Revolution(_) | Surface::Extrusion(_)
        )
    })
}

/// 面环上的一组曲面采样点：给通用数值反解推导有限参数域用。
///
/// 每条 trim 的 3D 曲线在自然域上取 5 个比例点（端点 + 3 个内点）。对无界参数
/// 方向（extrusion 的 u、cone 的 v）这些点的包围盒就是面片在该方向的跨度；
/// 端点保证两个极端都被覆盖。布尔（`Analysis::add_solid`）与质量属性
/// （`measure_brep`）共用。
pub(crate) fn surface_loop_samples(brep: &Brep, face: &Face) -> Vec<Point3> {
    let mut points = Vec::new();
    for loop_index in &face.loops {
        let Some(loop_) = brep.loops.get(*loop_index) else {
            continue;
        };
        for trim_index in &loop_.trims {
            let Some(trim) = brep.trims.get(*trim_index) else {
                continue;
            };
            let Some(curve) = trim.curve_3d.and_then(|index| brep.curves.get(index)) else {
                continue;
            };
            let Some(domain) = curve.natural_domain() else {
                continue;
            };
            for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let parameter = domain[0] + (domain[1] - domain[0]) * fraction;
                if let Ok(point) = geom_nurbs::evaluate_any(curve, parameter) {
                    if point.is_finite() {
                        points.push(point);
                    }
                }
            }
        }
    }
    points
}

/// 解析曲面「接缝环」面的兜底参数域（记录的自然域）。
///
/// 只接受**有显式记录且有限**自然域的解析面（cylinder/cone/sphere/torus）：
/// 这类面在构造/抽壳/布尔输出里常用一条闭合接缝边（或退化环）表示整块参数
/// 矩形，此时 UV 环面积退化、没有区域可积，而**记录的自然域矩形就是面域本身**。
/// 平面/自由曲面（NURBS）与旋转/拉伸曲面不兜底——它们的自然域不必然是面域，
/// 按整块曲面积分会把裁剪区域误当整面、虚增体积/面积（与 geom-ops
/// `construct::analytic_seam_area` 同口径）。
fn analytic_seam_rectangle(
    brep: &Brep,
    face_index: usize,
    surface: &Surface,
) -> Option<([f64; 2], [f64; 2])> {
    if !matches!(
        surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    ) {
        return None;
    }
    let domain = brep.face_natural_domain(face_index)?;
    if !domain.is_valid() {
        return None;
    }
    let (u, v) = (domain.u, domain.v);
    if !u[0].is_finite() || !u[1].is_finite() || !v[0].is_finite() || !v[1].is_finite() {
        return None;
    }
    if u[1] <= u[0] || v[1] <= v[0] {
        return None;
    }
    Some((u, v))
}

fn measure_brep(brep: &Brep, tolerance: f64) -> AdvResult<Measure> {
    if brep.faces.is_empty() {
        return Err(AdvError::new("measure.empty", "Brep 没有面"));
    }
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(AdvError::new(
            "measure.tolerance",
            format!("容差必须是有限正数，实际 {tolerance}"),
        ));
    }
    let uses = edge_uses_from_faces(brep);
    if uses.iter().any(|count| *count != 2) {
        return Err(AdvError::new(
            "measure.naked-edge",
            "Brep 有裸边（edge 使用次数 != 2），不能做质量属性",
        ));
    }
    // 含数值曲面的 Brep：环内每条 trim 都有 pcurve 时按 pcurve 精确采样。
    // 3D 弧的弦高采样（弦高 = brep.tolerance·50）会把端盖圆盘面积算亏 ~1e-5，
    // 达不到「与 geom_ops 相对差 ≤1e-6」的要求；pcurve 是构造时的解析映射，
    // 采样弦高按测量容差取 0.1×（≈1e-7），面积误差 ~1e-7。
    let numeric_brep = brep_needs_numeric_projection(brep);
    let pcurve_chord = (tolerance * 0.1).max(1e-9);
    let reference = brep_reference(brep);
    let mut volume = 0.0;
    let mut area = 0.0;
    let mut face_contributions: Vec<(usize, f64)> = Vec::with_capacity(brep.faces.len());
    for (face_index, face) in brep.faces.iter().enumerate() {
        let volume_before = volume;
        let surface = brep.surfaces.get(face.surface).ok_or_else(|| {
            AdvError::new(
                "measure.surface",
                format!("faces[{face_index}] 曲面索引越界"),
            )
        })?;
        let samples = if numeric_brep {
            surface_loop_samples(brep, face)
        } else {
            Vec::new()
        };
        let mut projector = Projector::new_with_residual_and_points(
            surface.clone(),
            (tolerance * 100.0).max(1e-6),
            &samples,
        )?;
        let mut polygons: Vec<(LoopKind, Vec<Uv>)> = Vec::new();
        for loop_index in &face.loops {
            let loop_ = brep.loops.get(*loop_index).ok_or_else(|| {
                AdvError::new("measure.loop", format!("loops[{loop_index}] 越界"))
            })?;
            let polygon = measure_loop_polygon(
                brep,
                *loop_index,
                &mut projector,
                numeric_brep,
                pcurve_chord,
            )?;
            if polygon.len() >= 3 {
                polygons.push((loop_.kind, polygon));
            }
        }
        // 接缝环解析面兜底：整块参数矩形只用一条闭合接缝边/退化环表示时，
        // UV 环退化为零面积（多边形的点数甚至不足 3），侧面贡献会被算成 0。
        // 这类面的**记录自然域就是面域本身**，改在自然域矩形上积分；只对
        // cylinder/cone/sphere/torus 兜底（平面/自由曲面/旋转拉伸不兜底，见
        // [`analytic_seam_rectangle`]）。正常面走原路径，不重复计数。
        if let Some((u_range, v_range)) = analytic_seam_rectangle(brep, face_index, surface) {
            let rectangle_uv_area =
                (u_range[1] - u_range[0]).abs() * (v_range[1] - v_range[0]).abs();
            let total_abs_uv_area: f64 = polygons
                .iter()
                .map(|(_, polygon)| signed_area(polygon).abs())
                .sum();
            let degenerate = polygons.is_empty()
                || total_abs_uv_area <= 1e-16
                || total_abs_uv_area <= rectangle_uv_area * 1e-12;
            // 只在「空环或单外环」时兜底：带内环（孔）的面不能把整块自然域当
            // 面域，否则孔会被填掉。
            let single_outer =
                polygons.len() <= 1 && polygons.iter().all(|(kind, _)| *kind == LoopKind::Outer);
            if degenerate && single_outer {
                let rectangle = [
                    [u_range[0], v_range[0]],
                    [u_range[1], v_range[0]],
                    [u_range[1], v_range[1]],
                    [u_range[0], v_range[1]],
                ];
                let loop_area =
                    integrate_uv_polygon(&mut projector, &rectangle, Integrand::Area, reference)?;
                let loop_volume =
                    integrate_uv_polygon(&mut projector, &rectangle, Integrand::Volume, reference)?;
                // 接缝环没有环方向可用：外法向就是曲面参数法向，面自身反转
                // （`face.reversed` / ON_Brep m_bRev）时再取反——与
                // `geom_ops::construct::face_orientation_sign` 的退化兜底同口径。
                let orientation = if face.reversed { -1.0 } else { 1.0 };
                area += loop_area;
                volume += orientation * loop_volume;
                face_contributions.push((face_index, volume - volume_before));
                continue;
            }
        }
        if polygons.is_empty() {
            continue;
        }
        let mut signed_uv_area = 0.0;
        for (kind, polygon) in &polygons {
            let sign = if *kind == LoopKind::Outer { 1.0 } else { -1.0 };
            // 保留外环的**带符号**面积：带孔实体的内圆柱壁外环在 UV 里是
            // 负面积（外法向与曲面法向相反）。旧实现用 abs 把方向信息抹掉，
            // 会把孔壁的体积贡献算成正号（孔反而“增加”体积）。
            signed_uv_area += sign * signed_area(polygon);
        }
        if signed_uv_area.abs() <= 1e-16 {
            return Err(AdvError::new(
                "measure.orientation",
                format!("faces[{face_index}] 的 UV 环面积退化，无法定向"),
            ));
        }
        let orientation = if face.reversed {
            -signed_uv_area.signum()
        } else {
            signed_uv_area.signum()
        };
        match surface {
            Surface::Plane(plane) => {
                let cross = plane.x_axis.cross(plane.y_axis());
                for (kind, polygon) in &polygons {
                    let sign = if *kind == LoopKind::Outer { 1.0 } else { -1.0 };
                    let uv_area = signed_area(polygon).abs();
                    let face_area = uv_area * cross.length();
                    area += sign * face_area;
                    // (S − ref)·(Su × Sv) = (origin − ref)·cross（常数）。
                    volume +=
                        orientation * sign * (plane.origin - reference).dot(cross) * uv_area / 3.0;
                }
            }
            Surface::Cylinder(cylinder) => {
                let axis = cylinder
                    .axis
                    .normalized()
                    .ok_or_else(|| AdvError::new("measure.surface", "圆柱轴退化"))?;
                let x_axis = cylinder
                    .x_axis
                    .normalized()
                    .ok_or_else(|| AdvError::new("measure.surface", "圆柱 x 轴退化"))?;
                let y_axis = axis.cross(x_axis);
                let origin = cylinder.origin;
                let offset = origin - reference;
                let a = offset.dot(x_axis);
                let b = offset.dot(y_axis);
                for (kind, polygon) in &polygons {
                    let sign = if *kind == LoopKind::Outer { 1.0 } else { -1.0 };
                    let (mut isot, mut icos) = trig_boundary_integrals(polygon);
                    if signed_area(polygon) < 0.0 {
                        // 上面按 CCW 归一化；CW 时 Green 积分整体反号。
                        isot = -isot;
                        icos = -icos;
                    }
                    let uv_area = signed_area(polygon).abs();
                    area += sign * cylinder.radius * uv_area;
                    let integral =
                        cylinder.radius * (a * icos + b * isot + cylinder.radius * uv_area) / 3.0;
                    volume += orientation * sign * integral;
                }
            }
            Surface::Sphere(_)
            | Surface::Nurbs(_)
            | Surface::Cone(_)
            | Surface::Torus(_)
            | Surface::Revolution(_)
            | Surface::Extrusion(_) => {
                for (kind, polygon) in &polygons {
                    let sign = if *kind == LoopKind::Outer { 1.0 } else { -1.0 };
                    let loop_area =
                        integrate_uv_polygon(&mut projector, polygon, Integrand::Area, reference)?;
                    let loop_volume = integrate_uv_polygon(
                        &mut projector,
                        polygon,
                        Integrand::Volume,
                        reference,
                    )?;
                    area += sign * loop_area;
                    volume += orientation * sign * loop_volume;
                }
            }
        }
        face_contributions.push((face_index, volume - volume_before));
    }
    check_measure_orientation(brep, &face_contributions)?;
    Ok(Measure { volume, area })
}

/// 拒绝「体积被相互抵消」的度量结果。
///
/// 朝向不一致的输入（某个面翻转、或布尔输出壳方向错乱）会让各面的带符号体积
/// 贡献互相抵消，而 `measure_brep` 末尾 `.abs()` 又把它掩盖成「接近 0 但仍是 Ok」
/// 的错数：实测两个不相交单位立方体 Union 得 `2.78e-17`（期望 2.0），
/// `naked_edges=0`、`shells=2`、`strict=true` 全部放行。
///
/// 判据用「净体积 / 贡献绝对值之和」：正常实体该比值远大于 1e-6（薄板、凹多面体
/// 也满足），只有真正抵消时才会掉到 1e-15 量级。
fn check_measure_orientation(brep: &Brep, contributions: &[(usize, f64)]) -> AdvResult<()> {
    let magnitude: f64 = contributions.iter().map(|(_, value)| value.abs()).sum();
    let net: f64 = contributions.iter().map(|(_, value)| value).sum();
    if magnitude <= 0.0 {
        return Ok(());
    }
    let ratio = net.abs() / magnitude;
    if ratio <= 1e-6 {
        let shells = brep.shells.len();
        return Err(AdvError::new(
            "measure.orientation",
            format!(
                "面朝向不一致导致体积被相互抵消（净 {net:.6e} / 贡献绝对值之和 {magnitude:.6e} = {ratio:.3e}，{shells} 个壳）；拒绝返回接近 0 的错误体积"
            ),
        ));
    }
    Ok(())
}

/// 多边形面积质心（Shoelace 加权）。
fn polygon_area_centroid(polygon: &[Uv]) -> Option<Uv> {
    if polygon.len() < 3 {
        return None;
    }
    let mut area = 0.0;
    let mut cx = 0.0;
    let mut cy = 0.0;
    for index in 0..polygon.len() {
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let cross = current[0] * next[1] - next[0] * current[1];
        area += cross;
        cx += (current[0] + next[0]) * cross;
        cy += (current[1] + next[1]) * cross;
    }
    if area.abs() <= 1e-30 {
        return None;
    }
    Some([cx / (3.0 * area), cy / (3.0 * area)])
}

/// 多边形三角化（面片求积用）。
///
/// 先试「面积质心扇形」：UV 环动辄上千点（圆弧/交线的折线近似），耳切的
/// O(n²) 既慢又容易在共线点上退化；扇形 O(n) 且每个三角形都小、Gauss 更准。
/// 校验：中心在多边形内、所有三角形同向、面积和等于多边形面积；不满足时
/// 退回通用耳切。
fn triangulate_region(polygon: &[Uv]) -> Vec<[Uv; 3]> {
    if polygon.len() < 3 {
        return Vec::new();
    }
    let signed = signed_area(polygon);
    if signed.abs() > 1e-16 {
        if let Some(center) = polygon_area_centroid(polygon) {
            if point_in_polygon_fast(center, polygon) {
                let mut triangles: Vec<[Uv; 3]> = Vec::with_capacity(polygon.len());
                let mut sum = 0.0;
                let mut valid = true;
                for index in 0..polygon.len() {
                    let next = (index + 1) % polygon.len();
                    let triangle = [center, polygon[index], polygon[next]];
                    let area = signed_area(&triangle);
                    if area.abs() <= 1e-18 {
                        // 重复点/共线边：跳过，不影响覆盖。
                        continue;
                    }
                    if area * signed <= 0.0 {
                        valid = false;
                        break;
                    }
                    sum += area;
                    triangles.push(triangle);
                }
                if valid && (sum - signed).abs() <= signed.abs() * 1e-9 + 1e-18 {
                    return triangles;
                }
            }
        }
    }

    decompose_trapezoids(polygon, signed)
}

/// 按 u 坐标做梯形分解，返回覆盖精确、方向与输入环一致的三角形。
///
/// 质心扇形只对「关于质心星形」的多边形精确。环面补区域（矩形减孔、弦切
/// 缺口）不是星形的：扇形校验会失败，旧实现于是把环均匀抽稀到 200 点再耳切
/// ——抽稀会切掉缺口/弦切边界，耳切在近共线残环上还会提前 break，实测三角
/// 覆盖只剩原面积的 28%~72%，体积系统性偏低 1%~3%（G-3d 目标 A 的根因）。
///
/// 梯形分解只依赖「相邻两条竖向分界线之间、多边形边界条带内不相交」这一
/// 简单多边形基本性质：取所有顶点的 u 作分界线，条带内用偶奇规则把上/下
/// 边界配对，每个梯形拆成两个三角形。覆盖精确，方向与输入环一致（调用方
/// 的带符号体积依赖方向）。
fn decompose_trapezoids(polygon: &[Uv], signed: f64) -> Vec<[Uv; 3]> {
    let count = polygon.len();
    if count < 3 || signed.abs() <= 1e-18 {
        return Vec::new();
    }
    let mut lines: Vec<f64> = polygon.iter().map(|point| point[0]).collect();
    lines.sort_by(|left, right| left.total_cmp(right));
    let span = lines.last().copied().unwrap_or(0.0) - lines.first().copied().unwrap_or(0.0);
    if !span.is_finite() || span <= 0.0 {
        return Vec::new();
    }
    // 投影回来的顶点坐标带 1e-16 量级噪声：近乎重合的 u 分界线必须并成一条，
    // 否则会切出零宽条带、在中点处把端点当跨越边，交点数为奇数。
    let thin = span * 1e-12;
    lines.dedup_by(|left, right| (*left - *right).abs() <= thin);
    if lines.len() < 2 {
        return Vec::new();
    }
    // 竖直边不跨条带；水平边在条带内 v 为常数，由偶奇配对自然处理。
    let mut edges: Vec<(Uv, Uv)> = Vec::with_capacity(count);
    for index in 0..count {
        let start = polygon[index];
        let end = polygon[(index + 1) % count];
        if start[0] != end[0] {
            edges.push((start, end));
        }
    }
    let value_at = |edge: &(Uv, Uv), u: f64| -> f64 {
        let (start, end) = *edge;
        start[1] + (end[1] - start[1]) * ((u - start[0]) / (end[0] - start[0]))
    };
    let mut triangles: Vec<[Uv; 3]> = Vec::new();
    for window in lines.windows(2) {
        let (u0, u1) = (window[0], window[1]);
        if u1 - u0 <= thin {
            continue;
        }
        let middle = 0.5 * (u0 + u1);
        // 条带中点处按偶奇规则求交：跨中点的边按 v 排序后两两配对。
        let mut crossings: Vec<(f64, usize)> = Vec::new();
        for (index, edge) in edges.iter().enumerate() {
            let low = edge.0[0].min(edge.1[0]);
            let high = edge.0[0].max(edge.1[0]);
            if low < middle && middle < high {
                crossings.push((value_at(edge, middle), index));
            }
        }
        if crossings.len() < 2 || crossings.len() % 2 != 0 {
            // 简单多边形的中点必被偶数条边跨过；数值退化退回耳切（旧兜底），
            // 不静默丢面积。
            return triangulate(polygon, 1e-12);
        }
        crossings.sort_by(|left, right| left.0.total_cmp(&right.0));
        for pair in crossings.chunks(2) {
            let low_edge = &edges[pair[0].1];
            let high_edge = &edges[pair[1].1];
            let (low0, high0) = (value_at(low_edge, u0), value_at(high_edge, u0));
            let (low1, high1) = (value_at(low_edge, u1), value_at(high_edge, u1));
            for triangle in [
                [[u0, low0], [u0, high0], [u1, high1]],
                [[u0, low0], [u1, high1], [u1, low1]],
            ] {
                let area = signed_area(&triangle);
                if area.abs() <= 1e-18 {
                    continue;
                }
                // 方向与输入环一致：带符号体积的符号依赖它。
                if area * signed < 0.0 {
                    triangles.push([triangle[0], triangle[2], triangle[1]]);
                } else {
                    triangles.push(triangle);
                }
            }
        }
    }
    // 覆盖度不变量：梯形分解必须精确覆盖（简单多边形恒成立）。极端数值
    // 退化时退回耳切（方向按 CCW 归一化，与旧兜底同口径）。
    let produced: f64 = triangles.iter().map(|t| signed_area(t).abs()).sum();
    if (produced - signed.abs()).abs() > signed.abs() * 1e-9 + 1e-18 {
        return triangulate(polygon, 1e-12);
    }
    triangles
}

/// 曲面在参数域内的 C0/C1 断线（NURBS 内部结点、解析曲面的脊线）。
fn surface_break_lines(surface: &Surface) -> (Vec<f64>, Vec<f64>) {
    match surface {
        Surface::Nurbs(nurbs) => {
            let mut u: Vec<f64> = nurbs.knots_u.to_vec();
            let mut v: Vec<f64> = nurbs.knots_v.to_vec();
            u.sort_by(|left, right| left.total_cmp(right));
            v.sort_by(|left, right| left.total_cmp(right));
            u.dedup();
            v.dedup();
            // 去掉两端（夹紧端不是内部断线）。
            if u.len() > 2 {
                u.remove(0);
                u.pop();
            } else {
                u.clear();
            }
            if v.len() > 2 {
                v.remove(0);
                v.pop();
            } else {
                v.clear();
            }
            (u, v)
        }
        _ => (Vec::new(), Vec::new()),
    }
}

/// 用参数线把 UV 多边形切成若干块（保持覆盖与方向）。
fn split_polygon_by_surface_lines(polygon: &[Uv], surface: &Surface) -> Vec<Vec<Uv>> {
    let (lines_u, lines_v) = surface_break_lines(surface);
    let mut pieces: Vec<Vec<Uv>> = vec![polygon.to_vec()];
    for line in lines_u {
        pieces = split_pieces(pieces, 0, line);
    }
    for line in lines_v {
        pieces = split_pieces(pieces, 1, line);
    }
    pieces
        .into_iter()
        .filter(|piece| piece.len() >= 3 && signed_area(piece).abs() > 1e-16)
        .collect()
}

fn split_pieces(pieces: Vec<Vec<Uv>>, axis: usize, line: f64) -> Vec<Vec<Uv>> {
    let mut output: Vec<Vec<Uv>> = Vec::with_capacity(pieces.len() * 2);
    for piece in pieces {
        let (low, high) = clip_polygon_by_line(&piece, axis, line);
        if low.len() >= 3 && signed_area(&low).abs() > 1e-16 {
            output.push(low);
        }
        if high.len() >= 3 && signed_area(&high).abs() > 1e-16 {
            output.push(high);
        }
    }
    output
}

/// 用 `x_axis = line` 的半平面把多边形一分为二（Sutherland–Hodgman）。
fn clip_polygon_by_line(polygon: &[Uv], axis: usize, line: f64) -> (Vec<Uv>, Vec<Uv>) {
    let inside_low = |point: Uv| point[axis] <= line;
    let mut low: Vec<Uv> = Vec::with_capacity(polygon.len() + 2);
    let mut high: Vec<Uv> = Vec::with_capacity(polygon.len() + 2);
    for index in 0..polygon.len() {
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let current_low = inside_low(current);
        let next_low = inside_low(next);
        if current_low {
            low.push(current);
        } else {
            high.push(current);
        }
        if current_low != next_low {
            let denominator = next[axis] - current[axis];
            if denominator.abs() > 0.0 {
                let ratio = (line - current[axis]) / denominator;
                let point = [
                    current[0] + (next[0] - current[0]) * ratio,
                    current[1] + (next[1] - current[1]) * ratio,
                ];
                low.push(point);
                high.push(point);
            }
        }
    }
    (low, high)
}

/// 非平面/圆柱面片的 UV「区域」积分（`loop` 有符号：外环 +、内环 − 由调用方处理）。
fn integrate_uv_polygon_recursive(
    projector: &mut Projector,
    polygon: &[Uv],
    integrand: Integrand,
    reference: Point3,
) -> AdvResult<f64> {
    // 先在曲面 C0 参数线处把区域切开：有理/NURBS 曲面的结点处被积函数可能
    // 跳变，切开后每个子多边形内部光滑，低阶 Gauss 才可靠。
    let pieces = split_polygon_by_surface_lines(polygon, projector.surface());
    let mut total = 0.0;
    for piece in &pieces {
        let triangles = triangulate_region(piece);
        for triangle in &triangles {
            integrate_uv_triangle(projector, triangle, integrand, reference, 0, &mut total)?;
        }
    }

    Ok(total)
}

/// 三角形 UV 子分求积：大三角形（参数跨度大）递归四分，避免低阶 Gauss 把
/// 三角/有理参数化的高频部分积错。
fn integrate_uv_triangle(
    projector: &mut Projector,
    triangle: &[Uv; 3],
    integrand: Integrand,
    reference: Point3,
    depth: usize,
    total: &mut f64,
) -> AdvResult<()> {
    let area = signed_area(triangle).abs();
    if area <= 1e-16 {
        return Ok(());
    }
    // 子分判据用**面积**而不是跨度：扇形三角化会产生「细长」三角形（跨度大、
    // 面积小），按跨度分会把细长片无限四分（爆炸）。曲面的 C0 结点由调用方
    // 先按参数线切分（见 [`split_polygon_by_lines`]），保证每个三角形内被积
    // 函数光滑。
    if area <= 0.0025 || depth >= 6 {
        let value = integrate_uv_triangle_rule(projector, triangle, integrand, reference, area)?;
        *total += value;
        return Ok(());
    }
    // 三条边中点，一分为四。
    let middle = |a: Uv, b: Uv| -> Uv { [(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5] };
    let m01 = middle(triangle[0], triangle[1]);
    let m12 = middle(triangle[1], triangle[2]);
    let m20 = middle(triangle[2], triangle[0]);
    for sub in [
        [triangle[0], m01, m20],
        [m01, triangle[1], m12],
        [m20, m12, triangle[2]],
        [m01, m12, m20],
    ] {
        integrate_uv_triangle(projector, &sub, integrand, reference, depth + 1, total)?;
    }
    Ok(())
}

/// 三角形 7 点 Gauss（Dunavant 5 阶）。
fn integrate_uv_triangle_rule(
    projector: &mut Projector,
    triangle: &[Uv; 3],
    integrand: Integrand,
    reference: Point3,
    area: f64,
) -> AdvResult<f64> {
    {
        const RULES: [[f64; 3]; 7] = [
            [
                0.333_333_333_333_333_3,
                0.333_333_333_333_333_3,
                0.333_333_333_333_333_3,
            ],
            [
                0.059_715_871_647_634_5,
                0.470_142_064_176_182_7,
                0.470_142_064_176_182_7,
            ],
            [
                0.470_142_064_176_182_7,
                0.059_715_871_647_634_5,
                0.470_142_064_176_182_7,
            ],
            [
                0.470_142_064_176_182_7,
                0.470_142_064_176_182_7,
                0.059_715_871_647_634_5,
            ],
            [
                0.797_426_985_353_087,
                0.101_286_507_323_456,
                0.101_286_507_323_456,
            ],
            [
                0.101_286_507_323_456,
                0.797_426_985_353_087,
                0.101_286_507_323_456,
            ],
            [
                0.101_286_507_323_456,
                0.101_286_507_323_456,
                0.797_426_985_353_087,
            ],
        ];
        const WEIGHTS: [f64; 7] = [
            0.225,
            0.132_394_152_788_506,
            0.132_394_152_788_506,
            0.132_394_152_788_506,
            0.125_939_180_544_827,
            0.125_939_180_544_827,
            0.125_939_180_544_827,
        ];
        let mut total = 0.0;
        for (rule, weight) in RULES.iter().zip(WEIGHTS.iter()) {
            let u = triangle[0][0] * rule[0] + triangle[1][0] * rule[1] + triangle[2][0] * rule[2];
            let v = triangle[0][1] * rule[0] + triangle[1][1] * rule[1] + triangle[2][1] * rule[2];
            let partials = projector.derivatives([u, v])?;
            let normal = partials.du.cross(partials.dv);
            match integrand {
                Integrand::Area => total += normal.length() * weight * area,
                Integrand::Volume => {
                    total += (partials.point - reference).dot(normal) * weight * area / 3.0
                }
            }
        }
        Ok(total)
    }
}

/// 圆柱参数平面上的 Green 积分：
/// `∫∫ cos u dA = ∮ sin u dv`、`∫∫ sin u dA = −∮ cos u dv`（多边形按 CCW 传入）。
fn trig_boundary_integrals(polygon: &[Uv]) -> (f64, f64) {
    let mut integral_sin = 0.0;
    let mut integral_cos = 0.0;
    for index in 0..polygon.len() {
        let current = polygon[index];
        let next = polygon[(index + 1) % polygon.len()];
        let du = next[0] - current[0];
        let dv = next[1] - current[1];
        if dv == 0.0 {
            continue;
        }
        let (sin_term, cos_term) = if du.abs() > 1e-12 {
            (
                (current[0].cos() - next[0].cos()) / du,
                (next[0].sin() - current[0].sin()) / du,
            )
        } else {
            (current[0].sin(), current[0].cos())
        };
        integral_sin += dv * sin_term;
        integral_cos += dv * cos_term;
    }
    // ∫∫ sin u dA = −∮ cos u dv；返回 (∫∫ sin, ∫∫ cos)。
    (-integral_cos, integral_sin)
}

#[derive(Clone, Copy)]
enum Integrand {
    Area,
    Volume,
}

/// 面环 → UV 多边形。
///
/// 默认走 3D 边采样 + 曲面反解；`prefer_pcurve = true`（含数值曲面的 Brep）
/// 且环内**每条** trim 都有 `curve_2d` 时，改按 pcurve 采样：数值曲面的 3D
/// 边界是圆弧，弦高采样（`brep.tolerance·50`）会把圆盘端盖面积算亏 ~1e-5，
/// 达不到质量属性的 1e-6 目标；pcurve 是构造时的解析映射，按更细的弦高采样
/// 即可。该快路只对原本必然报错的输入启用，不改变任何既有可测输入的数值。
fn measure_loop_polygon(
    brep: &Brep,
    loop_index: usize,
    projector: &mut Projector,
    prefer_pcurve: bool,
    pcurve_chord: f64,
) -> AdvResult<Vec<Uv>> {
    let loop_ = brep
        .loops
        .get(loop_index)
        .ok_or_else(|| AdvError::new("measure.loop", format!("loops[{loop_index}] 越界")))?;
    let pcurves_available = loop_.trims.iter().all(|trim_index| {
        brep.trims
            .get(*trim_index)
            .is_some_and(|trim| trim.curve_2d.is_some())
    });
    if prefer_pcurve && pcurves_available {
        if let Some(polygon) = pcurve_loop_polygon(brep, loop_index, pcurve_chord)? {
            return Ok(polygon);
        }
    }
    let mut polygon: Vec<Uv> = Vec::new();
    let mut previous_end: Option<Uv> = None;
    // 周期面同一 seam edge 在环里用两次时，两次必须落在自然域 u 的两端（与
    // `Analysis::build_face_loop` 同一口径）。锥顶这类**退化极点**把回程 seam
    // 与去程 seam 焊在同一个 3D 点上，重投影会把回程也放在 u=0，UV 多边形
    // 直接退化成面积 0（实测圆锥侧壁体积贡献丢一半）。
    let natural_u = brep
        .faces
        .iter()
        .position(|face| face.loops.contains(&loop_index))
        .and_then(|face_index| brep.face_natural_domain(face_index))
        .filter(|domain| domain.is_valid())
        .map(|domain| domain.u)
        .or_else(|| projector.domain().map(|(u, _)| u));
    let mut seam_first_u: HashMap<usize, f64> = HashMap::new();
    // 双周期曲面（整张圆环面）的 v 方向也要连续展开：否则接缝两侧的管圆
    // 都被投影到 v=0，UV 环退化成一条线、质量属性算不出体积。
    let period_v = projector.period_v();
    for trim_index in &loop_.trims {
        let trim = brep
            .trims
            .get(*trim_index)
            .ok_or_else(|| AdvError::new("measure.trim", format!("trims[{trim_index}] 越界")))?;
        let seam_first = trim.edge.and_then(|edge| seam_first_u.get(&edge).copied());
        let seam_target: Option<f64> = match (projector.period_u(), seam_first, natural_u) {
            (Some(period), Some(first_u), Some(u_range))
                if matches!(projector.surface(), Surface::Nurbs(_))
                    && (u_range[1] - u_range[0] - period).abs() <= period * 1e-6 =>
            {
                if (first_u - u_range[0]).abs() <= (u_range[1] - first_u).abs() {
                    Some(u_range[1])
                } else {
                    Some(u_range[0])
                }
            }
            _ => None,
        };
        let curve = trim
            .curve_3d
            .and_then(|index| brep.curves.get(index))
            .ok_or_else(|| {
                AdvError::new("measure.trim", format!("trim {trim_index} 没有 curve3d"))
            })?;
        let domain = curve.natural_domain().ok_or_else(|| {
            AdvError::new("measure.trim", format!("trim {trim_index} 曲线域非法"))
        })?;
        // 折线曲线直接取顶点（自适应采样折线只会给两个端点）；其它曲线按
        // 弦高采样。弦高与质量属性目标精度挂钩，不做 1e-9 级过采样。
        let mut points: Vec<Point3> = match curve {
            Curve::Polyline(polyline) => {
                let mut points = polyline.points.clone();
                if trim.reversed {
                    points.reverse();
                }
                points
            }
            _ => {
                // 弦高目标：质量属性是**积分**，折线内接多边形会让面积系统性偏小
                // （圆盘 1024 点的相对亏 6e-6，圆锥并集体积相对误差实测 1.1e-6，
                // 卡在验收 1e-6 边缘）。这里取 `tolerance*10`（≈2600 点、亏 4e-7），
                // 不放大任何判定容差，只提高测量采样密度。
                let (_params, mut points) =
                    sample_curve_directed(curve, domain, (brep.tolerance * 10.0).max(1e-7))?;
                if trim.reversed {
                    points.reverse();
                }
                points
            }
        };
        let _ = &mut points;
        let mut chain: Vec<Uv> = Vec::with_capacity(points.len());
        for (point_index, point) in points.iter().enumerate() {
            let mut uv = projector.project(*point, None)?;
            if let Some(last) = chain.last() {
                if let Some(period) = projector.period_u() {
                    uv[0] = unwrap_near(uv[0], last[0], period);
                }
                if let Some(period) = period_v {
                    uv[1] = unwrap_near(uv[1], last[1], period);
                }
            } else if let (Some(previous), Some(period)) = (previous_end, projector.period_u()) {
                uv[0] = unwrap_near(uv[0], previous[0], period);
                if point_index == 0 {
                    if let (Some(target), Some(first_u)) = (seam_target, seam_first) {
                        let around = (uv[0] - first_u).rem_euclid(period);
                        let distance = around.min(period - around);
                        if distance <= period * 0.25 {
                            uv[0] = target;
                        }
                    }
                }
            }
            if let (Some(period), Some(previous)) = (period_v, previous_end) {
                if chain.is_empty() {
                    uv[1] = unwrap_near(uv[1], previous[1], period);
                }
            }
            chain.push(uv);
        }
        if let Some(edge) = trim.edge {
            seam_first_u.entry(edge).or_insert(chain[0][0]);
        }
        // 极点（球 v=±π/2）处经度无定义：首/末采样沿用相邻点的 u（同分析阶段）。
        if let Some(period) = projector.period_u() {
            let limit = period * 0.25;
            let count = chain.len();
            if count >= 2 {
                if (chain[0][0] - chain[1][0]).abs() > limit {
                    chain[0][0] = chain[1][0];
                }
                if (chain[count - 1][0] - chain[count - 2][0]).abs() > limit {
                    chain[count - 1][0] = chain[count - 2][0];
                }
            }
        }
        if let (Some(last), Some(first)) = (polygon.last().copied(), chain.first().copied()) {
            if uv_distance(last, first) <= brep.tolerance * 10.0 {
                chain.remove(0);
            }
        }
        previous_end = chain.last().copied();
        polygon.extend(chain);
    }
    if polygon.len() >= 2 {
        let first = polygon[0];
        let last = *polygon.last().unwrap();
        if uv_distance(first, last) <= brep.tolerance * 10.0 {
            polygon.pop();
        }
    }
    // 周期 v 的环整体平移到曲面自然域内：v 的连续 unwrap 从首点出发可能把
    // 整个环带到自然域之外（例如 [0, 2π] 的矩形环被展开成 [−2π, 0]）。曲面
    // 求值对域外参数是**夹取**而非周期外推，积分值会因此偏小；按曲面 C0
    // 结点切分时也找不到对应的断线。周期平移不改变几何（被积函数以 2π 为
    // 周期），只把参数移回自然域。
    if let (Some(period), Some((_, v_domain))) = (period_v, projector.domain()) {
        if period.is_finite() && period > 0.0 {
            let minimum = polygon
                .iter()
                .map(|point| point[1])
                .fold(f64::INFINITY, f64::min);
            if minimum.is_finite() {
                // 用 rem_euclid 而不是 ceil(k)：minimum 恰好落在周期端点时，
                // 浮点除法会得到 k+1（实测 −2π → 4π 平移后又跑到域外）。
                let maximum = polygon
                    .iter()
                    .map(|point| point[1])
                    .fold(f64::NEG_INFINITY, f64::max);
                let span = maximum - minimum;
                // 整周期的环没有「域内位置」可言：把起点对齐到自然域起点。
                // 实测 minimum 恰好是 −period 时 rem_euclid 返回 ≈period，
                // 平移后环又落到 [period, 2·period] 的域外。
                let shift = if span >= period * (1.0 - 1e-9) {
                    v_domain[0] - minimum
                } else {
                    v_domain[0] + (minimum - v_domain[0]).rem_euclid(period) - minimum
                };
                if shift.is_finite() && shift != 0.0 {
                    for point in polygon.iter_mut() {
                        point[1] += shift;
                    }
                }
            }
        }
    }
    // 周期面兜底：3D 重投影的环在 u 上跨过超过 1.5 个周期，说明跨接缝的
    // 分支选错（多边形会自我缠绕，signed_area 失去几何意义）。此时改用
    // Brep 记录的精确 pcurve（构造时的 UV），不再依赖重投影猜分支。
    if pcurves_available && !polygon.is_empty() {
        if let Some(period) = projector.period_u() {
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for uv in &polygon {
                low = low.min(uv[0]);
                high = high.max(uv[0]);
            }
            if period > 0.0 && high - low > period * 1.5 {
                if let Some(pcurve) = pcurve_loop_polygon(brep, loop_index, pcurve_chord)? {
                    if pcurve.len() >= 3 {
                        return Ok(pcurve);
                    }
                }
            }
        }
    }
    Ok(polygon)
}

/// 按 Brep 记录的 2D trim（pcurve）构造面环的 UV 多边形。
///
/// pcurve 是构造时的精确 UV 映射，不受 3D 折线重投影的周期分支影响；
/// 缺 pcurve / 采样失败时返回 `None`，调用方退回 3D 重投影。
fn pcurve_loop_polygon(
    brep: &Brep,
    loop_index: usize,
    pcurve_chord: f64,
) -> AdvResult<Option<Vec<Uv>>> {
    let Some(loop_) = brep.loops.get(loop_index) else {
        return Ok(None);
    };
    let mut polygon: Vec<Uv> = Vec::new();
    for trim_index in &loop_.trims {
        let Some(trim) = brep.trims.get(*trim_index) else {
            return Ok(None);
        };
        let Some(curve_index) = trim.curve_2d else {
            return Ok(None);
        };
        let Some(curve) = brep.curves.get(curve_index) else {
            return Ok(None);
        };
        let Ok(mut chain) = geom_ops::sample_pcurve(curve, pcurve_chord) else {
            // pcurve 采样失败：退回 3D 重投影（不因兜底路径失败而整体报错）。
            return Ok(None);
        };
        // 2D pcurve 的 `reversed` 是环使用方向（ON_Brep 的 m_c2 已按环方向
        // 存储）；`trim.reversed` 只描述 3D 边方向，这里不重复使用——与
        // `geom_ops::surface_edit::trim_uv_points` 同口径。
        if curve.reversed() {
            chain.reverse();
        }
        if let (Some(last), Some(first)) = (polygon.last().copied(), chain.first().copied()) {
            if uv_distance(last, first) <= brep.tolerance * 10.0 {
                chain.remove(0);
            }
        }
        polygon.extend(chain);
    }
    if polygon.len() >= 2 {
        let first = polygon[0];
        let last = *polygon.last().unwrap();
        if uv_distance(first, last) <= brep.tolerance * 10.0 {
            polygon.pop();
        }
    }
    Ok(Some(polygon))
}

fn integrate_uv_polygon(
    projector: &mut Projector,
    polygon: &[Uv],
    integrand: Integrand,
    reference: Point3,
) -> AdvResult<f64> {
    if polygon.len() < 3 {
        return Ok(0.0);
    }
    let total = integrate_uv_polygon_recursive(projector, polygon, integrand, reference)?;
    Ok(total)
}

fn brep_reference(brep: &Brep) -> Point3 {
    let mut points: Vec<Point3> = brep.vertices.iter().map(|vertex| vertex.point).collect();
    if points.is_empty() {
        for curve in &brep.curves {
            if let (Some(start), Some(end)) = (curve.natural_start(), curve.natural_end()) {
                points.push(start);
                points.push(end);
            }
        }
    }
    Box3::from_points(&points)
        .map(Box3::center)
        .unwrap_or(Point3::ORIGIN)
}

/* ───────────────────────── shell 分组 ───────────────────────── */

fn connected_shells(brep: &Brep, all_closed: bool) -> Vec<Shell> {
    let mut parent: Vec<usize> = (0..brep.faces.len()).collect();
    let mut edge_first: HashMap<usize, usize> = HashMap::new();
    for (face_index, face) in brep.faces.iter().enumerate() {
        for loop_index in &face.loops {
            let Some(loop_) = brep.loops.get(*loop_index) else {
                continue;
            };
            for trim_index in &loop_.trims {
                let Some(trim) = brep.trims.get(*trim_index) else {
                    continue;
                };
                let Some(edge) = trim.edge else {
                    continue;
                };
                match edge_first.get(&edge) {
                    Some(other) => union_find(&mut parent, *other, face_index),
                    None => {
                        edge_first.insert(edge, face_index);
                    }
                }
            }
        }
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for face in 0..brep.faces.len() {
        let root = find_root(&mut parent, face);
        groups.entry(root).or_default().push(face);
    }
    let mut shells: Vec<Shell> = groups
        .into_values()
        .map(|faces| Shell {
            faces,
            closed: all_closed,
        })
        .collect();
    shells.sort_by_key(|shell| shell.faces.first().copied().unwrap_or(usize::MAX));
    shells
}

fn find_root(parent: &mut [usize], mut index: usize) -> usize {
    while parent[index] != index {
        parent[index] = parent[parent[index]];
        index = parent[index];
    }
    index
}

fn union_find(parent: &mut [usize], first: usize, second: usize) {
    let root_first = find_root(parent, first);
    let root_second = find_root(parent, second);
    if root_first != root_second {
        parent[root_second] = root_first;
    }
}

/* ───────────── 测试入口（结构回归用；不进入公共 API） ───────────── */

/// `PolygonIndex::contains` 的测试入口（按 `tolerance` 建桶）。
#[cfg(test)]
pub(crate) fn polygon_index_contains_for_test(
    polygon: &[Uv],
    point: Uv,
    tolerance: f64,
) -> Option<bool> {
    PolygonIndex::new(polygon, tolerance.max(1e-12)).contains(point, tolerance)
}

/// `PolygonIndex::inside_or_boundary` 的测试入口。
#[cfg(test)]
pub(crate) fn polygon_index_inside_for_test(polygon: &[Uv], point: Uv) -> bool {
    PolygonIndex::new(polygon, 1e-12).inside_or_boundary(point)
}

/// `segment_closest` 的测试入口（对拍旧折线求交实现用）。
#[cfg(test)]
pub(crate) fn segment_closest_for_test(
    a0: Point3,
    a1: Point3,
    b0: Point3,
    b1: Point3,
) -> (f64, f64, Point3, f64) {
    segment_closest(a0, a1, b0, b1)
}

/// `refine_cut_uv_with_budget` 的测试入口（验证预算耗尽时早退并返回显式错误）。
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn refine_cut_uv_with_budget_for_test(
    first_surface: &Surface,
    second_surface: &Surface,
    points: &mut Vec<Point3>,
    uv_first: &mut Vec<Uv>,
    uv_second: &mut Vec<Uv>,
    uv_target: f64,
    chord_target: f64,
    projection_residual: f64,
    call_budget: usize,
) -> AdvResult<()> {
    refine_cut_uv_with_budget(
        first_surface,
        second_surface,
        points,
        uv_first,
        uv_second,
        uv_target,
        chord_target,
        projection_residual,
        call_budget,
    )
}
