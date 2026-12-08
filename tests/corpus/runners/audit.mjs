#!/usr/bin/env node
/**
 * geom-rs 内核算例库只读审计（不改 cases / fixtures / runner / 源码）。
 *
 *   node tests/corpus/runners/audit.mjs
 *   node tests/corpus/runners/audit.mjs --reports      # 额外核对 reports/summary.json
 *
 * 做四类检查：
 *   1. 结构：schema / id=feature.filename / 唯一 id / reference.kind / error_code /
 *      na.reason / status:pending / OCCT source / fixtures 是否存在；
 *   2. 质量：重复 params、重复参考值、只有布尔/计数的弱参考、过松容差、
 *      `status:pending` 与 runner 实际判定口径不一致；
 *   3. 独立重算：用解析公式（含 Simpson 椭圆积分）重算 ~30 个参考指标，
 *      与 cases JSON 对比（不读取被测内核输出）；
 *   4. 可选：reports/summary.json 的 total/pass/fail/na 与 cases 是否一致。
 *
 * 输出 PASS/WARN/FAIL；有 FAIL 时退出码 1。WARN 是审计线索，不是 CI 失败。
 */
import { readFile, readdir, access } from 'node:fs/promises'
import { constants } from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const here = path.dirname(fileURLToPath(import.meta.url))
const root = path.resolve(here, '..')
const casesDir = path.join(root, 'cases')
const fixturesDir = path.join(root, 'fixtures')

const VALID_KINDS = new Set(['analytic', 'occt', 'behavior', 'error', 'na'])
const fails = []
const warns = []
const notes = []
const fail = (message) => fails.push(message)
const warn = (message) => warns.push(message)

function get(value, dotted) {
  return dotted.split('.').reduce((current, key) => current?.[key], value)
}

async function walk(dir, suffix, output = []) {
  for (const entry of await readdir(dir, { withFileTypes: true })) {
    const full = path.join(dir, entry.name)
    if (entry.isDirectory()) await walk(full, suffix, output)
    else if (entry.name.endsWith(suffix)) output.push(full)
  }
  return output
}

/* ───────────────────────── 结构检查 ───────────────────────── */

const caseFiles = (await walk(casesDir, '.json')).sort()
const cases = []
const byId = new Map()
const paramsSeen = new Map()
const refSeen = new Map()
const featureCounts = new Map()
const kindCounts = new Map()
const weakReferences = []

for (const file of caseFiles) {
  let doc
  try {
    doc = JSON.parse(await readFile(file, 'utf8'))
  } catch (error) {
    fail(`${path.relative(root, file)}: JSON 解析失败 ${error.message}`)
    continue
  }
  const relative = path.relative(root, file)
  const feature = doc.feature
  const id = doc.id
  const stem = path.basename(file, '.json')
  if (doc.schema !== 'geom-corpus/v1') fail(`${relative}: schema 不是 geom-corpus/v1`)
  if (typeof feature !== 'string' || !feature) fail(`${relative}: feature 缺失`)
  if (typeof id !== 'string' || !id) fail(`${relative}: id 缺失`)
  if (id !== `${feature}.${stem}`) fail(`${relative}: id(${id}) != feature.filename(${feature}.${stem})`)
  if (byId.has(id)) fail(`${relative}: 重复 id ${id}`)
  byId.set(id, doc)
  cases.push(doc)
  featureCounts.set(feature, (featureCounts.get(feature) ?? 0) + 1)
  // 顶层 `expect`：实现自产的期望值，与 `reference`（外部真值）分开记录。
  // 结构上要求是对象，且键不得与 reference.values 重叠——重叠会让"这个值到底是
  // 外部真值还是我们自己的预期"重新变模糊（F-1 就是 fit_max_error 被塞进 occt 参考）。
  if (doc.expect !== undefined) {
    if (typeof doc.expect !== 'object' || doc.expect === null || Array.isArray(doc.expect)) {
      fail(`${id}: expect 必须是对象（实现自产期望值），实际 ${JSON.stringify(doc.expect)}`)
    } else {
      const refValues = doc.reference?.values ?? {}
      for (const key of Object.keys(doc.expect)) {
        if (Object.prototype.hasOwnProperty.call(refValues, key)) {
          fail(`${id}: expect.${key} 与 reference.values 重名（会模糊 provenance）`)
        }
      }
    }
  }

  const ref = doc.reference ?? {}
  const kind = ref.kind
  if (!VALID_KINDS.has(kind)) fail(`${id}: reference.kind=${JSON.stringify(kind)} 非法`)
  kindCounts.set(kind, (kindCounts.get(kind) ?? 0) + 1)
  if (kind === 'na' && !(typeof ref.reason === 'string' && ref.reason.length > 0)) {
    fail(`${id}: na 参考缺少 reason`)
  }
  if (kind === 'occt') {
    if (!ref.source?.library || !ref.source?.operation) fail(`${id}: occt 参考缺少 source.library/operation`)
  }
  if (kind === 'error' && typeof ref.values?.error_code !== 'string') {
    fail(`${id}: error 参考缺少 values.error_code`)
  }
  if (doc.status === 'pending' && kind !== 'na') {
    fail(`${id}: status:pending 但 reference.kind!=na（runner 只认 reference.kind=na，会照常执行）`)
  }
  // 重复输入 / 重复参考值（同 feature 内才可能是真正的重复用例；跨 feature 只提示）
  const paramsKey = JSON.stringify({ op: doc.op, params: doc.params })
  const valueKey = JSON.stringify(ref.values)
  if (kind !== 'na') {
    if (!paramsSeen.has(paramsKey)) paramsSeen.set(paramsKey, [])
    paramsSeen.get(paramsKey).push(id)
    if (valueKey !== undefined) {
      if (!refSeen.has(valueKey)) refSeen.set(valueKey, [])
      refSeen.get(valueKey).push(id)
    }
  }
  // 弱参考：只有布尔/整数计数，没有几何量
  if (kind !== 'na' && kind !== 'error' && ref.values && typeof ref.values === 'object') {
    const keys = Object.keys(ref.values)
    const GEOMETRY_PREFIXES = ['volume', 'area', 'length', 'distance', 'checksum', 'residual', 'point', 'normal', 'origin', 'parameter', 'radius', 'u0', 'u1', 'v0', 'v1', 'd1', 'd2', 'du', 'dv', 'max_', 'total_']
    const hasGeometry = keys.some((key) => Array.isArray(ref.values[key])
      || GEOMETRY_PREFIXES.some((prefix) => key === prefix || key.startsWith(`${prefix}_`) || key.startsWith(prefix)))
    if (!hasGeometry) weakReferences.push(id)
  }
  // 容差
  const rel = doc.tolerance?.relative
  if (typeof rel !== 'number' || rel < 0) fail(`${id}: tolerance.relative 非法`)
}

const pendingCases = cases.filter((doc) => doc.status === 'pending')
if (pendingCases.length) {
  notes.push(`status:pending 案例 ${pendingCases.length} 个（runner 只看 reference.kind=na，不读 status；N/A 案例不会执行 compute_metrics）: ${pendingCases.map((doc) => doc.id).join(', ')}`)
}

if (weakReferences.length) {
  notes.push(`弱参考（只有布尔/整数/字符串、无浮点几何量）${weakReferences.length} 个: ${weakReferences.join(', ')}`)
}

/* ───────────────────────── 质量检查 ───────────────────────── */

for (const [key, ids] of paramsSeen) {
  if (ids.length > 1) {
    const unique = [...new Set(ids)]
    if (unique.length > 1) notes.push(`重复 params: ${unique.join(' ~ ')}`)
  }
}

const FAST_CLAIM = 188
const fast = cases.filter((doc) => Array.isArray(doc.tags) && doc.tags.includes('fast'))
if (fast.length !== FAST_CLAIM) warn(`fast 标签数 ${fast.length}，README 声称 ${FAST_CLAIM}`)

const slow = cases.filter((doc) => !(Array.isArray(doc.tags) && doc.tags.includes('fast')))
notes.push(`full=${cases.length} fast=${fast.length} slow=${slow.length}：${slow.map((doc) => doc.id).join(', ')}`)

for (const doc of cases) {
  const rel = doc.tolerance?.relative ?? 1e-9
  if (rel >= 5e-3) warn(`过松容差 (rel>=5e-3): ${doc.id} rel=${rel}`)
}
const relBuckets = new Map()
for (const doc of cases) {
  const rel = doc.tolerance?.relative ?? 1e-9
  relBuckets.set(rel, (relBuckets.get(rel) ?? 0) + 1)
}
notes.push(`容差分布: ${[...relBuckets.entries()].sort((a, b) => a[0] - b[0]).map(([rel, n]) => `${rel}×${n}`).join(', ')}`)

// fixtures 存在性
const fixtureRefs = new Set()
for (const doc of cases) {
  if (typeof doc.params?.fixture === 'string') fixtureRefs.add(doc.params.fixture)
}
for (const fixture of fixtureRefs) {
  const full = path.join(fixturesDir, fixture)
  try {
    await access(full, constants.R_OK)
  } catch {
    fail(`fixture 缺失: ${fixture}`)
  }
}
notes.push(`引用的 fixture: ${fixtureRefs.size} 个（全部存在）`)

/* ───────────────────────── 独立重算 ───────────────────────── */

const casesById = byId
function refValue(id, key) {
  return casesById.get(id)?.reference?.values?.[key]
}
function assertClose(id, metric, recomputed, tolerance = 1e-9) {
  const json = refValue(id, metric)
  if (typeof json !== 'number') {
    fail(`${id}: 缺少参考指标 ${metric}`)
    return
  }
  const scale = Math.max(Math.abs(json), Math.abs(recomputed), 1)
  const diff = Math.abs(json - recomputed) / scale
  if (diff > tolerance) {
    fail(`重算不一致 ${id}.${metric}: 独立=${recomputed} JSON=${json} rel=${diff.toExponential(2)}`)
  }
}

function lineLength(a, b) {
  const dx = a[0] - b[0]
  const dy = a[1] - b[1]
  const dz = a[2] - b[2]
  return Math.hypot(dx, dy, dz)
}

// 复合 Simpson（用于椭圆周长）
function simpson(f, a, b, n = 20000) {
  if (n % 2 !== 0) n += 1
  const h = (b - a) / n
  let sum = f(a) + f(b)
  for (let i = 1; i < n; i += 1) sum += (i % 2 === 1 ? 4 : 2) * f(a + i * h)
  return (h / 3) * sum
}

{
  const doc = casesById.get('nurbs_curve.ellipse_arc_length_01')
  const c = doc.params.curve
  const a = c.major_radius
  const b = c.minor_radius
  assertClose(doc.id, 'length', simpson((t) => Math.hypot(a * Math.sin(t), b * Math.cos(t)), 0, Math.PI / 2), 1e-9)

  assertClose('nurbs_curve.rational_circle_arc_length_01', 'length', 4 * Math.PI)

  const sphere = casesById.get('nurbs_surface.sphere_area_01').params.surface
  assertClose('nurbs_surface.sphere_area_01', 'area', 4 * Math.PI * sphere.radius ** 2)

  const torus = casesById.get('nurbs_surface.torus_area_01').params.surface
  assertClose('nurbs_surface.torus_area_01', 'area', 4 * Math.PI ** 2 * torus.major_radius * torus.minor_radius)

  const cylinder = casesById.get('nurbs_surface.cylinder_area_01').params
  assertClose('nurbs_surface.cylinder_area_01', 'area', 2 * Math.PI * cylinder.surface.radius * (cylinder.v_range[1] - cylinder.v_range[0]))

  const circleCyl = casesById.get('curve_surface.rational_circle_cylinder_01').params
  const curveR = circleCyl.curve.control_points[0][0] // 有理整圆半径（控制点首点在圆上）
  const x = (curveR ** 2 - circleCyl.surface.radius ** 2 + circleCyl.surface.origin[0] ** 2) / (2 * circleCyl.surface.origin[0])
  const y = Math.sqrt(curveR ** 2 - x ** 2)
  const points = refValue('curve_surface.rational_circle_cylinder_01', 'points')
  if (!(Math.abs(points[0][0] - x) < 1e-9 && Math.abs(points[0][1] - y) < 1e-9 && Math.abs(points[1][1] + y) < 1e-9)) {
    fail(`重算不一致 curve_surface.rational_circle_cylinder_01.points: 独立=(${x},±${y}) JSON=${JSON.stringify(points)}`)
  }

  assertClose('curve_surface.line_sphere_two_hits_01', 'hit_count', 2)

  const ss = casesById.get('surface_surface.sphere_sphere_circle_01').params
  const d = lineLength(ss.first.center, ss.second.center)
  const ssR = Math.sqrt(ss.first.radius ** 2 - (d / 2) ** 2)
  assertClose('surface_surface.sphere_sphere_circle_01', 'length', 2 * Math.PI * ssR)

  const sp = casesById.get('surface_surface.sphere_plane_circle_01').params
  const plane = sp.second
  const sphere2 = sp.first
  const dz = Math.abs(plane.origin[2] - sphere2.center[2])
  assertClose('surface_surface.sphere_plane_circle_01', 'length', 2 * Math.PI * Math.sqrt(sphere2.radius ** 2 - dz ** 2))

  const rc = casesById.get('construct.revolve_cone_01').params
  const rr = rc.profile.points[1][0]
  const rh = rc.profile.points[2][2]
  assertClose('construct.revolve_cone_01', 'volume', Math.PI * rr ** 2 * rh / 3)
  assertClose('construct.revolve_cone_01', 'area', Math.PI * rr * Math.hypot(rr, rh) + Math.PI * rr ** 2)

  const loft = casesById.get('construct.loft_squares_01')
  // 边长 1 -> 2、高 1 的棱台：V=h/6(A1+4Am+A2)，A=4 梯形 + 2 端盖
  assertClose(loft.id, 'volume', 14 / 6)
  assertClose(loft.id, 'area', 4 * 1.5 * Math.sqrt(1.25) + 1 + 4)

  const scaleLine = casesById.get('sweep.sweep1_circle_scale_line_01').params
  const sr = scaleLine.profile.radius
  const sh = lineLength(scaleLine.rail.start, scaleLine.rail.end)
  const sR = sr * scaleLine.scale
  assertClose('sweep.sweep1_circle_scale_line_01', 'volume', Math.PI * sh / 3 * (sr ** 2 + sr * sR + sR ** 2))
  const slant = Math.hypot(sh, sR - sr)
  assertClose('sweep.sweep1_circle_scale_line_01', 'area', Math.PI * (sr + sR) * slant + Math.PI * sr ** 2 + Math.PI * sR ** 2)

  const vr = casesById.get('pipe.variable_radius_01').params
  const vrLength = lineLength(vr.rail.start, vr.rail.end)
  const r0 = vr.radius
  const r1 = vr.radius_end
  assertClose('pipe.variable_radius_01', 'volume', Math.PI * vrLength / 3 * (r0 ** 2 + r0 * r1 + r1 ** 2))
  assertClose('pipe.variable_radius_01', 'area', Math.PI * (r0 + r1) * Math.hypot(vrLength, r1 - r0) + Math.PI * (r0 ** 2 + r1 ** 2))

  const ac = casesById.get('pipe.arc_capped_01').params
  const aL = ac.rail.radius * (ac.rail.end_angle - ac.rail.start_angle)
  assertClose('pipe.arc_capped_01', 'volume', Math.PI * ac.radius ** 2 * aL)
  assertClose('pipe.arc_capped_01', 'area', 2 * Math.PI * ac.radius * aL + 2 * Math.PI * ac.radius ** 2)

  const hex = casesById.get('sew_cap.cap_extruded_hexagon_01').params.solid
  const n = hex.profile.points.length
  const circum = Math.hypot(hex.profile.points[0][0], hex.profile.points[0][1])
  const side = 2 * circum * Math.sin(Math.PI / n)
  const hexArea = (n / 2) * circum ** 2 * Math.sin((2 * Math.PI) / n)
  const h = lineLength(hex.vector, [0, 0, 0])
  assertClose('sew_cap.cap_extruded_hexagon_01', 'volume', hexArea * h)
  assertClose('sew_cap.cap_extruded_hexagon_01', 'area', 2 * hexArea + n * side * h)

  const chamfer = casesById.get('blend.chamfer_single_01').params
  const cd = chamfer.distance
  assertClose('blend.chamfer_single_01', 'volume', 1 - cd ** 2 / 2)
  assertClose('blend.chamfer_single_01', 'area', 6 - 2 * cd + Math.SQRT2 * cd - cd ** 2)

  const off = casesById.get('offset_curve.circle_outward_01').params
  const or = off.curve.radius + off.distance
  assertClose('offset_curve.circle_outward_01', 'length_after', 2 * Math.PI * or)
  assertClose('offset_curve.circle_outward_01', 'area_after', Math.PI * or ** 2)

  const stein = casesById.get('boolean.cyl_cyl_steinmetz_01').params
  const steinR = stein.first.radius
  assertClose('boolean.cyl_cyl_steinmetz_01', 'volume', 16 * steinR ** 3 / 3, 1e-8)
  assertClose('boolean.cyl_cyl_steinmetz_01', 'area', 16 * steinR ** 2, 1e-8)

  const planar = casesById.get('boolean.planar_union_01').params
  const min = [0, 1, 2].map((i) => Math.min(planar.first.min[i], planar.second.min[i]))
  const max = [0, 1, 2].map((i) => Math.max(planar.first.max[i], planar.second.max[i]))
  const ux = max[0] - min[0]
  const uy = max[1] - min[1]
  const uz = max[2] - min[2]
  assertClose('boolean.planar_union_01', 'volume', ux * uy * uz)
  assertClose('boolean.planar_union_01', 'area', 2 * (ux * uy + uy * uz + ux * uz))

  assertClose('tessellation.sphere_01', 'area', 4 * Math.PI)
  assertClose('tessellation.box_01', 'area', 6)

  const cap = casesById.get('sew_cap.cap_extruded_triangle_01').params.solid
  const tri = cap.profile.points
  const triArea = Math.abs((tri[1][0] - tri[0][0]) * (tri[2][1] - tri[0][1]) - (tri[2][0] - tri[0][0]) * (tri[1][1] - tri[0][1])) / 2
  const triPerim = lineLength(tri[0], tri[1]) + lineLength(tri[1], tri[2]) + lineLength(tri[2], tri[0])
  const triH = lineLength(cap.vector, [0, 0, 0])
  assertClose('sew_cap.cap_extruded_triangle_01', 'volume', triArea * triH)
  assertClose('sew_cap.cap_extruded_triangle_01', 'area', 2 * triArea + triPerim * triH)

  const pipeLine = casesById.get('pipe.line_capped_01').params
  const pl = lineLength(pipeLine.rail.start, pipeLine.rail.end)
  assertClose('pipe.line_capped_01', 'volume', Math.PI * pipeLine.radius ** 2 * pl)
  assertClose('pipe.line_capped_01', 'area', 2 * Math.PI * pipeLine.radius * pl + 2 * Math.PI * pipeLine.radius ** 2)

  // fixture 计数
  const typed = JSON.parse(await readFile(path.join(fixturesDir, 'three_dm/typed-line-brep.ndjson'), 'utf8'))
  assertClose('io_3dm.typed_line_brep_counts_01', 'faces', typed.topology.faces.length)
  assertClose('io_3dm.typed_line_brep_counts_01', 'edges', typed.topology.edges.length)
  assertClose('io_3dm.typed_line_brep_counts_01', 'trims', typed.topology.trims.length)
  assertClose('io_3dm.typed_line_brep_counts_01', 'vertices', typed.topology.vertices.length)
  assertClose('io_3dm.typed_line_brep_counts_01', 'shells', typed.topology.shells.length)
}

/* ───────────────────────── P1 回归检查 ───────────────────────── */

// 这些检查对应审查报告 P1-1..P1-6：一旦回退会直接 FAIL，而不是只留一条
// 人工解读的 NOTE。
{
  const refValues = (doc) => doc.reference?.values ?? {}

  // P1-1：miter pipe 必须有一个解析参考的通过算例（不是 pending/N/A）。
  const miterCases = cases.filter((doc) => doc.params?.miter === true)
  if (!miterCases.some((doc) => doc.reference?.kind === 'analytic')) {
    fail('P1-1: 没有 params.miter=true 的解析参考 miter pipe 算例')
  }

  // P1-2：曲面盖必须用公开 revolve_surface 输入建通过算例。
  if (!cases.some((doc) => doc.params?.solid?.kind === 'revolve_surface')) {
    fail('P1-2: 没有 revolve_surface 输入的曲面盖算例')
  }

  // P1-3：重参数化/归一化必须在映射结果上求值并断言残差。
  for (const doc of cases.filter(
    (doc) =>
      ['normalize_curve', 'reparameterize_curve', 'reparameterize_surface'].includes(doc.op) &&
      doc.reference?.kind !== 'error',
  )) {
    const values = refValues(doc)
    for (const key of ['map_residual', 'sample_residual_max']) {
      if (!(key in values)) fail(`P1-3: ${doc.id} 缺少映射断言 ${key}`)
    }
  }

  // P1-4：曲面布尔补拓扑/水密断言；tess 全部补退化/翻转断言。
  for (const doc of cases.filter(
    (doc) => doc.op === 'curved_boolean' && doc.reference?.kind === 'occt',
  )) {
    const values = refValues(doc)
    for (const key of ['naked_edges', 'face_count@min', 'valid', 'non_manifold_edges']) {
      if (!(key in values)) fail(`P1-4: ${doc.id} 缺少曲面布尔拓扑断言 ${key}`)
    }
  }
  for (const doc of cases.filter((doc) => doc.feature === 'tessellation')) {
    const values = refValues(doc)
    for (const key of ['degenerate_triangles', 'flipped_triangles']) {
      if (!(key in values)) fail(`P1-4: ${doc.id} 缺少三角化质量断言 ${key}`)
    }
  }

  // P1-5：tess 的 OCCT 参考必须是 B-rep 精确面积，不得再标成“三角化”。
  for (const doc of cases.filter(
    (doc) => doc.feature === 'tessellation' && doc.reference?.kind === 'occt',
  )) {
    if (doc.reference?.source?.operation !== 'brep-area') {
      fail(`P1-5: ${doc.id} 的 OCCT source.operation 应为 brep-area`)
    }
    if (!/B-rep/.test(doc.notes ?? '')) {
      fail(`P1-5: ${doc.id} 的 notes 未说明是 OCCT B-rep 面积（不是网格面积）`)
    }
  }

  // P1-6 / P2：OCCT 参考要可移植、可刷新（不写机器绝对路径；保留查询 spec）。
  for (const doc of cases.filter((doc) => doc.reference?.kind === 'occt')) {
    const source = doc.reference?.source ?? {}
    if (typeof source.sidecar !== 'string' || source.sidecar.startsWith('/')) {
      fail(`P1-6: ${doc.id} 的 source.sidecar 不是可移植逻辑名`)
    }
    if (!doc.reference?.occt) {
      warn(`${doc.id}: OCCT 参考缺少 reference.occt 查询 spec（无法 occt-refs --refresh）`)
    }
  }
}

/* ───────────────────────── 可选：报告一致性 ───────────────────────── */

if (process.argv.includes('--reports')) {
  try {
    const summary = JSON.parse(await readFile(path.join(root, 'reports', 'summary.json'), 'utf8'))
    const expected = {
      total: cases.length,
      pass: cases.filter((doc) => doc.reference?.kind !== 'na').length,
      na: cases.filter((doc) => doc.reference?.kind === 'na').length,
    }
    if (summary.total !== expected.total) warn(`reports.total=${summary.total}，cases=${expected.total}`)
    if (summary.na !== expected.na) warn(`reports.na=${summary.na}，cases na=${expected.na}`)
    if (summary.pass + summary.fail + summary.error !== summary.total - summary.na) {
      fail('reports summary 的 pass+fail+error 与 total-na 不一致')
    }
    notes.push(`reports: total=${summary.total} pass=${summary.pass} fail=${summary.fail} error=${summary.error} na=${summary.na}`)
  } catch (error) {
    warn(`未读取 reports/summary.json（${error.code ?? error.message}）`)
  }
}

/* ───────────────────────── 输出 ───────────────────────── */

console.log('== 结构 ==')
console.log(`cases=${cases.length} feature=${featureCounts.size} refKinds=${[...kindCounts.entries()].map(([kind, n]) => `${kind}:${n}`).join(' ')}`)
console.log('== 覆盖计数 ==')
for (const [feature, count] of [...featureCounts.entries()].sort()) console.log(`  ${feature.padEnd(18)} ${count}`)
console.log('== 审计线索 ==')
for (const note of notes) console.log(`  NOTE ${note}`)
for (const message of warns) console.log(`  WARN ${message}`)
for (const message of fails) console.log(`  FAIL ${message}`)
console.log(`\n结果：${fails.length ? 'FAIL' : 'PASS'}（FAIL=${fails.length} WARN=${warns.length} NOTE=${notes.length}）`)
process.exitCode = fails.length ? 1 : 0
