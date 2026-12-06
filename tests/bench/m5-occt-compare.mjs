#!/usr/bin/env node
/**
 * M5 OCCT 对拍（geom-rs ↔ bio OCCT sidecar）。
 *
 * 用法（release、先跑 geom 侧）：
 *
 *   cargo test -p geom-adv --release -- --ignored --nocapture m5_occt_compare_geom_side
 *   node tests/bench/m5-occt-compare.mjs
 *
 * 说明：
 * - OCCT 侧用 bio 的 `NativeOcctSidecar`（bodyCreate → bodyBoolean → bodyQuery）；
 * - geom 侧数据由 `m5-occt-compare-tests.rs` 写入 `m5-occt-geom.json`；
 * - 两侧共用 `m5-occt-cases.json` 的尺寸，体积/面积单位为模型单位；
 * - OCCT 口径是 B-rep 精确积分（BRepGProp，bodyQuery.kind=mass），不是网格化；
 * - 体积相对误差 < 1e-4 记为 PASS；面积只做参考（同样输出相对误差）。
 *
 * 可复现：不联网；sidecar 路径用 BIO_OCCT_SIDECAR_BIN 覆盖。
 */

import { access, readFile, writeFile } from 'node:fs/promises'
import { constants } from 'node:fs'
import os from 'node:os'
import path from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'

const here = path.dirname(fileURLToPath(import.meta.url))
const geomRoot = path.resolve(here, '../..')
const automationRoot = path.resolve(geomRoot, '..')
// 与 M4.5 一致：直接 import bio 的 TS 源码（Node 24 类型剥离），
// 避免依赖 dist 是否已构建；可用 BIO_OCCT_CLIENT 覆盖。
const occtClientPath =
  process.env.BIO_OCCT_CLIENT ??
  path.join(automationRoot, 'bio/packages/bio-occt-native/src/index.ts')
const sidecarBin =
  process.env.BIO_OCCT_SIDECAR_BIN ??
  '/tmp/bio-occt-sidecar-build/bio-occt-sidecar'
const volumeTolerance = 1e-4

async function main() {
  await access(sidecarBin, constants.X_OK).catch(() => {
    throw new Error(`sidecar 不可执行：${sidecarBin}（用 BIO_OCCT_SIDECAR_BIN 覆盖）`)
  })
  const { NativeOcctSidecar } = await import(pathToFileURL(occtClientPath).href)

  const cases = JSON.parse(
    await readFile(path.join(here, 'm5-occt-cases.json'), 'utf8'),
  ).cases
  let geomRecords = []
  const geomPath = path.join(here, 'm5-occt-geom.json')
  try {
    geomRecords = JSON.parse(await readFile(geomPath, 'utf8')).cases ?? []
  } catch {
    throw new Error(`缺少 geom 侧结果 ${geomPath}；先运行 m5_occt_compare_geom_side`)
  }
  const geomById = new Map(geomRecords.map((record) => [record.id, record]))

  const client = new NativeOcctSidecar({ binPath: sidecarBin })
  const handshake = await client.start()
  const sessionId = await client.createSession()
  const na = [
    {
      capability: 'pipe / sweep / shell',
      reason:
        '该 sidecar（OCCT 7.9.1 最小构建）握手能力表没有 pipe/sweep/shell 方法；' +
        'body 核心只有 create/boolean/transform/tessellate/query/import/export。无可对拍 API，N/A。',
    },
    {
      capability: 'brepFillet（变半径/定半径圆角）',
      reason:
        '该 sidecar 没有 `brepFillet` 方法；有 filletBox（自建盒）与 filletBrepEdges/blendBrepEdges' +
        '（输入 BREP 文本字节），但 geom-rs 没有 BREP 文本读取器，无法把 geom-rs 圆角实体送进 OCCT ' +
        '做同一实体对拍；仅能比较各自解析值，不构成真实对拍。N/A。',
    },
    {
      capability: 'S-S 曲线长度/拓扑',
      reason:
        'sidecar 没有曲面-曲面求交 API（没有 S-S 方法，只有 blendBrepSurfaces 建过渡面），' +
        '曲线长度/闭环/分支拓扑无外部参照。N/A。',
    },
  ]

  // 未解决的对拍问题；M5.1 修复后为空（历史问题记在 resolved_findings）。
  const findings = []
  const resolvedFindings = [
    {
      id: 'sphere-slice-seam-phase',
      status: 'resolved',
      fixed_in: 'docs/m5.1-curved-boolean.md §7',
      summary:
        '修复前 corner 球/盒几何在 sphere_slices_brep phase=0.0/0.27 时三个 op 都显式 ' +
        'boolean.curved-non-manifold，phase=0.4 还会水密但静默少一个球冠。根因是交线折线' +
        '弦高大于事件求交容差、事件顶点未正规化。',
      verification:
        '本表新增 corner phase=0.0/0.27/0.4 三组 op，27/27 PASS；回归测试 ' +
        'boolean_curved_tests::sphere_slice_boolean_is_phase_independent（5 个相位 × 3 op）。',
    },
    {
      id: 'perpendicular-cylinder-union-difference',
      status: 'resolved',
      fixed_in: 'docs/m5.1-curved-boolean.md §7',
      summary:
        '修复前垂直轴交圆柱（Steinmetz）的 union/difference 显式 boolean.curved-non-manifold。',
      verification:
        '本表新增 r=0.4/0.5 的 union/difference，27/27 PASS；回归测试 ' +
        'perpendicular_cylinders_union_intersection_difference_match_steinmetz。',
    },
  ]

  const results = []
  try {
    for (const testCase of cases) {
      const record = { id: testCase.id, category: testCase.category, op: testCase.op }
      let bodyA = null
      let bodyB = null
      let output = null
      try {
        bodyA = await createSolid(client, sessionId, testCase.a)
        bodyB = await createSolid(client, sessionId, testCase.b)
        const op = { union: 'union', intersection: 'common', difference: 'cut' }[
          testCase.op
        ]
        if (!op) throw new Error(`未知 op ${testCase.op}`)

        // 预热 1 次 + 5 次计时取中位；只计 bodyBoolean，不计 bodyQuery。
        const times = []
        for (let index = 0; index < 6; index += 1) {
          const started = performance.now()
          const info = await client.booleanBody(sessionId, op, bodyA.bodyId, bodyB.bodyId)
          const elapsed = performance.now() - started
          if (index === 0) {
            await client.disposeBody(sessionId, info.bodyId)
          } else {
            times.push(elapsed)
            output = info
          }
        }
        const mass = await client.queryBody(sessionId, output.bodyId, { kind: 'mass' })
        const valid = await client.queryBody(sessionId, output.bodyId, { kind: 'valid' })
        record.occt = {
          status: 'ok',
          volume: mass.mass.volume,
          area: mass.mass.area,
          ms: median(times),
          valid: valid.valid,
          faces: output.faceCount,
        }
      } catch (error) {
        record.occt = {
          status: 'error',
          code: error?.code ?? 'occt-error',
          message: String(error?.message ?? error),
        }
      } finally {
        for (const body of [bodyA, bodyB, output]) {
          if (body?.bodyId) {
            await client.disposeBody(sessionId, body.bodyId).catch(() => {})
          }
        }
      }

      const geom = geomById.get(testCase.id)
      if (!geom) {
        record.status = 'MISSING-GEOM'
      } else if (geom.status !== 'ok') {
        record.geom = geom
        record.status = 'GEOM-ERROR'
      } else if (record.occt.status !== 'ok') {
        record.geom = geom
        record.status = 'OCCT-ERROR'
      } else {
        record.geom = geom
        const relVolume =
          Math.abs(geom.volume - record.occt.volume) /
          Math.max(Math.abs(record.occt.volume), 1e-12)
        const relArea =
          Math.abs(geom.area - record.occt.area) /
          Math.max(Math.abs(record.occt.area), 1e-12)
        record.rel_volume = relVolume
        record.rel_area = relArea
        record.status = relVolume < volumeTolerance ? 'PASS' : 'FAIL'
        if (!record.occt.valid) record.status = 'OCCT-INVALID'
      }
      results.push(record)
    }
  } finally {
    await client.close().catch(() => {})
  }

  const passed = results.filter((record) => record.status === 'PASS').length
  const failed = results.filter((record) => record.status === 'FAIL').length
  const errors = results.filter(
    (record) =>
      record.status !== 'PASS' && record.status !== 'FAIL',
  ).length

  const table = formatTable(results)
  console.log(table)
  console.log(
    `\n体积相对误差 < ${volumeTolerance}：PASS ${passed} / FAIL ${failed} / 错误 ${errors}`,
  )
  for (const item of na) console.log(`N/A ${item.capability}: ${item.reason}`)

  const payload = {
    suite: 'm5-occt-compare',
    generated_at: new Date().toISOString(),
    machine: `${os.platform()} ${os.arch()} ${os.cpus()[0]?.model ?? ''}`.trim(),
    node: process.version,
    occt_version: handshake.occtVersion,
    sidecar_bin: sidecarBin,
    volume_tolerance: volumeTolerance,
    summary: { total: results.length, pass: passed, fail: failed, errors },
    cases: results,
    na,
    findings,
    resolved_findings: resolvedFindings,
  }
  await writeFile(
    path.join(here, 'm5-occt-results.json'),
    `${JSON.stringify(payload, null, 2)}\n`,
  )
  await writeFile(path.join(here, 'm5-occt-table.md'), `${table}\n`)
  console.log(`\n结果写入 ${path.join(here, 'm5-occt-results.json')}`)

  if (failed > 0 || errors > 0) process.exitCode = 1
}

async function createSolid(client, sessionId, spec) {
  if (spec.kind === 'box') {
    const size = spec.max.map((value, index) => value - spec.min[index])
    return client.createBody(sessionId, {
      kind: 'box',
      size,
      position: spec.min,
    })
  }
  if (spec.kind === 'cylinder') {
    const base = await client.createBody(sessionId, {
      kind: 'cylinder',
      size: [spec.radius, spec.height],
      position: spec.origin,
    })
    if (spec.axisVector) {
      // 任意轴：把 +Z 旋到 axisVector（基底中心保持 spec.origin）。
      const b = spec.axisVector
      const len = Math.hypot(b[0], b[1], b[2])
      if (!(len > 0)) throw new Error('cylinder.axisVector 非零')
      const dir = b.map((value) => value / len)
      const dot = Math.max(-1, Math.min(1, dir[2]))
      const angle = Math.acos(dot)
      if (angle <= 1e-12) return base
      let axis
      if (Math.abs(dot + 1) <= 1e-12) {
        axis = [1, 0, 0]
      } else {
        // 旋转轴取 +Z × dir，保证 R(axis, angle)·Z = dir（取反会旋到镜像方向）。
        const cross = [-dir[1], dir[0], 0]
        const norm = Math.hypot(cross[0], cross[1], cross[2])
        axis = cross.map((value) => value / norm)
      }
      return client.transformBody(sessionId, {
        bodyId: base.bodyId,
        rotate: { axis, angle, center: spec.origin },
      })
    }
    if (spec.axis === 'z') return base
    if (spec.axis === 'x') {
      // +Z 轴绕基底中心转 +90°（绕 Y）→ +X 轴。
      return client.transformBody(sessionId, {
        bodyId: base.bodyId,
        rotate: { axis: [0, 1, 0], angle: Math.PI / 2, center: spec.origin },
      })
    }
    throw new Error(`不支持的圆柱轴 ${spec.axis}`)
  }
  if (spec.kind === 'sphere-pole') {
    // 几何与 sphere 相同；极点表示只是 geom-rs 的输入口径。
    return client.createBody(sessionId, {
      kind: 'sphere',
      size: [spec.radius],
      position: spec.center ?? [0, 0, 0],
    })
  }
  if (spec.kind === 'sphere') {
    return client.createBody(sessionId, {
      kind: 'sphere',
      size: [spec.radius],
      position: spec.center,
    })
  }
  throw new Error(`不支持的实体 ${spec.kind}`)
}

function median(values) {
  const sorted = [...values].sort((a, b) => a - b)
  if (sorted.length === 0) return 0
  const middle = Math.floor(sorted.length / 2)
  return sorted.length % 2 === 1
    ? sorted[middle]
    : 0.5 * (sorted[middle - 1] + sorted[middle])
}

function formatNumber(value, digits = 6) {
  if (value === undefined || value === null) return '—'
  return Number(value).toFixed(digits)
}

function formatPercent(value) {
  if (value === undefined || value === null) return '—'
  if (value === 0) return '0'
  return value.toExponential(2)
}

function formatTable(results) {
  const lines = [
    '| case | geom V | OCCT V | ΔV/V | geom A | OCCT A | ΔA/A | geom ms | OCCT ms | status |',
    '|---|---:|---:|---:|---:|---:|---:|---:|---:|---|',
  ]
  for (const record of results) {
    const geom = record.geom ?? {}
    const occt = record.occt ?? {}
    lines.push(
      `| ${record.id} | ${formatNumber(geom.volume)} | ${formatNumber(occt.volume)} | ` +
        `${formatPercent(record.rel_volume)} | ${formatNumber(geom.area)} | ` +
        `${formatNumber(occt.area)} | ${formatPercent(record.rel_area)} | ` +
        `${formatNumber(geom.ms, 2)} | ${formatNumber(occt.ms, 2)} | ${record.status} |`,
    )
  }
  return lines.join('\n')
}

main().catch((error) => {
  console.error(error)
  process.exitCode = 1
})
