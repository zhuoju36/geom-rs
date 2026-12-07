#!/usr/bin/env node
/**
 * 用 OCCT（bio `NativeOcctSidecar`）为算例预计算参考值并写回 cases JSON。
 *
 * 默认只处理 `reference.kind === "pending-occt"` 的算例；`--refresh` 时也
 * 重算已入库的 `kind === "occt"` 参考（保留 `reference.occt` 查询 spec）：
 *   - `reference.occt.op === "mass"`：bodyCreate → bodyQuery(mass)；
 *   - `reference.occt.op ∈ {union,intersection,difference}`：
 *     bodyCreate×2 → bodyBoolean → bodyQuery(mass)。
 * 写回后 reference 变为：
 *   { "kind": "occt", "values": {"volume": …, "area": …}, "source": {…} }
 *
 * 用法：
 *   node tests/corpus/runners/gen-occt-references.mjs [--only <substr>] [--refresh]
 *
 * 环境变量（与 tests/bench 同口径）：
 *   BIO_OCCT_SIDECAR_BIN  默认 /tmp/bio-occt-sidecar-build/bio-occt-sidecar
 *   BIO_OCCT_CLIENT       默认 ../bio/packages/bio-occt-native/src/index.ts
 *
 * 不联网；参考值算一次后随算例入库，runner 运行时不依赖 OCCT。
 * `gen_cases.py` 会保留已有 kind=="occt" 参考，因此没有 sidecar 的开发机
 * 重跑 `gen` 不会丢掉 OCCT 值。
 *
 * 覆盖范围：布尔（box/cylinder/sphere，含任意轴圆柱、NURBS 输出拟合）、
 * 三角化（OCCT B-rep 精确面积 brep-area，不是网格面积）。sidecar 没有
 * 方向投影 / 非平面 cap / miter pipe API；这三类已由解析参考覆盖，不再
 * 使用 pending。
 */
import { access, readFile, writeFile } from 'node:fs/promises'
import { constants } from 'node:fs'
import path from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'

const here = path.dirname(fileURLToPath(import.meta.url))
const corpusRoot = path.resolve(here, '..')
const casesRoot = path.join(corpusRoot, 'cases')
const geomRoot = path.resolve(corpusRoot, '..', '..')
const automationRoot = path.resolve(geomRoot, '..')

const sidecarBin =
  process.env.BIO_OCCT_SIDECAR_BIN ?? '/tmp/bio-occt-sidecar-build/bio-occt-sidecar'
const occtClientPath =
  process.env.BIO_OCCT_CLIENT ??
  path.join(automationRoot, 'bio/packages/bio-occt-native/src/index.ts')

const onlyIndex = process.argv.indexOf('--only')
const only = onlyIndex >= 0 ? process.argv[onlyIndex + 1] : null
const refresh = process.argv.includes('--refresh')

async function walk(directory, output = []) {
  const { readdir } = await import('node:fs/promises')
  for (const entry of await readdir(directory, { withFileTypes: true })) {
    const full = path.join(directory, entry.name)
    if (entry.isDirectory()) await walk(full, output)
    else if (entry.name.endsWith('.json')) output.push(full)
  }
  return output
}

function normalize(vector) {
  const length = Math.hypot(...vector)
  if (!(length > 0) || !Number.isFinite(length)) throw new Error(`退化方向 ${vector}`)
  return vector.map((value) => value / length)
}

function cross(a, b) {
  return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// 把沿 +Z 的圆柱旋转到 spec.axis 指定的方向（原点为旋转中心）。
async function rotateCylinderToAxis(client, sessionId, body, origin, axis) {
  const target = normalize(axis)
  const z = [0, 0, 1]
  const dot = Math.max(-1, Math.min(1, target[2]))
  if (dot > 1 - 1e-12) return body
  const rotationAxis = cross(z, target)
  const rotationLength = Math.hypot(...rotationAxis)
  if (rotationLength <= 1e-12) {
    // 反向：绕 +X 转 180°。
    return client.transformBody(sessionId, {
      bodyId: body.bodyId,
      rotate: { axis: [1, 0, 0], angle: Math.PI, center: origin },
    })
  }
  return client.transformBody(sessionId, {
    bodyId: body.bodyId,
    rotate: {
      axis: rotationAxis.map((value) => value / rotationLength),
      angle: Math.acos(dot),
      center: origin,
    },
  })
}

async function createSolid(client, sessionId, spec) {
  if (spec.kind === 'box') {
    const size = spec.max.map((value, index) => value - spec.min[index])
    return client.createBody(sessionId, { kind: 'box', size, position: spec.min })
  }
  if (spec.kind === 'cylinder') {
    const base = await client.createBody(sessionId, {
      kind: 'cylinder',
      size: [spec.radius, spec.height],
      position: spec.origin,
    })
    if (spec.axis === 'z') return base
    if (spec.axis === 'x') {
      return client.transformBody(sessionId, {
        bodyId: base.bodyId,
        rotate: { axis: [0, 1, 0], angle: Math.PI / 2, center: spec.origin },
      })
    }
    if (Array.isArray(spec.axis)) {
      return rotateCylinderToAxis(client, sessionId, base, spec.origin, spec.axis)
    }
    throw new Error(`不支持的圆柱轴 ${spec.axis}`)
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

async function main() {
  await access(sidecarBin, constants.X_OK).catch(() => {
    throw new Error(`sidecar 不可执行：${sidecarBin}（用 BIO_OCCT_SIDECAR_BIN 覆盖）`)
  })
  const { NativeOcctSidecar } = await import(pathToFileURL(occtClientPath).href)
  const client = new NativeOcctSidecar({ binPath: sidecarBin })
  const handshake = await client.start()
  const sessionId = await client.createSession()
  const files = await walk(casesRoot)
  const updated = []
  const skipped = []
  try {
    for (const file of files) {
      const payload = JSON.parse(await readFile(file, 'utf8'))
      // 默认只填 pending-occt（首次生成）；--refresh 时也重算已入库的 occt
      // 参考（reference.occt 保留查询 spec，gen 合并时不会丢）。
      const refreshable =
        refresh &&
        payload.reference?.kind === 'occt' &&
        payload.reference?.occt
      if (payload.reference?.kind !== 'pending-occt' && !refreshable) continue
      if (only && !payload.id.includes(only)) {
        skipped.push(payload.id)
        continue
      }
      const spec = payload.reference.occt
      let mass
      try {
        if (spec.op === 'mass') {
          const body = await createSolid(client, sessionId, spec.a)
          mass = await client.queryBody(sessionId, body.bodyId, { kind: 'mass' })
          await client.disposeBody(sessionId, body.bodyId).catch(() => {})
        } else {
          const op = { union: 'union', intersection: 'common', difference: 'cut' }[spec.op]
          if (!op) throw new Error(`未知布尔 op ${spec.op}`)
          const first = await createSolid(client, sessionId, spec.a)
          const second = await createSolid(client, sessionId, spec.b)
          const result = await client.booleanBody(sessionId, op, first.bodyId, second.bodyId)
          mass = await client.queryBody(sessionId, result.bodyId, { kind: 'mass' })
          for (const body of [first, second, result]) {
            await client.disposeBody(sessionId, body.bodyId).catch(() => {})
          }
        }
      } catch (error) {
        console.error(`FAIL ${payload.id}: ${error?.code ?? ''} ${error?.message ?? error}`)
        process.exitCode = 1
        continue
      }
      const fields = spec.fields ?? ['volume', 'area']
      // 保留 occt_case(..., extra_values=...) 的额外断言指标；它们不是
      // OCCT mass 查询结果，但需要和体积/面积一起入库。
      // --refresh 时从已有 values 出发（volume/area 等会被重新查询覆盖），
      // 避免丢掉 non-volume/area 的拓扑断言。
      const baseValues =
        payload.reference?.kind === 'occt'
          ? (payload.reference.values ?? {})
          : (payload.reference.extra_values ?? {})
      const values = { ...baseValues }
      for (const field of fields) values[field] = mass.mass[field]
      payload.reference = {
        kind: 'occt',
        values,
        // 保留查询 spec，支持后续 --refresh 重算。
        occt: spec,
        source: {
          library: 'OCCT',
          version: handshake.occtVersion,
          // 只记录逻辑名，不写机器特定绝对路径（P2 元数据可移植性）。
          sidecar: 'bio-occt-sidecar',
          operation: spec.operation ?? spec.op,
          query: 'mass',
          queriedBy: 'tests/corpus/runners/gen-occt-references.mjs',
        },
      }
      await writeFile(file, `${JSON.stringify(payload, null, 1)}\n`)
      updated.push({ id: payload.id, volume: mass.mass.volume, area: mass.mass.area })
      console.log(
        `OCCT ${payload.id}: ${JSON.stringify(values)}`,
      )
    }
  } finally {
    await client.close().catch(() => {})
  }
  console.log(`\n更新 ${updated.length} 个 OCCT 参考算例（跳过 ${skipped.length}）。`)
  if (updated.length === 0 && skipped.length === 0) {
    console.log('没有 pending-occt 算例（可能已全部填充）。')
  }
}

main().catch((error) => {
  console.error(error)
  process.exit(2)
})
