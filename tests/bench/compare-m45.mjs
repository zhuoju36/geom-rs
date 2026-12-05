#!/usr/bin/env node
// M4.5：geom-rs vs OCCT 同输入差分基准（可重复脚本）。
//
// 编排两侧：
//   1) geom 侧：`cargo run --release -p geom-adv --example m45_bench` 输出 JSON
//      （若设置 GEOM_JSON 则直接读现成文件，跳过编译）；
//   2) OCCT 侧：`NativeOcctSidecar`（bio 包的 TS 客户端）驱动原生 sidecar，
//      createBody / booleanBody / queryBody / exportBody / filletBrepEdges；
//   3) 合并 → tests/bench/results-{boolean,construct,fillet,m45}.json，并在
//      stdout 打印 Markdown 表（报告里的表就是这些行）。
//
// 计时口径（两侧同机、release、warm-up 后 10 次中位）：
//   geom 侧只计算子本身（见 examples/m45_bench.rs 的说明）；
//   OCCT 侧是 sidecar RPC 墙钟，含 NDJSON 编解码 + GProp 质量属性（
//   createBody/booleanBody 的响应总带质量属性）+ 进程间往返。报告里写明这条
//   差异，不做"看起来对等"的粉饰。
//
// 用法：
//   node tests/bench/compare-m45.mjs
//   GEOM_JSON=/tmp/geom-m45.json BIO_OCCT_BIN=/path/to/bio-occt-sidecar \
//     node tests/bench/compare-m45.mjs
import { execFileSync } from 'node:child_process'
import { writeFileSync, readFileSync, mkdirSync } from 'node:fs'
import { hostname, cpus, platform, release, arch } from 'node:os'
import { dirname, join, resolve } from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'

const scriptDir = dirname(fileURLToPath(import.meta.url))
const repo = resolve(scriptDir, '../..')
const occtClientPath =
  process.env.BIO_OCCT_CLIENT ?? resolve(repo, '../bio/packages/bio-occt-native/src/index.ts')
const occtBin = process.env.BIO_OCCT_BIN ?? '/tmp/bio-occt-sidecar-build/bio-occt-sidecar'
const geomJsonPath = process.env.GEOM_JSON ?? ''
const REPS = Number(process.env.BENCH_REPS ?? 10)
const WARMUP = Number(process.env.BENCH_WARMUP ?? 3)
const CARGO = process.env.CARGO ?? join(process.env.HOME ?? '', '.cargo/bin/cargo')

/* ───────────────────────── 通用 ───────────────────────── */

function median(samples) {
  const sorted = [...samples].sort((a, b) => a - b)
  const count = sorted.length
  if (count === 0) return null
  return count % 2 === 1 ? sorted[(count - 1) / 2] : (sorted[count / 2 - 1] + sorted[count / 2]) / 2
}

function relDiff(actual, expected) {
  if (typeof actual !== 'number' || typeof expected !== 'number') return null
  if (!Number.isFinite(actual) || !Number.isFinite(expected)) return null
  if (expected === 0) return actual === 0 ? 0 : null
  return Math.abs(actual - expected) / Math.abs(expected)
}

function numberOrNull(value) {
  return typeof value === 'number' && Number.isFinite(value) ? value : null
}

function errorText(error) {
  if (error === null || error === undefined) return null
  return {
    code: typeof error.code === 'string' ? error.code : 'unknown',
    message: typeof error.message === 'string' ? error.message : String(error),
  }
}

function rel(path) {
  return path.startsWith(repo + '/') ? path.slice(repo.length + 1) : path
}

/* ───────────────────────── geom 侧 ───────────────────────── */

function loadGeom() {
  if (geomJsonPath !== '') {
    return { json: JSON.parse(readFileSync(geomJsonPath, 'utf8')), ms: null, source: geomJsonPath }
  }
  const start = Date.now()
  const stdout = execFileSync(
    CARGO,
    ['run', '--release', '--example', 'm45_bench', '-p', 'geom-adv', '--quiet'],
    { cwd: repo, encoding: 'utf8', stdio: ['ignore', 'pipe', 'inherit'], maxBuffer: 1 << 26 },
  )
  const ms = Date.now() - start
  return { json: JSON.parse(stdout), ms, source: 'cargo run --release -p geom-adv --example m45_bench' }
}

/* ───────────────────────── OCCT 侧 ───────────────────────── */

// 与 examples/m45_bench.rs 里的 occt 描述一一对应（Rust 是唯一事实来源）。
async function buildShape(session, descriptor) {
  const created = []
  try {
    if (descriptor.type === 'box') {
      const info = await occt.createBody(session, {
        kind: 'box',
        size: descriptor.size,
        position: descriptor.position ?? [0, 0, 0],
      })
      created.push(info.bodyId)
      return { bodyId: info.bodyId, created, faceCount: info.faceCount }
    }
    if (descriptor.type === 'l_prism') {
      // OCCT 侧没有 L 形棱柱基本体：用两个 box 的并集合成（构造开销不计入对比）。
      const ids = []
      for (const [position, size] of descriptor.boxes) {
        const info = await occt.createBody(session, { kind: 'box', size, position })
        ids.push(info.bodyId)
      }
      const fused = await occt.booleanBody(session, 'union', ids[0], ids[1])
      for (const id of ids) await occt.disposeBody(session, id)
      created.push(fused.bodyId)
      return { bodyId: fused.bodyId, created, faceCount: fused.faceCount, composedByFuse: true }
    }
    if (descriptor.type === 'sphere' || descriptor.type === 'cylinder' || descriptor.type === 'cone') {
      const info = await occt.createBody(session, {
        kind: descriptor.type,
        size: descriptor.size,
        position: descriptor.position ?? [0, 0, 0],
      })
      created.push(info.bodyId)
      return { bodyId: info.bodyId, created, faceCount: info.faceCount }
    }
    throw new Error(`未知的 OCCT 形状描述：${JSON.stringify(descriptor)}`)
  } catch (error) {
    for (const id of created) {
      try {
        await occt.disposeBody(session, id)
      } catch {
        /* 清理失败不掩盖主错误 */
      }
    }
    throw error
  }
}

/**
 * 计时 N 次（warm-up 后取中位）。`fn` 返回 `{ bodyId }` 或 `{ shapeId }`；
 * 每次调用后清理句柄（清理不计入计时），避免撞上 session 的 256 形状上限。
 */
async function timeCalls(session, fn, dispose) {
  const samples = []
  let first = null
  let firstError = null
  let firstMs = null
  for (let index = 0; index < WARMUP + REPS; index += 1) {
    const start = process.hrtime.bigint()
    let result = null
    let error = null
    try {
      result = await fn()
    } catch (caught) {
      error = caught
    }
    const ms = Number(process.hrtime.bigint() - start) / 1e6
    if (index === 0) {
      first = result
      firstMs = ms
      if (error !== null) firstError = errorText(error)
    }
    if (index >= WARMUP) samples.push(ms)
    // 第 1 次结果留给调用方：它要先 query mass/valid 再回收（回收后句柄就失效）。
    if (result !== null && index > 0) {
      const handle = result.bodyId ?? result.shapeId
      if (typeof handle === 'string' && dispose) {
        try {
          await dispose(handle)
        } catch {
          /* 句柄回收失败只影响会话容量，不影响本次测量 */
        }
      }
    }
  }
  return { first, firstError, firstMs, samples, median: median(samples) }
}

let occt = null
let session = null

async function occtBooleanRow(aId, bId, op) {
  const dispose = (bodyId) => occt.disposeBody(session, bodyId)
  const { first, firstError, samples, median: medianMs } = await timeCalls(
    session,
    () => occt.booleanBody(session, op, aId, bId),
    dispose,
  )
  const samplesOut = samples
  if (first === null) {
    return {
      ok: false,
      error: firstError ?? { code: 'unknown', message: '未产生结果' },
      ms: medianMs,
      msSamples: samplesOut,
      shellCount: null,
      nakedEdges: null,
      edgeCount: null,
      vertexCount: null,
    }
  }
  // 优先用 bodyQuery 的 B-rep 质量属性（与 sidecar 返回的内联 mass 同一实现，
  // 但仍显式查一次，保证"报告里的数字来自 query"这条口径成立）。
  const mass = await occt.queryBody(session, first.bodyId, { kind: 'mass' })
  const validity = await occt.queryBody(session, first.bodyId, { kind: 'valid' })
  await dispose(first.bodyId)
  return {
    ok: true,
    volume: numberOrNull(mass.mass.volume),
    area: numberOrNull(mass.mass.area),
    faceCount: first.faceCount,
    valid: validity.valid === true,
    // sidecar 没有把壳数/裸边数/边数/顶点数导出到协议里：不猜，显式 null。
    shellCount: null,
    nakedEdges: null,
    edgeCount: null,
    vertexCount: null,
    ms: medianMs,
    msSamples: samplesOut,
  }
}

async function occtCreateRow(descriptor) {
  const dispose = (bodyId) => occt.disposeBody(session, bodyId)
  const { first, firstError, samples, median: medianMs } = await timeCalls(
    session,
    () =>
      occt.createBody(session, {
        kind: descriptor.type,
        size: descriptor.size,
        position: descriptor.position ?? [0, 0, 0],
      }),
    dispose,
  )
  if (first === null) {
    return { ok: false, error: firstError ?? { code: 'unknown', message: '未产生结果' }, ms: medianMs, msSamples: samples }
  }
  const validity = await occt.queryBody(session, first.bodyId, { kind: 'valid' })
  const mass = await occt.queryBody(session, first.bodyId, { kind: 'mass' })
  await dispose(first.bodyId)
  return {
    ok: true,
    volume: numberOrNull(mass.mass.volume),
    area: numberOrNull(mass.mass.area),
    faceCount: first.faceCount,
    valid: validity.valid === true,
    shellCount: null,
    nakedEdges: null,
    ms: medianMs,
    msSamples: samples,
  }
}

async function occtFilletRow(radius) {
  // 输入与 geom 侧同一个单位盒 [0,1]³：createBody → exportBody('brep')。
  const box = await occt.createBody(session, { kind: 'box', size: [1, 1, 1], position: [0, 0, 0] })
  const exported = await occt.exportBody(session, box.bodyId, 'brep')
  await occt.disposeBody(session, box.bodyId)
  const spec = {
    bytes: exported.bytes,
    radius,
    // 与 geom 侧 find_edge((1,1,0) → (1,1,1)) 同一条棱：三点选择器跨内核稳定。
    edgeSelectors: [{ points: [[1, 1, 0], [1, 1, 0.5], [1, 1, 1]], tolerance: 1e-6 }],
  }
  const dispose = (shapeId) => occt.disposeShape(session, shapeId)
  const { first, firstError, samples, median: medianMs } = await timeCalls(
    session,
    () => occt.filletBrepEdges(session, spec),
    dispose,
  )
  if (first === null) {
    return {
      ok: false,
      error: firstError ?? { code: 'unknown', message: '未产生结果' },
      ms: medianMs,
      msSamples: samples,
      caveat: '计时含结果三角化 + 拓扑快照（filletBrepEdges 的响应固定包含它们）',
    }
  }
  // 拆开"响应里固定包含的三角化"：把结果 BREP 重新导入并单独计时 tessellateBody。
  let tessellationMs = null
  try {
    const imported = await occt.importBody(session, 'brep', first.bytes)
    const tess = await timeCalls(
      session,
      () => occt.tessellateBody(session, imported.bodyId),
      () => Promise.resolve(false),
    )
    tessellationMs = tess.median
    await occt.disposeBody(session, imported.bodyId)
  } catch (error) {
    tessellationMs = null
  }
  const out = {
    ok: true,
    tessellationMs,
    tessellationCaveat:
      '把 filletBrepEdges 的结果 BREP 重新导入后单独计时 tessellateBody（默认弦高 0.01）得到的参照，不是响应内三角化的精确拆分',
    volume: numberOrNull(first.volume),
    area: numberOrNull(first.area),
    faceCount: first.faceCount,
    edgeCount: first.edgeCount,
    vertexCount: first.vertexCount,
    solid: first.solid === true,
    valid: first.valid === true,
    selectedEdgeCount: first.selectedEdgeCount,
    radius: first.radius,
    ms: medianMs,
    msSamples: samples,
    caveat: '计时含结果三角化 + 拓扑快照（filletBrepEdges 的响应固定包含它们）',
  }
  await dispose(first.shapeId)
  return out
}

/* ───────────────────────── 合并 ───────────────────────── */

function mergeBoolean(geomCases, occtResults) {
  return geomCases.map((geomCase) => {
    const occtByOp = occtResults[geomCase.id] ?? {}
    return {
      id: geomCase.id,
      label: geomCase.label,
      note: geomCase.note,
      inputs: geomCase.inputs,
      ops: geomCase.ops.map((geomOp) => {
        const occtOp = occtByOp[geomOp.op] ?? null
        const geomVolume = geomOp.ok ? geomOp.volume : null
        const geomArea = geomOp.ok ? geomOp.area : null
        return {
          op: geomOp.op,
          analytic: { volume: geomOp.analyticVolume, area: geomOp.analyticArea },
          geom: {
            ok: geomOp.ok,
            empty: geomOp.empty ?? null,
            volume: geomVolume,
            area: geomArea,
            faceCount: geomOp.faceCount ?? null,
            edgeCount: geomOp.edgeCount ?? null,
            vertexCount: geomOp.vertexCount ?? null,
            shellCount: geomOp.shellCount ?? null,
            nakedEdges: geomOp.nakedEdges ?? null,
            valid: geomOp.valid ?? null,
            warnings: geomOp.warnings ?? [],
            error: geomOp.error ?? null,
            ms: geomOp.ms,
            msSamples: geomOp.msSamples,
          },
          occt: occtOp,
          cross: {
            volumeRelDiff: relDiff(occtOp?.volume, geomVolume),
            areaRelDiff: relDiff(occtOp?.area, geomArea),
            geomVolumeRelErrVsAnalytic: relDiff(geomVolume, geomOp.analyticVolume),
            occtVolumeRelErrVsAnalytic: relDiff(occtOp?.volume, geomOp.analyticVolume),
            speedup: geomOp.ms > 0 && occtOp?.ms ? occtOp.ms / geomOp.ms : null,
          },
        }
      }),
    }
  })
}

function mergeConstruct(geomRows, occtRows) {
  return geomRows.map((geomRow) => {
    const occtRow = occtRows[geomRow.id] ?? null
    return {
      id: geomRow.id,
      label: geomRow.label,
      note: geomRow.note,
      occtSpec: geomRow.occt,
      analytic: { volume: geomRow.analyticVolume, area: geomRow.analyticArea },
      geom: {
        ok: geomRow.ok,
        volume: geomRow.volume ?? null,
        area: geomRow.area ?? null,
        massApi: geomRow.massApi ?? null,
        faceCount: geomRow.faceCount ?? null,
        edgeCount: geomRow.edgeCount ?? null,
        vertexCount: geomRow.vertexCount ?? null,
        surfaceCount: geomRow.surfaceCount ?? null,
        shellCount: geomRow.shellCount ?? null,
        nakedEdges: geomRow.nakedEdges ?? null,
        valid: geomRow.valid ?? null,
        error: geomRow.error ?? null,
        ms: geomRow.ms,
        msWithMass: geomRow.msWithMass ?? null,
        msSamples: geomRow.msSamples,
        msWithMassSamples: geomRow.msWithMassSamples ?? null,
        surfaceOnly: geomRow.surfaceOnly ?? null,
      },
      occt: occtRow,
      cross: {
        volumeRelDiff: relDiff(occtRow?.volume, geomRow.volume),
        areaRelDiff: relDiff(occtRow?.area, geomRow.area),
        geomVolumeRelErrVsAnalytic: relDiff(geomRow.volume, geomRow.analyticVolume),
        geomAreaRelErrVsAnalytic: relDiff(geomRow.area, geomRow.analyticArea),
        occtVolumeRelErrVsAnalytic: relDiff(occtRow?.volume, geomRow.analyticVolume),
        occtAreaRelErrVsAnalytic: relDiff(occtRow?.area, geomRow.analyticArea),
        // 对等口径：geom「构造+测质量」vs OCCT createBody（响应自带质量属性）。
        speedupWithMass: geomRow.msWithMass > 0 && occtRow?.ms ? occtRow.ms / geomRow.msWithMass : null,
      },
    }
  })
}

/* ───────────────────────── Markdown ───────────────────────── */

function fixed(value, digits = 6) {
  if (typeof value !== 'number' || !Number.isFinite(value)) return '—'
  if (value === 0) return '0'
  const magnitude = Math.abs(value)
  if (magnitude >= 1e-3 && magnitude < 1e6) return value.toFixed(digits)
  return value.toExponential(3)
}

function ratio(value) {
  if (typeof value !== 'number' || !Number.isFinite(value)) return '—'
  return value.toExponential(2)
}

function ms(value) {
  if (typeof value !== 'number' || !Number.isFinite(value)) return 'N/A'
  return value >= 10 ? value.toFixed(1) : value >= 1 ? value.toFixed(2) : value.toFixed(3)
}

function printBooleanTables(cases) {
  console.log('\n### 布尔：体积 / 面积（解析值为准）\n')
  console.log(
    '| 用例 | 运算 | geom V | OCCT V | ΔV 相对 | 解析 V | geom A | OCCT A | ΔA 相对 | 解析 A |',
  )
  console.log('|---|---|---|---|---|---|---|---|---|---|')
  for (const c of cases) {
    for (const op of c.ops) {
      const g = op.geom
      const o = op.occt
      console.log(
        `| ${c.id} | ${op.op} | ${g.ok ? fixed(g.volume) : '失败'} | ${o?.ok ? fixed(o.volume) : '失败'} | ${ratio(op.cross.volumeRelDiff)} | ${fixed(op.analytic.volume)} | ${g.ok ? fixed(g.area) : '—'} | ${o?.ok ? fixed(o.area) : '—'} | ${ratio(op.cross.areaRelDiff)} | ${fixed(op.analytic.area)} |`,
      )
    }
  }
  console.log('\n### 布尔：拓扑 / 有效性 / 耗时（ms，10 次中位）\n')
  console.log(
    '| 用例 | 运算 | geom 面 | OCCT 面 | geom 壳 | geom 裸边 | geom valid | OCCT valid | geom ms | OCCT ms | OCCT/geom | 备注 |',
  )
  console.log('|---|---|---|---|---|---|---|---|---|---|---|---|')
  for (const c of cases) {
    for (const op of c.ops) {
      const g = op.geom
      const o = op.occt
      const note = g.ok ? (g.empty ? 'geom 空结果' : '') : `geom 报错 ${g.error?.code ?? ''}`
      const occtNote = o?.ok ? '' : `OCCT ${o?.error?.code ?? '失败'}`
      console.log(
        `| ${c.id} | ${op.op} | ${g.faceCount ?? '—'} | ${o?.faceCount ?? '—'} | ${g.shellCount ?? '—'} | ${g.nakedEdges ?? '—'} | ${g.valid === null ? '—' : g.valid} | ${o?.valid ?? '—'} | ${ms(g.ms)} | ${ms(o?.ms)} | ${ratio(op.cross.speedup)} | ${[note, occtNote].filter(Boolean).join('；') || '—'} |`,
      )
    }
  }
}

function printConstructTable(rows) {
  console.log('\n### 构造：体积 / 面积 / 耗时\n')
  console.log(
    '| 用例 | geom V | OCCT V | ΔV 相对 | 解析 V | geom A | OCCT A | ΔA 相对 | 解析 A | geom 面 | OCCT 面 | geom ms | geom+测质量 ms | OCCT ms | 备注 |',
  )
  console.log('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
  for (const row of rows) {
    const g = row.geom
    const o = row.occt
    const note = g.ok ? '' : `geom 不支持：${g.error?.code ?? ''}`
    console.log(
      `| ${row.id} | ${fixed(g.volume)} | ${fixed(o?.volume)} | ${ratio(row.cross.volumeRelDiff)} | ${fixed(row.analytic.volume)} | ${fixed(g.area)} | ${fixed(o?.area)} | ${ratio(row.cross.areaRelDiff)} | ${fixed(row.analytic.area)} | ${g.faceCount ?? '—'} | ${o?.faceCount ?? '—'} | ${ms(g.ms)} | ${ms(g.msWithMass)} | ${ms(o?.ms)} | ${note || '—'} |`,
    )
  }
}

function printFilletTable(blend) {
  console.log('\n### 圆角 / 倒角 / 抽壳\n')
  console.log('| 算子 | geom V | OCCT V | ΔV 相对 | 解析 V | geom A | OCCT A | ΔA 相对 | 解析 A | geom ms | OCCT ms | 备注 |')
  console.log('|---|---|---|---|---|---|---|---|---|---|---|---|')
  for (const key of ['fillet', 'chamfer', 'shell']) {
    const g = blend.geom?.[key]
    const o = blend.occt?.[key]
    if (!g) continue
    const note = g.ok ? '' : `geom 失败 ${g.error?.code ?? ''}`
    const occtNote =
      o === null || o === undefined
        ? 'OCCT 无绑定 API（未差分）'
        : o.available === false
          ? 'OCCT 无绑定 API（未差分）'
          : o.ok
            ? ''
            : `OCCT ${o.error?.code ?? '失败'}`
    console.log(
      `| ${key} | ${fixed(g.volume)} | ${fixed(o?.volume)} | ${ratio(relDiff(o?.volume, g.volume))} | ${fixed(g.analyticVolume)} | ${fixed(g.area)} | ${fixed(o?.area)} | ${ratio(relDiff(o?.area, g.area))} | ${fixed(g.analyticArea)} | ${ms(g.ms)} | ${ms(o?.ms)} | ${[note, occtNote].filter(Boolean).join('；') || '—'} |`,
    )
  }
}

/* ───────────────────────── main ───────────────────────── */

async function main() {
  const geom = loadGeom()
  const { NativeOcctSidecar } = await import(pathToFileURL(occtClientPath).href)
  occt = new NativeOcctSidecar({ binPath: occtBin, timeoutMs: 120_000, startupTimeoutMs: 20_000 })
  const handshake = await occt.start()
  session = await occt.createSession()

  // RPC 基础开销：只做一次最轻的 status，用作「OCCT 计时里有多少是往返」的参照。
  const rpcSamples = []
  for (let index = 0; index < WARMUP + REPS; index += 1) {
    const start = process.hrtime.bigint()
    await occt.status()
    const ms = Number(process.hrtime.bigint() - start) / 1e6
    if (index >= WARMUP) rpcSamples.push(ms)
  }
  const rpcBaseline = { method: 'status', medianMs: median(rpcSamples), msSamples: rpcSamples }

  const capabilities = handshake.capabilities
  const meta = {
    generatedAt: new Date().toISOString(),
    machine: {
      hostname: hostname(),
      platform: `${platform()}-${arch()}`,
      release: release(),
      cpu: cpus()[0]?.model ?? 'unknown',
      cores: cpus().length,
    },
    node: process.version,
    reps: REPS,
    warmup: WARMUP,
    geom: {
      source: geom.source,
      wallMs: geom.ms,
      meta: geom.json.meta,
    },
    occt: {
      bin: occtBin,
      client: occtClientPath,
      version: handshake.occtVersion,
      build: handshake.build,
      protocolVersion: handshake.protocolVersion,
      capabilities,
    },
    rpcBaseline,
    occtOpMapping: { union: 'union', intersection: 'common', difference: 'cut' },
    timingNotes: [
      'geom：Rust 进程内只计算子本身（examples/m45_bench.rs）',
      'OCCT：sidecar RPC 墙钟，含 NDJSON 编解码、进程往返，且 createBody/booleanBody 的响应总带 GProp 质量属性',
      'OCCT 计时里含 RPC 基础开销，见 meta.rpcBaseline（最轻的 status 调用的中位）',
      'OCCT 圆角：filletBrepEdges 响应固定包含结果三角化 + 拓扑快照，计时含这部分',
      '两侧同机、release、warm-up 3 次后 10 次中位',
    ],
  }

  /* 布尔 */
  const occtBoolean = {}
  const operandInfo = {}
  for (const geomCase of geom.json.boolean) {
    const a = await buildShape(session, geomCase.inputs.a)
    const b = await buildShape(session, geomCase.inputs.b)
    operandInfo[geomCase.id] = {
      a: { faceCount: a.faceCount, composedByFuse: a.composedByFuse === true },
      b: { faceCount: b.faceCount, composedByFuse: b.composedByFuse === true },
    }
    occtBoolean[geomCase.id] = {}
    for (const geomOp of geomCase.ops) {
      const occtOp = { union: 'union', intersection: 'common', difference: 'cut' }[geomOp.op]
      occtBoolean[geomCase.id][geomOp.op] = await occtBooleanRow(a.bodyId, b.bodyId, occtOp)
    }
    await occt.disposeBody(session, a.bodyId)
    await occt.disposeBody(session, b.bodyId)
  }
  const booleanCases = mergeBoolean(geom.json.boolean, occtBoolean)

  /* 构造 */
  const occtConstruct = {}
  for (const geomRow of geom.json.construct) {
    occtConstruct[geomRow.id] = await occtCreateRow(geomRow.occt)
  }
  const constructRows = mergeConstruct(geom.json.construct, occtConstruct)

  /* 圆角 / 倒角 / 抽壳 */
  const fillet = await occtFilletRow(geom.json.blend.fillet.parameter)
  const capsReason = (name, extra) =>
    `OCCT 侧无绑定 API：sidecar 握手能力表与 NATIVE_SIDECAR_METHODS 都没有 ${name}` +
    `${extra ? `（${extra}）` : ''}，按约定不做近似替代、不伪造数字`
  const blend = {
    input: geom.json.blend.input,
    edgeIndex: geom.json.blend.edgeIndex,
    edgeEndpoints: geom.json.blend.edgeEndpoints,
    geom: {
      fillet: geom.json.blend.fillet,
      chamfer: geom.json.blend.chamfer,
      shell: geom.json.blend.shell,
    },
    occt: {
      fillet,
      chamfer: {
        ok: false,
        available: false,
        reason: capsReason('brepChamfer', '也没有 MakeChamfer 相关方法'),
      },
      shell: {
        ok: false,
        available: false,
        reason: capsReason('brepShell / makeThickSolid', '也没有 MakeThickSolid 相关方法'),
      },
    },
    sweepLoft: {
      ok: false,
      available: false,
      reason:
        'OCCT 侧无绑定扫掠/放样 API：NATIVE_SIDECAR_METHODS 里没有 sweep/loft/pipe；' +
        'networkSurface（曲线网建面）是曲面构造，不是 sweep/loft 实体，按约定不拿它顶替',
      geomCapabilities:
        'geom 侧 M4.2 有 loft_solid/loft_surface（Section 曲线串）与 M4.4 的 sweep1/sweep2/rail_revolve',
    },
  }

  /* 写文件 */
  mkdirSync(scriptDir, { recursive: true })
  const write = (name, value) => {
    const path = join(scriptDir, name)
    writeFileSync(path, JSON.stringify(value, null, 2) + '\n')
    return rel(path)
  }
  const written = []
  written.push(
    write('results-boolean.json', {
      meta,
      operandInfo,
      cases: booleanCases,
      occtTopologyGap: {
        shellCount: 'OCCT sidecar 未把壳数导出到协议（bodyQuery 只有 mass/bbox/valid/ray）',
        nakedEdges: 'OCCT sidecar 未导出裸边数（没有 TopExp/自由边查询方法）',
        edgeCount: 'OCCT body 信息只给 faceCount + 质量属性，不给边/顶点数',
      },
    }),
  )
  written.push(
    write('results-construct.json', {
      meta,
      cases: constructRows,
      sweepLoft: blend.sweepLoft,
      notes: {
        geomFaceTopology:
          'geom 的 extrude/revolve 把 4 个侧面（或整周侧面）合成 1 张周期面，面数天然比 OCCT 少；比面数无意义，比体积/面积',
      },
    }),
  )
  written.push(
    write('results-fillet.json', { meta, blend }),
  )
  written.push(
    write('results-m45.json', {
      meta,
      boolean: { operandInfo, cases: booleanCases },
      construct: { cases: constructRows, sweepLoft: blend.sweepLoft },
      blend,
    }),
  )

  /* 汇总（机器可读的对照行） */
  const summaryRows = []
  for (const c of booleanCases) {
    for (const op of c.ops) {
      summaryRows.push({
        section: 'boolean',
        feature: `boolean.${op.op}`,
        case: c.id,
        geom: op.geom.ok ? { volume: op.geom.volume, area: op.geom.area } : { error: op.geom.error?.code },
        occt: op.occt?.ok ? { volume: op.occt.volume, area: op.occt.area } : { error: op.occt?.error?.code },
        volumeRelDiff: op.cross.volumeRelDiff,
        areaRelDiff: op.cross.areaRelDiff,
        geomMs: op.geom.ms,
        occtMs: op.occt?.ms ?? null,
      })
    }
  }
  for (const row of constructRows) {
    summaryRows.push({
      section: 'construct',
      feature: `construct.${row.id}`,
      case: row.id,
      geom: row.geom.ok ? { volume: row.geom.volume, area: row.geom.area } : { error: row.geom.error?.code },
      occt: row.occt?.ok ? { volume: row.occt.volume, area: row.occt.area } : { error: row.occt?.error?.code },
      volumeRelDiff: row.cross.volumeRelDiff,
      areaRelDiff: row.cross.areaRelDiff,
      geomMs: row.geom.ms,
      geomMsWithMass: row.geom.msWithMass,
      occtMs: row.occt?.ms ?? null,
    })
  }
  for (const key of ['fillet', 'chamfer', 'shell']) {
    const g = blend.geom[key]
    const o = blend.occt[key]
    summaryRows.push({
      section: 'blend',
      feature: key,
      case: 'unit-box',
      geom: g.ok ? { volume: g.volume, area: g.area } : { error: g.error?.code },
      occt: o?.ok ? { volume: o.volume, area: o.area } : { error: o?.error?.code ?? 'N/A' },
      volumeRelDiff: relDiff(o?.volume, g.volume),
      areaRelDiff: relDiff(o?.area, g.area),
      geomMs: g.ms,
      occtMs: o?.ms ?? null,
    })
  }
  written.push(write('results-summary.json', { meta, rows: summaryRows }))

  /* stdout 报告 */
  console.log('## M4.5 geom-rs vs OCCT 差分基准\n')
  console.log(`- 机器：${meta.machine.cpu} × ${meta.machine.cores}，${meta.machine.platform}`)
  console.log(`- OCCT：${meta.occt.version}（${meta.occt.build}），sidecar ${rel(occtBin)}`)
  console.log(`- geom：${geom.source}${geom.ms === null ? '' : `（${(geom.ms / 1000).toFixed(1)} s 含编译）`}`)
  console.log(`- 计时：warm-up ${WARMUP} + ${REPS} 次中位；OCCT RPC 基础开销（status）中位 ${ms(rpcBaseline.medianMs)} ms`)
  printBooleanTables(booleanCases)
  printConstructTable(constructRows)
  printFilletTable(blend)
  console.log('\n写入：')
  for (const path of written) console.log(`- ${path}`)

  await occt.close()
}

main().catch(async (error) => {
  if (occt !== null && typeof occt.close === 'function') {
    try {
      await occt.close()
    } catch {
      /* ignore */
    }
  }
  console.error(error)
  process.exitCode = 1
})
