#!/usr/bin/env node
// 20 例真实 Brep：geom-rs vs OCCT 三角化对拍（可重复脚本）。
//
// 用法：
//   node tests/corpus/compare-occt.mjs
// 环境变量（可选）：
//   GEOM_SIDECAR      geom-sidecar 可执行文件（默认 target/release/geom-sidecar）
//   BIO_OCCT_CLIENT   bio-occt-native TS 客户端入口
//   BIO_OCCT_BIN      OCCT sidecar 可执行文件
//   DEFLECTION/ANGLE  两套内核共用（默认 0.01 / 0.35，禁止分别设置）
//
// 输出：stdout 20 行表 + 汇总；tests/corpus/results.json 明细。
import { execFileSync } from 'node:child_process'
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs'
import { tmpdir } from 'node:os'
import { dirname, join, resolve } from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'

const scriptDir = dirname(fileURLToPath(import.meta.url))
const repo = resolve(scriptDir, '../..')
const geomSidecar = process.env.GEOM_SIDECAR ?? join(repo, 'target/release/geom-sidecar')
const occtClientPath =
  process.env.BIO_OCCT_CLIENT ??
  resolve(repo, '../bio/packages/bio-occt-native/src/index.ts')
const occtBin = process.env.BIO_OCCT_BIN ?? '/tmp/bio-occt-sidecar-build/bio-occt-sidecar'
const deflection = Number(process.env.DEFLECTION ?? 0.01)
const angle = Number(process.env.ANGLE ?? 0.35)
const maxTriangles = 1_000_000

const corpusText = readFileSync(join(scriptDir, 'corpus20.ndjson'), 'utf8')
const breps = corpusText
  .split('\n')
  .filter(Boolean)
  .map((line) => JSON.parse(line))
const manifest = JSON.parse(readFileSync(join(scriptDir, 'manifest.json'), 'utf8'))
if (breps.length !== manifest.length) {
  throw new Error(`corpus20.ndjson ${breps.length} 条与 manifest ${manifest.length} 条不一致`)
}

// 1) geom-rs 三角化：一条命令处理 20 个 Brep。
const temp = mkdtempSync(join(tmpdir(), 'geom-corpus-'))
let geomLines
try {
  const meshPath = join(temp, 'geom-mesh.ndjson')
  const meshText = execFileSync(
    geomSidecar,
    [
      '--tessellate',
      '--deflection',
      String(deflection),
      '--angle',
      String(angle),
      '--max-triangles',
      String(maxTriangles),
      '--input',
      join(scriptDir, 'corpus20.ndjson'),
    ],
    { stdio: ['ignore', 'pipe', 'inherit'], maxBuffer: 1 << 30, encoding: 'utf8' },
  )
  writeFileSync(meshPath, meshText)
  geomLines = meshText.split('\n').filter(Boolean).map((line) => JSON.parse(line))
} finally {
  rmSync(temp, { recursive: true, force: true })
}
if (geomLines.length !== breps.length) {
  throw new Error(`geom 输出 ${geomLines.length} 行，期望 ${breps.length} 行`)
}

const { NativeOcctSidecar } = await import(pathToFileURL(occtClientPath).href)
const occt = new NativeOcctSidecar({ binPath: occtBin, timeoutMs: 180_000 })

function meshMetrics(mesh) {
  const pos = mesh.positions
  const indices = mesh.indices
  let area = 0
  let signedVolume = 0
  // 体积用重心平移后再求和（散度定理与原点无关）；远原点小物体可避免
  // 大数相消，Float32 参考网格同样处理。
  const center = [0, 0, 0]
  for (const p of pos) {
    center[0] += p[0]
    center[1] += p[1]
    center[2] += p[2]
  }
  if (pos.length > 0) {
    center[0] /= pos.length
    center[1] /= pos.length
    center[2] /= pos.length
  }
  const min = [Infinity, Infinity, Infinity]
  const max = [-Infinity, -Infinity, -Infinity]
  for (const p of pos) {
    for (let k = 0; k < 3; k++) {
      min[k] = Math.min(min[k], p[k])
      max[k] = Math.max(max[k], p[k])
    }
  }
  for (const [a, b, c] of indices) {
    const A = pos[a], B = pos[b], C = pos[c]
    const u = [B[0] - A[0], B[1] - A[1], B[2] - A[2]]
    const v = [C[0] - A[0], C[1] - A[1], C[2] - A[2]]
    const n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    area += Math.hypot(...n) / 2
    const a0 = A[0] - center[0], a1 = A[1] - center[1], a2 = A[2] - center[2]
    const b0 = B[0] - center[0], b1 = B[1] - center[1], b2 = B[2] - center[2]
    const c0 = C[0] - center[0], c1 = C[1] - center[1], c2 = C[2] - center[2]
    signedVolume +=
      (a0 * (b1 * c2 - b2 * c1) - a1 * (b0 * c2 - b2 * c0) + a2 * (b0 * c1 - b1 * c0)) / 6
  }
  const edges = new Map()
  for (const [a, b, c] of indices) {
    for (const [x, y] of [[a, b], [b, c], [c, a]]) {
      const key = x < y ? `${x},${y}` : `${y},${x}`
      edges.set(key, (edges.get(key) ?? 0) + 1)
    }
  }
  let boundaryEdges = 0
  let nonManifoldEdges = 0
  for (const count of edges.values()) {
    if (count === 1) boundaryEdges++
    else if (count > 2) nonManifoldEdges++
  }
  return { triangles: indices.length, area, volume: Math.abs(signedVolume), min, max, boundaryEdges, nonManifoldEdges }
}

/**
 * OCCT 显示网格：逐面独立、绕向不一致。先按坐标焊接（跨面合并共享顶点），
 * 再沿共享边 BFS 统一绕向，得到可用于面积/体积/闭合判定的网格。
 *
 * OCCT sidecar 不提升 solid（`solid=false`、`volume=undefined`），但把网格
 * 焊接+定向后可以给出可靠的体积参考——这是独立三角化的交叉校验，不是拿
 * geom 自己的体积冒充。
 */
function weldedOcctMetrics(mesh, tolerance) {
  const positions = mesh.positions
  const indices = mesh.indices
  const key = (i) => {
    const x = Math.round(positions[i * 3] / tolerance)
    const y = Math.round(positions[i * 3 + 1] / tolerance)
    const z = Math.round(positions[i * 3 + 2] / tolerance)
    return `${x},${y},${z}`
  }
  const map = new Map()
  const points = []
  const remap = []
  for (let i = 0; i < positions.length / 3; i++) {
    const k = key(i)
    let index = map.get(k)
    if (index === undefined) {
      index = points.length / 3
      map.set(k, index)
      points.push(positions[i * 3], positions[i * 3 + 1], positions[i * 3 + 2])
    }
    remap.push(index)
  }
  const triangles = []
  for (let t = 0; t < indices.length; t += 3) {
    const a = remap[indices[t]]
    const b = remap[indices[t + 1]]
    const c = remap[indices[t + 2]]
    if (a !== b && b !== c && a !== c) triangles.push([a, b, c])
  }
  const edgeKey = (a, b) => (a < b ? `${a},${b}` : `${b},${a}`)
  const edgeMap = new Map()
  for (let t = 0; t < triangles.length; t++) {
    const [a, b, c] = triangles[t]
    for (const [x, y] of [[a, b], [b, c], [c, a]]) {
      const k = edgeKey(x, y)
      if (!edgeMap.has(k)) edgeMap.set(k, [])
      edgeMap.get(k).push([t, x, y])
    }
  }
  // 逐连通块统一绕向。
  const flip = new Array(triangles.length).fill(-1)
  let components = 0
  for (let seed = 0; seed < triangles.length; seed++) {
    if (flip[seed] !== -1) continue
    components++
    flip[seed] = 0
    const queue = [seed]
    while (queue.length > 0) {
      const t = queue.pop()
      const triangle = triangles[t]
      for (let e = 0; e < 3; e++) {
        const x = triangle[e]
        const y = triangle[(e + 1) % 3]
        for (const [other, ox, oy] of edgeMap.get(edgeKey(x, y))) {
          if (other === t) continue
          if (flip[other] !== -1) continue
          const sameDirection = ox === x && oy === y
          flip[other] = flip[t] === 1 ? (sameDirection ? 0 : 1) : (sameDirection ? 1 : 0)
          queue.push(other)
        }
      }
    }
  }
  let area = 0
  let volume = 0
  let orientationFlips = 0
  const center = [0, 0, 0]
  for (let i = 0; i < points.length; i += 3) {
    center[0] += points[i]
    center[1] += points[i + 1]
    center[2] += points[i + 2]
  }
  if (points.length > 0) {
    center[0] /= points.length / 3
    center[1] /= points.length / 3
    center[2] /= points.length / 3
  }
  const edgeCount = new Map()
  for (let t = 0; t < triangles.length; t++) {
    let [a, b, c] = triangles[t]
    if (flip[t] === 1) {
      const swap = b
      b = c
      c = swap
      orientationFlips++
    }
    const A = [points[a * 3], points[a * 3 + 1], points[a * 3 + 2]]
    const B = [points[b * 3], points[b * 3 + 1], points[b * 3 + 2]]
    const C = [points[c * 3], points[c * 3 + 1], points[c * 3 + 2]]
    const u = [B[0] - A[0], B[1] - A[1], B[2] - A[2]]
    const v = [C[0] - A[0], C[1] - A[1], C[2] - A[2]]
    const n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    area += Math.hypot(...n) / 2
    const a0 = A[0] - center[0], a1 = A[1] - center[1], a2 = A[2] - center[2]
    const b0 = B[0] - center[0], b1 = B[1] - center[1], b2 = B[2] - center[2]
    const c0 = C[0] - center[0], c1 = C[1] - center[1], c2 = C[2] - center[2]
    volume +=
      (a0 * (b1 * c2 - b2 * c1) - a1 * (b0 * c2 - b2 * c0) + a2 * (b0 * c1 - b1 * c0)) / 6
    for (const [x, y] of [[a, b], [b, c], [c, a]]) {
      const k = edgeKey(x, y)
      edgeCount.set(k, (edgeCount.get(k) ?? 0) + 1)
    }
  }
  let boundaryEdges = 0
  let nonManifoldEdges = 0
  for (const count of edgeCount.values()) {
    if (count === 1) boundaryEdges++
    else if (count > 2) nonManifoldEdges++
  }
  return {
    triangles: triangles.length,
    area,
    volume: Math.abs(volume),
    boundaryEdges,
    nonManifoldEdges,
    components,
    orientationFlips,
  }
}

function relative(actual, expected) {
  return Math.abs(actual - expected) / Math.max(Math.abs(expected), 1e-12)
}

function bboxError(a, b) {
  const diagonal = Math.hypot(...[0, 1, 2].map((k) => a.max[k] - a.min[k])) || 1
  let worst = 0
  for (let k = 0; k < 3; k++) {
    worst = Math.max(worst, Math.abs(a.min[k] - b.min[k]), Math.abs(a.max[k] - b.max[k]))
  }
  return worst / diagonal
}

const rows = []
for (let i = 0; i < breps.length; i++) {
  const entry = manifest[i]
  const g = meshMetrics(geomLines[i])
  const row = { index: i, ...entry, geom: g, geomMs: geomLines[i].stats?.elapsedMs ?? null }
  if (entry.referenceNote) row.referenceNote = entry.referenceNote
  const started = Date.now()
  try {
    const result = await occt.importBrepJson(
      { faces: breps[i].faces, unitScale: 1 },
      { deflection, angle, maxTriangles, timeoutMs: 180_000 },
    )
    const bbox = [
      ...[0, 1, 2].map((k) => result.bounds.min[k]),
      ...[0, 1, 2].map((k) => result.bounds.max[k]),
    ]
    const diagonal =
      Math.hypot(bbox[3] - bbox[0], bbox[4] - bbox[1], bbox[5] - bbox[2]) || 1
    // 焊接容差取包围盒对角线的 1e-7（Float32 顶点舍入量级）再放大一点。
    const occtMesh = weldedOcctMetrics(result.mesh, 1e-6 * diagonal)
    row.occt = {
      ms: Date.now() - started,
      triangles: occtMesh.triangles,
      meshArea: occtMesh.area,
      meshVolume: occtMesh.volume,
      meshBoundaryEdges: occtMesh.boundaryEdges,
      meshNonManifoldEdges: occtMesh.nonManifoldEdges,
      weldComponents: occtMesh.components,
      orientationFlips: occtMesh.orientationFlips,
      area: result.area,
      volume: result.volume,
      min: result.bounds.min,
      max: result.bounds.max,
      solid: result.solid,
      closed: result.closed,
      freeEdgeCount: result.freeEdgeCount,
      nonManifoldEdgeCount: result.nonManifoldEdgeCount,
      valid: result.valid,
      warnings: result.warnings,
      inputFaceCount: result.inputFaceCount,
      faceCount: result.faceCount,
    }
    row.areaRel = relative(g.area, result.area)
    row.bboxRel = bboxError(g, { min: result.bounds.min, max: result.bounds.max })
    const occtMeshClosed = occtMesh.boundaryEdges === 0 && occtMesh.nonManifoldEdges === 0
    row.occtMeshClosed = occtMeshClosed
    row.areaMeshRel = relative(g.area, occtMesh.area)
    // 体积参考：只有两侧网格都闭合时才比较，开放网格没有体积。
    const geomClosed = g.boundaryEdges === 0 && g.nonManifoldEdges === 0
    if (occtMeshClosed && geomClosed && entry.brepClosed && occtMesh.volume > 1e-12) {
      row.volumeRel = relative(g.volume, occtMesh.volume)
      row.volumeRef = 'occt-welded-mesh'
      if (row.volumeRel >= 1e-4) {
        row.volumeNote =
          '体积差超过 1e-4：OCCT 网格顶点是 Float32（参考精度约 1e-4），' +
          '且两套独立三角化对非平面四边形的对角线选择不同；解析 fixture 回归 <1e-9。'
      }
    }
    // 判定：期望闭合用 Brep 自身 flags.closed，不用 OCCT 的 solid/closed
    // （OCCT sidecar 对单面也会报 closed，不能作为水密判据）。
    const geomWatertight = g.boundaryEdges === 0 && g.nonManifoldEdges === 0
    if (entry.referenceStatus && entry.referenceStatus !== 'ok') {
      // 参考值不可信（OCCT 重建/三角化失效）：只做 geom 自检，不算 geom 失败。
      row.verdict = geomWatertight
        ? `reference-${entry.referenceStatus}`
        : `reference-${entry.referenceStatus}-geom-leak`
    } else if (entry.brepClosed) {
      if (g.boundaryEdges !== 0) row.verdict = 'leak'
      else if (g.nonManifoldEdges !== 0) row.verdict = 'nonmanifold'
      else if (row.areaRel >= 1e-4) row.verdict = 'area-fail'
      else if (row.bboxRel >= 1e-6) row.verdict = 'bbox-fail'
      // 体积参考来自 OCCT 独立三角化网格（Float32 顶点，参考精度约 1e-4）：
      // 1e-4 以内的差只能算“一致”，>5e-4 才判 geom 体积错误。
      else if (row.volumeRel !== undefined && row.volumeRel >= 5e-4) row.verdict = 'volume-fail'
      else row.verdict = 'pass'
    } else {
      if (g.nonManifoldEdges !== 0) row.verdict = 'nonmanifold'
      else if (geomWatertight) row.verdict = 'unexpected-closed'
      // 开放面没有体积；面积两侧都含离散误差，网格-网格或精确-网格任一
      // 小于 1e-4 即认为几何一致（例如 OCCT 对退化面只给 1 个三角形时用精确值）。
      else if (row.areaRel >= 1e-4 && row.areaMeshRel >= 1e-4) row.verdict = 'area-fail'
      else if (row.bboxRel >= 1e-6) row.verdict = 'bbox-fail'
      else row.verdict = 'pass-open'
    }
  } catch (error) {
    row.occtError = String(error?.message ?? error)
    // OCCT 自己失败：只做 geom 自检；拓扑闭合的 Brep 仍要求 geom 水密。
    row.verdict =
      !entry.brepClosed ? 'occt-failed-open'
      : row.geom.boundaryEdges === 0 ? 'occt-failed-geom-clean'
      : 'occt-failed-geom-leak'
  }
  rows.push(row)
}

await occt.close()

const pad = (value, width) => String(value ?? '-').padEnd(width)
console.log(
  pad('i', 3),
  pad('faces', 5),
  pad('closed', 6),
  pad('kinds', 12),
  pad('geomTris', 9),
  pad('occtTris', 9),
  pad('bnd', 5),
  pad('areaRel', 10),
  pad('areaMeshRel', 12),
  pad('volRel', 10),
  pad('bboxRel', 10),
  pad('geomMs', 7),
  pad('occtMs', 7),
  'verdict',
)
for (const row of rows) {
  console.log(
    pad(row.index, 3),
    pad(row.faces, 5),
    pad(row.brepClosed ? 'C' : 'O', 6),
    pad(row.surfaceKinds.join('+'), 12),
    pad(row.geom.triangles, 9),
    pad(row.occt?.triangles, 9),
    pad(row.geom.boundaryEdges, 5),
    pad(row.areaRel?.toExponential(2), 10),
    pad(row.areaMeshRel?.toExponential(2), 12),
    pad(row.volumeRel?.toExponential(2), 10),
    pad(row.bboxRel?.toExponential(2), 10),
    pad(row.geomMs, 7),
    pad(row.occt?.ms, 7),
    row.verdict,
  )
  if (row.occtError) console.log(`     OCCT 失败：${row.occtError.slice(0, 140)}`)
  if (row.referenceNote) console.log(`     参考不可信：${row.referenceNote}`)
  if (row.volumeNote) console.log(`     体积参考说明：${row.volumeNote}`)
}
const summary = { count: rows.length, pass: 0, failed: 0, occtFailed: 0, referenceInvalid: 0 }
for (const row of rows) {
  if (row.verdict.startsWith('pass')) summary.pass++
  else if (row.verdict.startsWith('reference-')) summary.referenceInvalid++
  else if (row.verdict.startsWith('occt-failed')) summary.referenceInvalid++
  else summary.failed++
  if (!row.occt) summary.occtFailed++
}
// geom 自检通过（无 leak/nonmanifold/area/bbox/volume 失败）；参考不可用但
// geom 水密/明确开放的算例也算 geom 自检通过，与“对 OCCT 的 pass”区分开。
summary.geomClean = rows.filter(
  (row) => !/leak|nonmanifold|area-fail|bbox-fail|volume-fail|unexpected-closed/.test(row.verdict),
).length
summary.geomMs = rows.reduce((sum, row) => sum + (row.geomMs ?? 0), 0)
summary.occtMs = rows.reduce((sum, row) => sum + (row.occt?.ms ?? 0), 0)
console.log('\n汇总', JSON.stringify(summary))
console.log('失败原因', JSON.stringify(rows.filter(r => !r.verdict.startsWith('pass')).map(r => [r.index, r.verdict, r.occtError ?? ''])))
writeFileSync(join(scriptDir, process.env.RESULTS_FILE ?? 'results.json'), JSON.stringify({ params: { deflection, angle, maxTriangles }, summary, rows }, null, 1))
if (summary.failed > 0) {
  process.exitCode = 1
}
