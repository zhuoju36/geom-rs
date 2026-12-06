#!/usr/bin/env node
/**
 * geom-rs 统一内核算例库一键入口。
 *
 *   node tests/corpus/runners/run-all.mjs run-fast    # CI 子集（无 OCCT 依赖）
 *   node tests/corpus/runners/run-all.mjs run-full    # 全量 + 写 reports/
 *   node tests/corpus/runners/run-all.mjs gen         # 重新生成解析参考算例
 *   node tests/corpus/runners/run-all.mjs occt-refs   # 用 OCCT 回填参考值
 *
 * 其余参数原样透传给 cargo（例如 run-full --case boolean.box_cylinder_union_01，
 * 或 run-fast --feature curve_surface）。CARGO 环境变量可覆盖 cargo 路径。
 *
 * 不联网；OCCT 参考只在 occt-refs 时调用本地 sidecar（路径同 tests/bench）。
 */
import { spawn } from 'node:child_process'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const here = path.dirname(fileURLToPath(import.meta.url))
const corpusRoot = path.resolve(here, '..')
const repoRoot = path.resolve(corpusRoot, '..', '..')

const [command, ...rest] = process.argv.slice(2)
if (!command || command === '--help' || command === '-h') {
  console.log(
    'usage: node tests/corpus/runners/run-all.mjs <run-fast|run-full|gen|occt-refs> [args...]',
  )
  process.exit(command ? 0 : 2)
}

const env = {
  ...process.env,
  // 允许只装了 ~/.cargo/bin 的环境。
  PATH: `${process.env.HOME}/.cargo/bin:${process.env.PATH ?? ''}`,
}

function run(program, args, cwd = repoRoot) {
  return new Promise((resolve, reject) => {
    const child = spawn(program, args, { cwd, env, stdio: 'inherit' })
    child.on('error', reject)
    child.on('exit', (code, signal) => {
      if (signal) return reject(new Error(`${program} 被信号 ${signal} 终止`))
      resolve(code ?? 1)
    })
  })
}

async function main() {
  let code
  switch (command) {
    case 'gen':
      code = await run('python3', [path.join(here, 'gen_cases.py')])
      break
    case 'occt-refs':
      code = await run('node', [path.join(here, 'gen-occt-references.mjs'), ...rest])
      break
    case 'run-fast':
    case 'run-full': {
      const mode = command === 'run-fast' ? 'fast' : 'full'
      code = await run(process.env.CARGO ?? 'cargo', [
        'run',
        '-p',
        'geom-adv',
        '--example',
        'corpus_runner',
        '--',
        '--mode',
        mode,
        ...(mode === 'fast' ? ['--no-write'] : []),
        ...rest,
      ])
      console.log(
        `\n报告目录：${path.relative(repoRoot, path.join(corpusRoot, 'reports'))}` +
          (mode === 'fast' ? '（fast 只写内存报告；需要报告请用 run-full）' : ''),
      )
      break
    }
    default:
      console.error(`未知命令 ${command}`)
      code = 2
  }
  process.exitCode = code
}

main().catch((error) => {
  console.error(error)
  process.exitCode = 2
})
