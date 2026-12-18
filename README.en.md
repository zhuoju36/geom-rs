# geom-rs

[简体中文](README.md) | English

[![CI](https://github.com/zhuoju36/geom-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/zhuoju36/geom-rs/actions/workflows/ci.yml)
[![license](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue)](LICENSE-MIT)
[![MSRV](https://img.shields.io/badge/rust-1.80%2B-orange)](rust-toolchain.toml)

**Clean-Room Rust 3D Geometry Kernel (NURBS / B-Rep / Poly-Mesh) → NDJSON / `BIOF` Binary Frames**

Supported today: **Curves & Surfaces (`Line` / `Polyline` / `Arc` / `Ellipse` / `PolyCurve` / `NURBS` · `Plane` / `Cylinder` / `Cone` / `Sphere` / `Torus` / `Revolution` / `Extrusion`)**,
**C-C / C-S / S-S Intersections (analytic closed-form + Bezier convex-hull BVH + RK2/Newton numeric), Two-Solid Section Curves & Raycasting**,
**Curve & Surface Editing (split / trim / join / extend / offset / projection / Coons patch / reparameterization)**,
**Solid Modeling & Features (extrude / revolve / loft / sweep1 / sweep2 / rail revolve / pipe incl. mitered / sew / cap / thicken / section / offset solid)**,
**Planar & Curved/NURBS Booleans (with spherical pole normalization, holed faces, optional Householder QR NURBS edge/trim fitting), Fixed/Variable/Corner/Concave Fillets, Chamfers & General Shelling**,
**First-class Tri/Quad/N-gon Polygon Meshes (`geom-poly` half-edge modeling & `TriCache`)**, plus **Parallel Watertight B-Rep Tessellation (`geom-mesh`)** and **`geom-sidecar --model --frame` (`BIOF` binary frame IPC)**.

A tightly scoped, clean-room 3D CAD & mesh geometry kernel written purely in Rust (`#![forbid(unsafe_code)]`, MSRV 1.80) without copying OCCT or external kernel source code. Binary `.3dm` file I/O remains in an external C++ sidecar process while Rust consumes and emits neutral `bio-geom` / `geom-poly` schemas.

> See **[docs/schema.md](./docs/schema.md)** and **[ADR-0001](./docs/adr/0001-format-and-protocol-two-stage-evolution.md)** for format and sidecar protocol design; see **[tests/corpus/README.md](./tests/corpus/README.md)** and **[docs/perf-summary.md](./docs/perf-summary.md)** for the unified corpus and benchmarks.

---

## Feasibility

1. **Pure Rust with zero C/C++ kernel dependencies.**
   All 7 workspace crates are implemented in pure Rust 2021 with `#![forbid(unsafe_code)]` (`MSRV 1.80`), linking neither OCCT nor OpenNURBS static libraries. The only external boundary is binary `.3dm` I/O, bridged through an isolated `3dm-sidecar` process using neutral NDJSON/JSON schemas.

2. **Analytic closed-form first, numeric fallback, and honest errors.**
   C-S, S-S, surface offset, and pipe operators take analytic closed-form paths whenever applicable (reaching `< 1e-12 ~ 1e-16` relative accuracy). General NURBS and free-form surfaces automatically fall back to Bezier patch decomposition, convex-hull BVH culling, RK2 marching + Newton/LM refinement, or Householder QR least-squares fitting. Unsupported shapes, true tangencies, and degenerate inputs return explicit, stable error codes rather than fabricating topology.

3. **Parallelism without sacrificing bit-exact determinism.**
   - `geom-core` enables `serde_json`'s `float_roundtrip` feature so `f64 → JSON → f64` round-trips preserve every bit without 1-ulp drift;
   - `geom-mesh` uses `std::thread::scope` for per-face parallel adaptive refinement and welding candidate collection alongside `FxHash`, a 2-slot inline edge table, and a midpoint arena — delivering another `1.8–1.9×` speedup over the P4 baseline on 332/900 real Brep corpora while producing **bit-identical** output to the serial path.

## Reliability

1. Continuously cross-checked against mature geometry engines (OpenNURBS randomized geometric metrics + `OCCT 7.9.1` B-Rep mass integration on shared inputs).
2. Automated CI quality gates ([`.github/workflows/ci.yml`](./.github/workflows/ci.yml)): `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test --workspace`, `MSRV 1.80` build verification, and unified corpus audit/regression on every push and PR.
3. Validated across a 200-case unified benchmark corpus, 20 / 332 / 900 real-world `.3dm` B-Rep corpora, and randomized geometry fuzz suites, with all known limitations explicitly documented.

## Repository Layout

```text
geom-rs/
├── crates/
│   ├── geom-core/      # Data model (curves/surfaces/B-Rep v2), validation, bio-geom JSON & 3dm adapter
│   ├── geom-nurbs/     # NURBS/analytic evaluation, calculus, interpolation, knot ops, C-C/C-S/S-S & self-intersect
│   ├── geom-mesh/      # Per-face trimmed ear-clipping, adaptive refinement, T-junction stitching, parallel tessellation
│   ├── geom-poly/      # First-class tri/quad/N-gon mesh kernel (CSR + half-edge topology + OBJ/PLY + M0–M3 ops)
│   ├── geom-ops/       # Curve/face edit, Coons patch, extrude/revolve/loft/sweep/pipe/sew/cap, raycast & snapshots
│   ├── geom-adv/       # Planar/curved booleans (opt. NURBS fit), fillets/chamfer/shell, thicken/section/offset_solid
│   └── geom-sidecar/   # 3dm normalization, --tessellate batching, --model session (incl. mesh.*) & --frame BIOF IPC
├── tools/
│   └── openurbs-validate/ # Read-only verification CLI against OpenNURBS randomized geometry metrics
├── tests/
│   ├── corpus/         # Unified kernel corpus (15 features / 200 cases, 188 fast CI cases, no runtime OCCT dep)
│   ├── bench/          # M4.5 / M5 differential benchmark scripts & results
│   └── fixtures/       # 3dm sidecar single-Brep regression fixtures
├── bench/              # 332 / 900 Brep large-scale tessellation benchmarks
└── docs/               # Milestone reports, ADRs, coverage reports, profiling & schema specs
```

## Quick Start

> For users in China where `static.rust-lang.org` and `index.crates.io` may time out:
> ```bash
> export RUSTUP_DIST_SERVER=https://mirrors.tuna.tsinghua.edu.cn/rustup
> export RUSTUP_UPDATE_ROOT=https://mirrors.tuna.tsinghua.edu.cn/rustup/rustup
> # Configure sparse index in ~/.cargo/config.toml:
> #   [source.crates-io] replace-with = "tuna"
> #   [source.tuna] registry = "sparse+https://mirrors.tuna.tsinghua.edu.cn/crates.io-index/"
> ```

```bash
# Build & CI checks (Rust >= 1.80)
cargo build --workspace
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace

# Unified kernel corpus & audit (no runtime OCCT dependency)
node tests/corpus/runners/audit.mjs --reports
node tests/corpus/runners/run-all.mjs run-fast   # 188-case CI fast suite
node tests/corpus/runners/run-all.mjs run-full   # Full 200 cases + reports/report.md

# Sidecar: 3dm neutral JSON normalization / batch tessellation / stateful modeling session
cargo run -p geom-sidecar -- --input /tmp/breps.ndjson --stats > /tmp/breps.geom.ndjson
cargo run -p geom-sidecar --release -- --input /tmp/breps.ndjson \
  --tessellate --deflection 0.5 --max-triangles 1000000 --stats > /tmp/meshes.ndjson
cargo run -p geom-sidecar --release -- --model --frame
```

See [`crates/geom-sidecar/README.md`](./crates/geom-sidecar/README.md) and [`docs/schema.md`](./docs/schema.md) for full CLI flags and wire protocol details.

## Test Cases & Benchmark Verification

Current workspace automated test baseline: `cargo test --workspace` **1,492 passed / 0 failed / 6 ignored** (unit & integration tests) + **6 doc-tests passed** (the 6 `#[ignore]` cases are explicit stress, OCCT differential, and perf-snapshot benchmarks in `geom-adv`); `tests/corpus` audit **PASS (FAIL=0 WARN=0)**, `run-fast` **188 cases (186 pass / 0 fail / 2 na, 100.0%)**, and `run-full` **200 cases (198 pass / 0 fail / 2 na, 100.00%)**. Representative analytical and cross-kernel verification results are summarized below:

### 1. Curve/Surface Evaluation, Intersections & OpenNURBS Cross-Checks

| Benchmark | Analytical / Reference Solution | Measured Result / Error | Notes |
|---|---|---|---|
| Curve arc length (6 families × 40, **240 curves**) | OpenNURBS eval + independent 8-pt adaptive Gauss / analytical | **240/240 pass**, max rel. error **1.929e-14** | Covers line/polyline/arc/circle/ellipse/nurbs ([docs/openurbs-validation.md](./docs/openurbs-validation.md)) |
| Untrimmed surface area (4 families × 27, **108 surfaces**) | Independent 8×8 adaptive Gauss / analytical | **108/108 pass**, max rel. error **2.426e-11** | plane / cylinder-ext / revolution / nurbs |
| Trimmed surface area (**24 faces**) | Rect minus circular/rect holes, cylinder `2πRh` | **24/24 pass**, max rel. error **1.097e-15** | 3dm topology import → `face_area` |
| B-Rep area & volume (5 shapes, **68 solids**) | Analytical / divergence theorem reference | **68/68 pass**, area **1.438e-13**, vol **1.420e-10** | Box, prism, NURBS prism, quad-sphere, washer |
| Curve-Surface `C-S` intersection (M4.0) | Line/arc/NURBS × plane/cylinder/sphere | Residual **0 – 2.2e-16** | **0.014–0.94 ms** per pair; tangent marked `transverse=false` |
| Analytic Surface-Surface `S-S` (M4.3) | plane/cylinder/cone/sphere/torus/cyl-cyl | Point-surface residual **~1e-15** (`tol=1e-8`) | Closed-form circle/ellipse/line/quartic branches |
| General NURBS / Rev / Ext `S-S` (M5.0, **30 groups / 82 curves**) | Re-evaluated `|S1(u1,v1)-S2(u2,v2)|` on both surfaces | Max residual **9.39e-9 < 1e-8** (typical `1.9e-15–9.2e-13`) | Bezier BVH + RK2 + Newton/LM ([docs/m5.0-ss-nurbs.md](./docs/m5.0-ss-nurbs.md)) |

### 2. Solid Construction, Sweeps, Pipes, Capping & Surface Editing

| Benchmark | Analytical / Reference Solution | Measured Result / Error | Notes |
|---|---|---|---|
| `extrude` / `revolve` / `loft` | Analytical volume/area; OCCT `box/cyl/cone` diff | Rel. error **≤ 1.2e-15** (general construct **< 1e-9**) | `0.011–0.14 ms` ([docs/m4.5-benchmark.md](./docs/m4.5-benchmark.md)) |
| `sweep1` / `sweep2` / `rail_revolve` (30 cases) | Torus `2π²Rr²` & `4π²Rr`, closed tube `A·2πR`, cylinder `πr²L` | All analytical volume/area checks pass | Holonomy-distributed closed rails; torus **1.95 ms** ([docs/m5.3-sweep.md](./docs/m5.3-sweep.md)) |
| `pipe_curve` (34 groups) & `pipe_curve_mitered` | Cylinder `πr²L`, frustum, torus, miter `V=πr²ΣL` | Rel. error **< 1e-9**; `naked_edges = 0` | Line **0.019 ms**, torus **0.085 ms** ([docs/m6.1-surface-editing.md](./docs/m6.1-surface-editing.md)) |
| `sew_faces` & `cap_boundaries` (planar & curved caps) | Closed box `size³`, cylinder `πr²h`, lune-to-sphere `4πR³/3` | Rel. error **< 1e-9**; watertight | Supports periodic spherical/revolution caps ([docs/m5.4-pipe-cap.md](./docs/m5.4-pipe-cap.md)) |
| `offset_surface` / `project_curve_to_surface_along` / `patch` | Exact analytic offset; bilinear Coons NURBS boundary | Analytic offset **≤ 1e-9**; Coons edge fit **~1e-15** | NURBS offset uses B-spline fit + fold rejection |
| `thicken` / `section` / `offset_solid` / `section_curves` | Half-space cut, offset solids & bidirectional curve trim | Planar `section` **~1e-15**; curved intersections aligned | Enforces `Brep::validate` & watertightness |

### 3. Booleans, Fillets/Chamfers/Shelling & OCCT 7.9.1 Differential Checks

| Benchmark | Analytical / Reference Solution | Measured Result / Error | Notes |
|---|---|---|---|
| Planar solid booleans (`15` OCCT pairs + 120 box / 64 grid fuzz) | `OCCT 7.9.1` B-Rep integration + inclusion-exclusion | Max vol rel. diff **1.8e-15**; area **ΔA = 0** | `naked_edges = 0` + `validate` ([docs/m4.5-benchmark.md](./docs/m4.5-benchmark.md)) |
| Curved/NURBS booleans (`33` pairs × union/intersect/diff) | `OCCT 7.9.1` B-Rep integration (incl. skew cyl & pole sphere) | **33/33 PASS** (rel. error **< 1e-4**); 60° skew cyl **3.3e-6** | See [docs/m6.0-boolean-precision.md](./docs/m6.0-boolean-precision.md) |
| Optional boolean NURBS output (`fit_nurbs = true`) | Polyline edge deviation + OCCT volume | `fit_max_error` **1.57e-5** (`ΔV/V = 2.51e-7`) | Householder QR least-squares with explicit polyline fallback |
| Fixed / variable / corner / concave fillets (`fillet_edges*`) | Single-edge vs OCCT `ΔV 1.1e-16`; linear variable cone | Vol **1e-12 – 1e-6**; area **1e-9 – 1e-6** | Matches OCCT vertex topology (10 vertices, [docs/m5.2-fillet-shell.md](./docs/m5.2-fillet-shell.md)) |
| `chamfer_edges` & general `shell_solid` | Chamfered cube/prism; inward/outward & open cylinder/sphere | Chamfer **< 1e-12**; shell V **1e-9** / A **1e-8** | Shelling covers plane/cylinder/sphere |

### 4. Watertight B-Rep Tessellation & Polygon Meshes (`geom-mesh` / `geom-poly`)

| Benchmark / Metric | Reference Criterion | Measured Result | Notes |
|---|---|---|---|
| 20 real `.3dm` Brep fine tessellation (`d=0.01`) | Self-check + OCCT `BRepMesh` comparison | **0 geom failures** (**17/20** vs OCCT; 3 OCCT-side N/A) | T-junction stitching + long-edge refinement ([docs/watertight-report.md](./docs/watertight-report.md)) |
| Serial vs parallel tessellation determinism (M6.2 / P4) | Single- & multi-face corpora (20 / 332 / 900 Breps) | **0 field/bit diff** vs serial baseline | Internal `FxHash` + 2-slot `edgetris` + parallel weld |
| Polygon mesh `geom-poly` (ADR-0069 M0a–M3) | Quad cube Euler characteristic / volume / area / manifoldness | `χ = 2`, `boundary = 0`, `V/A < 1e-12` | CSR N-gons + `corner_normals` + 14 edit operators (`extrude`, `knife`, `loop_cut`, etc.) |

### 5. Unified Kernel Corpus (`tests/corpus`, 200 cases / 15 features)

| Metric | Result | Notes |
|---|---|---|
| Coverage | **15 feature areas / 200 cases** (**188** in CI `fast` subset) | `blend`, `boolean`, `construct`, `curve_surface`, `face_edit`, `io_3dm`, `nurbs_*`, `offset_curve`, `parameterization`, `pipe`, `sew_cap`, `surface_surface`, `sweep`, `tessellation` |
| Full run result | **198 pass / 0 fail / 0 error / 2 na** (**100.00%** pass rate) | Max rel. error **2.995e-3**; `run-fast` **186 pass / 2 na** (3.4 s debug) |
| Audit (`audit.mjs`) | **PASS (FAIL=0 WARN=0)** | Analytic refs generated independently via Python/mpmath; OCCT refs pre-baked ([docs/corpus-audit.md](./docs/corpus-audit.md)) |

> 2 explicit N/A cases: `io_3dm.block_group_userdata_na_01` (blocks/groups/userData live in the upstream 3dm sidecar) and `sew_cap.sew_exploded_cylinder_na_01` (known natural-domain integration gap after sewing an exploded cylinder; marked N/A rather than faked).

## Performance

All measurements are from release builds (`lto = "thin"`, `codegen-units = 1`; full reports in [docs/perf-summary.md](./docs/perf-summary.md) and [docs/m6.2-scale-perf.md](./docs/m6.2-scale-perf.md)):

| Benchmark | Baseline / Reference | Measured (release) | Speedup / Notes |
|---|---:|---:|---|
| `cap_boundaries` (`tol=1e-6`) | 1.15–1.39 s | **1.9–2.4 ms** | **~500×** via analytic loop probing (131k → 17 pts) |
| `pipe` `solid_volume@1e-8` | 1038.5 ms | **48.9 ms** | **21×**; `solid_area@1e-8` 964.3 → **50.1 ms** |
| `99×9` rational NURBS `evaluate` | 5.44 µs | **0.29 µs** | **18.5×** via span-local validation & stack buffers |
| Curved booleans (`box-cyl` / `cyl-cyl` / `sphere-box`) | 21.14 / 47.94 / 60.16 ms | **5.52 / 10.11 / 21.63 ms** | **2.78–4.74×** via CSR binning & BVH pruning |
| Planar boolean / construct / single fillet | OCCT sidecar 3.43–19.87 ms | **0.063–1.677 ms** | Construct 0.011–0.040 ms; single fillet 0.080 vs 8.61 ms |
| 20 real Breps fine tessellation (`d=0.01`) | P4 0.678 s (initial 27.4 s) | **0.350 s** (wall 0.54 s) | **1.94×** over P4 (coarse preset **0.151 s**) |
| 332 Breps heavy corpus (`d=1.0`) | OCCT `BRepMesh` 94 s (P4 14.95 s) | **8.231 s** (wall 10.96 s) | **> 11×** vs OCCT; welding & stitching −87% |
| 900 Breps heavy corpus (206 MiB, `maxTri=100k`) | OCCT `BRepMesh` 249 s (P4 21.06 s) | **11.480 s** (wall 15.75 s) | **> 21×** vs OCCT; 900 lightweight set **0.168 s** |

In addition, `geom-sidecar --model --frame` provides length-prefixed **`BIOF` v1 binary frame IPC** (16-byte aligned header + compact little-endian `f32`/`u32` buffers), allowing Node/TS consumers to slice zero-copy `Float32Array` / `Uint32Array` views without JSON text serialization overhead.

## License

Dual-licensed under **`MIT OR Apache-2.0`**. See [LICENSE-MIT](LICENSE-MIT) and [LICENSE-APACHE](LICENSE-APACHE).

All code in this repository is independently implemented in pure Rust and contains no source code from OCCT or other external commercial/GPL geometry kernels. OCCT is invoked solely as an external process for differential verification benchmarks, and binary `.3dm` I/O is handled by an external C++ OpenNURBS sidecar.
