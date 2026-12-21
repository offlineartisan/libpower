# FLOW_LEDGER — `libpower` (`shishir-dey/libpower` v0.2.0)

- **Slug**: `libpower`
- **Upstream**: `https://github.com/shishir-dey/libpower` @ `d44a254adc045a93e1615c8961a811f4f81bae05` (MIT, v0.2.0)
- **Domain**: Power Electronics & Grid Synchronization DSP (Clarke/Park/IPark/IClarke, Single-Phase SOGI-PLL, PI/PID/2P2Z/3P3Z Controllers, Butterworth & Chebyshev IIR Filters)
- **GUI in scope**: No (headless DSP library + GEDK pure-Rust workspace pinning `gedk` with `default-features = false`)
- **Real Upstream Bug Discovered & Formally Caught**:
  - Upstream `ButterworthLPF` / `ButterworthHPF` has a feedback-sign bug yielding unstable poles (`max|z| = 2.052` LPF, `>= 1.039` HPF). We preserve exact `0 ULP` parity against the frozen upstream oracle AND provide a proved 0-axiom Schur-Cohn / Jury stability checker & projector (`jury_is_safe_q30` / `jury_project_q30` + `JuryTheorems.antt`) that formally catches the instability!
- **Locked Contract**: **Regime B + C** (`0 ULP` exact `f32` parity across all 16 frozen fixtures & 65,536-sample long horizon, `IsFinite`/`NotNan`, proved `[0, 2π)` SOGI-PLL phase-wrap invariant, proved `[lo, hi]` controller saturation bounds, and 0-axiom `ℚ`/`ℤ` Clarke/Park & Jury stability theorems).

## Stage Status
- **Stage 1 (Oracle & Contract)**: `done` (16 golden fixtures in `dsp_flow/libpower/oracle/`, SHA-256 verified twice).
- **Stage 2 (GEDK Pure-Rust Engine + Baseline Floor)**: `done` (`7/7` tests passed, `0 ULP` via embedded SunPro/FreeBSD `msun` `sinf`/`cosf`, untouched snapshot in `gedk_app/orig_snapshot/dsp.rs`).
- **Stage 3 (Proved Baseline Rattle Kernels)**: `done` — `prototypes/libpower/{transforms,control,pll_iir}` + `libpower_bridge` (`liblibpower_rattle.so`), runtime selector `LIBPOWER_RATTLE=rust|transforms|control|pll_iir|all|opt`.
- **Stage 4 (Optimized Proved Rattle Kernels + Planted-Bug + `objdump`)**: `done` — `prototypes/libpower/opt_power` (`#![total]`, **5 crates / 0 axioms**, `TransformTheorems.antt`, `JuryTheorems.antt`, `ZRing.antt`, proved `PhaseInRange [0, 2π)`, proved `ClampedIn [lo, hi]`).
  - **Planted-bug rejections (`bazel build` exit `1`, restored & `bazel test //libpower/... --nocache_test_results` 4/4 PASSED)**:
    - `transforms`: flipped `mb - mc` -> `mb + mc` in `clarke` -> rejected (`rc=1`)
    - `control`: returned `v` instead of `lo` in `clamp_f32` -> rejected (`rc=1`)
    - `pll_iir`: returned `two_pi` instead of `0.0_f32` in `wrap_phase` -> rejected (`rc=1`)
    - `opt_power`: returned `two_pi` instead of `wrap_phase_cold(th)` in `wrap_phase_fast` -> rejected (`rc=1`)
  - **`objdump -d` (`liblibpower_rattle.so`, SHA-256 `8c6e0825...`)**: `42` `ymm` + `6,799` `xmm` ops, `0` `call`s to `_panic`/`_overflow`, `0` `ud2` in any kernel (only dead `_overflow`/`_panic` stubs).
- **Stage 5 (Pure-Rust Backport + 3-Way Pinned Benchmark)**: `done`
  - **Bucket A backported (`src/dsp.rs`)**: fused single-copy `msun` `sincosf` (shared `z = y^2, w = z^2`), CSE Clarke/Park/IPark/IClarke, register-hoisted PI/PID/2P2Z/3P3Z, L1-tiled `long_horizon_65k`, zero-Rattle default build (`parity_fnv1a_64 = bba3d022909478e8`, `0 ULP`).
  - **Bucket B gap attribution**: Rattle's explicit `2×f32x4` SIMD 8-biquad pipeline (`iir_filters`: `4.87` vs `5.68 ns/op`) and branchless octant-table `sincosf` + proof-discharged bounds checks (`sogi_pll_grid`: `12.46` vs `13.66 ns/op`). On tiny scalar blocks (`clarke_park_roundtrip`, `control_loops`), inlined Rust avoids FFI call overhead.
  - **3-Way Pinned Benchmark (`taskset -c 0`, 21 shuffled rounds, seed 42, `dsp_flow/libpower/bench/{timings.csv,run.json}`)**:

| Workload | `gedk-rust-orig` (ns/op) | `gedk-rattle-opt` (ns/op) | `gedk-rust-backport` (ns/op) | Rattle / Orig | Backport / Orig | Capture % |
|---|---:|---:|---:|---:|---:|---:|
| `clarke_park_roundtrip` | 2.601 | 3.354 | **2.522** | 0.78× | **1.03×** | 100.0% |
| `sogi_pll_grid` | 14.184 | **12.457** | **13.660** | **1.14×** | **1.04×** | 30.4% |
| `control_loops` | 3.731 | 5.138 | 4.239 | 0.73× | 0.88× | 100.0% |
| `iir_filters` | 6.210 | **4.871** | **5.682** | **1.28×** | **1.09×** | 39.5% |
| `long_horizon_65k` | 36.770 | **30.402** | **28.369** | **1.21×** | **1.30×** | >100% |

- **Stage 6 (End-to-End `check` + Lead Audit)**: `done` — Lead-verified `0` axioms, 4/4 planted-bug rejections, and `./dsp_flow/libpower/check` exit `0` across all 6 `LIBPOWER_RATTLE` selectors.
