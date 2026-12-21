use std::fs;
use std::hint::black_box;
use std::path::Path;
use std::time::Instant;

#[cfg(not(feature = "rattle"))]
use libpower_gedk_app::dsp::Backend;
use libpower_gedk_app::dsp::{
    run_clarke_park_batch, run_control_loops_batch, run_grid_pipeline_batch, run_iir_filters_batch,
    run_sogi_pll_batch,
};

const WARMUP_ROUNDS: usize = 5;
const MEASURE_ROUNDS: usize = 31;

fn load_f32_bin(path: &Path) -> Vec<f32> {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    assert_eq!(
        bytes.len() % 4,
        0,
        "file length not multiple of 4: {}",
        path.display()
    );
    bytes
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect()
}

fn percentile_ns(sorted: &[u128], p: f64) -> f64 {
    let idx = ((sorted.len() - 1) as f64 * p).round() as usize;
    sorted[idx.min(sorted.len() - 1)] as f64
}

fn bench<F: FnMut()>(name: &str, samples: usize, mut f: F) {
    for _ in 0..WARMUP_ROUNDS {
        f();
    }
    let mut times_ns = Vec::with_capacity(MEASURE_ROUNDS);
    for _ in 0..MEASURE_ROUNDS {
        let t0 = Instant::now();
        f();
        times_ns.push(t0.elapsed().as_nanos());
    }
    times_ns.sort_unstable();
    let median_ns = percentile_ns(&times_ns, 0.50);
    let p99_ns = percentile_ns(&times_ns, 0.99);
    let median_ms = median_ns / 1_000_000.0;
    let ns_per_sample = median_ns / samples as f64;
    println!(
        "{name:<26} samples={samples:<6} median={median_ms:>8.4} ms  p99={:>8.4} ms  median={ns_per_sample:>8.2} ns/sample",
        p99_ns / 1_000_000.0
    );
}

fn main() {
    let oracle_inputs = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("libpower dir")
        .join("oracle")
        .join("inputs");

    #[cfg(feature = "rattle")]
    let backend_name = libpower_gedk_app::rattle::KernelSelector::active().as_str();
    #[cfg(not(feature = "rattle"))]
    let backend_name = Backend::Rust.as_str();
    println!(
        "libpower benchmark (backend={backend_name}, warmup={WARMUP_ROUNDS}, rounds={MEASURE_ROUNDS})",
    );

    // 1. Clarke/Park/IPark/IClarke roundtrip (4096 frames)
    let cp_in = load_f32_bin(&oracle_inputs.join("clarke_park_roundtrip.f32.bin"));
    let cp_frames = cp_in.len() / 5;
    let mut cp_rt = vec![0.0f32; cp_frames * 12];
    let mut cp_ai = vec![0.0f32; cp_frames * 3];
    bench("clarke_park_roundtrip", cp_frames, || {
        run_clarke_park_batch(
            black_box(&cp_in),
            black_box(&mut cp_rt),
            black_box(&mut cp_ai),
        );
    });

    // 2. SOGI-PLL grid (10000 samples)
    let pll_in = load_f32_bin(&oracle_inputs.join("sogi_pll_grid.f32.bin"));
    let mut pll_out = vec![0.0f32; pll_in.len() * 6];
    bench("sogi_pll_grid", pll_in.len(), || {
        run_sogi_pll_batch(
            black_box(&pll_in),
            50.0,
            10_000.0,
            0.02,
            0.2,
            1.414,
            black_box(&mut pll_out),
        );
    });

    // 3. Control loops (4096 frames)
    let ctrl_in = load_f32_bin(&oracle_inputs.join("control_loops.f32.bin"));
    let ctrl_frames = ctrl_in.len() / 3;
    let mut out_pi = vec![0.0f32; ctrl_frames];
    let mut out_pid = vec![0.0f32; ctrl_frames];
    let mut out_2p2z = vec![0.0f32; ctrl_frames];
    let mut out_3p3z = vec![0.0f32; ctrl_frames];
    bench("control_loops", ctrl_frames, || {
        run_control_loops_batch(
            black_box(&ctrl_in),
            black_box(&mut out_pi),
            black_box(&mut out_pid),
            black_box(&mut out_2p2z),
            black_box(&mut out_3p3z),
        );
    });

    // 4. IIR filters (4096 samples)
    let iir_in = load_f32_bin(&oracle_inputs.join("iir_filters.f32.bin"));
    let mut out_blpf = vec![0.0f32; iir_in.len()];
    let mut out_bhpf = vec![0.0f32; iir_in.len()];
    let mut out_clpf = vec![0.0f32; iir_in.len()];
    let mut out_chpf = vec![0.0f32; iir_in.len()];
    bench("iir_filters", iir_in.len(), || {
        run_iir_filters_batch(
            black_box(&iir_in),
            10_000.0,
            4000.0,
            32,
            1000.0,
            0.1,
            black_box(&mut out_blpf),
            black_box(&mut out_bhpf),
            black_box(&mut out_clpf),
            black_box(&mut out_chpf),
        );
    });

    // 5. End-to-end 65,536-sample grid pipeline
    let abc_in = load_f32_bin(&oracle_inputs.join("long_horizon_65k_abc.f32.bin"));
    let n65k = abc_in.len() / 3;
    let mut g_pll = vec![0.0f32; n65k * 6];
    let mut g_ctrl = vec![0.0f32; n65k * 4];
    let mut g_filt = vec![0.0f32; n65k * 4];
    let mut g_xform = vec![0.0f32; n65k * 6];
    bench("long_horizon_65k", n65k, || {
        let tel = run_grid_pipeline_batch(
            black_box(&abc_in),
            black_box(&mut g_pll),
            black_box(&mut g_ctrl),
            black_box(&mut g_filt),
            black_box(&mut g_xform),
        );
        black_box(tel);
    });

    // Sanity print to keep final state observable
    assert!(g_pll.iter().all(|v| v.is_finite()));
    println!("final_pll_freq_hz={:.6}", g_pll[(n65k - 1) * 6]);
}
