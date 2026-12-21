use std::f32::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};

use libpower_gedk_app::dsp::{
    run_clarke_park_batch, run_control_loops_batch, run_grid_pipeline_batch, run_iir_filters_batch,
    run_sogi_pll_batch,
};

const TWO_PI: f32 = 2.0 * PI;

fn oracle_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("libpower dir")
        .join("oracle")
}

fn load_f32_bin(rel: &str) -> Vec<f32> {
    let path = oracle_dir().join(rel);
    let bytes = fs::read(&path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    assert_eq!(bytes.len() % 4, 0, "unaligned f32 bin: {}", path.display());
    bytes
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]))
        .collect()
}

fn f32_ulp_diff(a: f32, b: f32) -> u32 {
    if a.is_nan() || b.is_nan() {
        return u32::MAX;
    }
    let to_ordered = |x: f32| -> i32 {
        let bits = x.to_bits() as i32;
        if bits < 0 { i32::MIN - bits } else { bits }
    };
    let oa = to_ordered(a);
    let ob = to_ordered(b);
    oa.wrapping_sub(ob).unsigned_abs()
}

struct ParityReport {
    count: usize,
    max_abs: f32,
    max_ulp: u32,
    bit_mismatches: usize,
    first_mismatch: Option<(usize, f32, f32, u32)>,
}

fn compare_exact(name: &str, got: &[f32], expected: &[f32]) -> ParityReport {
    assert_eq!(got.len(), expected.len(), "{name}: length mismatch");
    let mut max_abs = 0.0f32;
    let mut max_ulp = 0u32;
    let mut bit_mismatches = 0usize;
    let mut first_mismatch = None;

    for (i, (&g, &e)) in got.iter().zip(expected.iter()).enumerate() {
        assert!(g.is_finite(), "{name}[{i}]: got non-finite {g}");
        assert!(e.is_finite(), "{name}[{i}]: expected non-finite {e}");
        let abs = (g - e).abs();
        if abs > max_abs {
            max_abs = abs;
        }
        let ulp = f32_ulp_diff(g, e);
        if ulp > max_ulp {
            max_ulp = ulp;
        }
        if g.to_bits() != e.to_bits() {
            bit_mismatches += 1;
            if first_mismatch.is_none() {
                first_mismatch = Some((i, g, e, ulp));
            }
        }
    }

    println!(
        "[PARITY] {name:<28} elems={:<7} max_abs={max_abs:.3e} max_ulp={max_ulp:<4} bit_mismatch={bit_mismatches}",
        got.len()
    );
    if let Some((i, g, e, ulp)) = first_mismatch {
        println!(
            "  first diff @{i}: got={g:.9e} (0x{:08x}) exp={e:.9e} (0x{:08x}) ulp={ulp}",
            g.to_bits(),
            e.to_bits()
        );
    }

    ParityReport {
        count: got.len(),
        max_abs,
        max_ulp,
        bit_mismatches,
        first_mismatch,
    }
}

fn assert_zero_ulp(name: &str, got: &[f32], expected: &[f32]) {
    let rep = compare_exact(name, got, expected);
    assert_eq!(
        rep.max_ulp, 0,
        "{name}: expected 0 ULP parity across {} elems, got max_ulp={} max_abs={:.3e} first={:?}",
        rep.count, rep.max_ulp, rep.max_abs, rep.first_mismatch
    );
    assert_eq!(
        rep.bit_mismatches, 0,
        "{name}: expected 0 bit mismatches (including signed zero), got {} first={:?}",
        rep.bit_mismatches, rep.first_mismatch
    );
}

#[test]
fn parity_clarke_park_roundtrip() {
    let input = load_f32_bin("inputs/clarke_park_roundtrip.f32.bin");
    let exp_rt = load_f32_bin("golden/clarke_park_roundtrip.f32.bin");
    let exp_ai = load_f32_bin("golden/clarke_amp_inv.f32.bin");

    let frames = input.len() / 5;
    let mut got_rt = vec![0.0f32; frames * 12];
    let mut got_ai = vec![0.0f32; frames * 3];
    run_clarke_park_batch(&input, &mut got_rt, &mut got_ai);

    assert_zero_ulp("clarke_park_roundtrip", &got_rt, &exp_rt);
    assert_zero_ulp("clarke_amp_inv", &got_ai, &exp_ai);

    // Regime C checks from manifest
    let mut max_bal_zero = 0.0f32;
    let mut max_orth_err = 0.0f32;
    for i in 0..1024 {
        let row = &got_rt[i * 12..i * 12 + 12];
        max_bal_zero = max_bal_zero.max(row[2].abs());
        let err = (row[6] - row[0]).abs().max((row[7] - row[1]).abs());
        max_orth_err = max_orth_err.max(err);
    }
    assert!(
        max_bal_zero <= 1.5e-4,
        "balanced zero too large: {max_bal_zero}"
    );
    assert!(
        max_orth_err <= 6.2e-5,
        "park/ipark orthogonality err too large: {max_orth_err}"
    );
}

#[test]
fn parity_sogi_pll_grid() {
    let input = load_f32_bin("inputs/sogi_pll_grid.f32.bin");
    let exp = load_f32_bin("golden/sogi_pll_grid.f32.bin");

    let mut got = vec![0.0f32; input.len() * 6];
    run_sogi_pll_batch(&input, 50.0, 10_000.0, 0.02, 0.2, 1.414, &mut got);

    assert_zero_ulp("sogi_pll_grid", &got, &exp);

    let mut phase_oob = 0usize;
    for i in 0..input.len() {
        let th = got[i * 6 + 1];
        if !(0.0..TWO_PI).contains(&th) {
            phase_oob += 1;
        }
    }
    assert_eq!(phase_oob, 0, "sogi_pll_grid phase out of [0, 2pi)");
}

#[test]
fn parity_sogi_pll_silence() {
    let input = load_f32_bin("inputs/sogi_pll_silence.f32.bin");
    let exp = load_f32_bin("golden/sogi_pll_silence.f32.bin");

    let mut got = vec![0.0f32; input.len() * 6];
    run_sogi_pll_batch(&input, 50.0, 10_000.0, 0.02, 0.2, 1.414, &mut got);

    assert_zero_ulp("sogi_pll_silence", &got, &exp);
}

#[test]
fn parity_control_loops() {
    let input = load_f32_bin("inputs/control_loops.f32.bin");
    let exp_pi = load_f32_bin("golden/control_pi.f32.bin");
    let exp_pid = load_f32_bin("golden/control_pid.f32.bin");
    let exp_2p2z = load_f32_bin("golden/control_2p2z.f32.bin");
    let exp_3p3z = load_f32_bin("golden/control_3p3z.f32.bin");

    let frames = input.len() / 3;
    let mut got_pi = vec![0.0f32; frames];
    let mut got_pid = vec![0.0f32; frames];
    let mut got_2p2z = vec![0.0f32; frames];
    let mut got_3p3z = vec![0.0f32; frames];
    run_control_loops_batch(
        &input,
        &mut got_pi,
        &mut got_pid,
        &mut got_2p2z,
        &mut got_3p3z,
    );

    assert_zero_ulp("control_pi", &got_pi, &exp_pi);
    assert_zero_ulp("control_pid", &got_pid, &exp_pid);
    assert_zero_ulp("control_2p2z", &got_2p2z, &exp_2p2z);
    assert_zero_ulp("control_3p3z", &got_3p3z, &exp_3p3z);
}

#[test]
fn parity_iir_filters() {
    let input = load_f32_bin("inputs/iir_filters.f32.bin");
    let exp_blpf = load_f32_bin("golden/butterworth_lpf.f32.bin");
    let exp_bhpf = load_f32_bin("golden/butterworth_hpf.f32.bin");
    let exp_clpf = load_f32_bin("golden/chebyshev_lpf.f32.bin");
    let exp_chpf = load_f32_bin("golden/chebyshev_hpf.f32.bin");

    let n = input.len();
    let mut got_blpf = vec![0.0f32; n];
    let mut got_bhpf = vec![0.0f32; n];
    let mut got_clpf = vec![0.0f32; n];
    let mut got_chpf = vec![0.0f32; n];
    run_iir_filters_batch(
        &input,
        10_000.0,
        4000.0,
        32,
        1000.0,
        0.1,
        &mut got_blpf,
        &mut got_bhpf,
        &mut got_clpf,
        &mut got_chpf,
    );

    assert_zero_ulp("butterworth_lpf", &got_blpf, &exp_blpf);
    assert_zero_ulp("butterworth_hpf", &got_bhpf, &exp_bhpf);
    assert_zero_ulp("chebyshev_lpf", &got_clpf, &exp_clpf);
    assert_zero_ulp("chebyshev_hpf", &got_chpf, &exp_chpf);
}

#[test]
fn parity_long_horizon_65k() {
    let in_abc = load_f32_bin("inputs/long_horizon_65k_abc.f32.bin");
    let exp_pll = load_f32_bin("golden/long_horizon_65k_pll.f32.bin");
    let exp_ctrl = load_f32_bin("golden/long_horizon_65k_ctrl.f32.bin");
    let exp_filt = load_f32_bin("golden/long_horizon_65k_filt.f32.bin");
    let exp_xform = load_f32_bin("golden/long_horizon_65k_xform.f32.bin");

    let n = in_abc.len() / 3;
    let mut got_pll = vec![0.0f32; n * 6];
    let mut got_ctrl = vec![0.0f32; n * 4];
    let mut got_filt = vec![0.0f32; n * 4];
    let mut got_xform = vec![0.0f32; n * 6];
    run_grid_pipeline_batch(
        &in_abc,
        &mut got_pll,
        &mut got_ctrl,
        &mut got_filt,
        &mut got_xform,
    );

    assert_zero_ulp("long_horizon_65k_pll", &got_pll, &exp_pll);
    assert_zero_ulp("long_horizon_65k_ctrl", &got_ctrl, &exp_ctrl);
    assert_zero_ulp("long_horizon_65k_filt", &got_filt, &exp_filt);
    assert_zero_ulp("long_horizon_65k_xform", &got_xform, &exp_xform);

    let mut phase_oob = 0usize;
    for i in 0..n {
        let th = got_pll[i * 6 + 1];
        if !(0.0..TWO_PI).contains(&th) {
            phase_oob += 1;
        }
    }
    assert_eq!(phase_oob, 0, "long_horizon_65k phase out of [0, 2pi)");
}

#[test]
fn jury_stability_catches_upstream_butterworth_sign_bug() {
    // Upstream ButterworthLPF (fc=1kHz, fs=10kHz, order=4, sec 0) buggy (-) sign effective poles:
    let a1_bug = 1_779_400_900_i64;
    let a2_bug = -870_147_460_i64;
    // Corrected (+) sign convention poles:
    let a1_fix = -1_826_396_100_i64;
    let a2_fix = 846_649_700_i64;

    assert!(!libpower_gedk_app::dsp::jury_is_safe_q30(a1_bug, a2_bug));
    assert!(libpower_gedk_app::dsp::jury_is_safe_q30(a1_fix, a2_fix));
    let (pa1, pa2) = libpower_gedk_app::dsp::jury_project_q30(a1_bug, a2_bug);
    assert!(libpower_gedk_app::dsp::jury_is_safe_q30(pa1, pa2));
    assert_eq!(
        libpower_gedk_app::dsp::jury_project_q30(a1_fix, a2_fix),
        (a1_fix, a2_fix)
    );

    #[cfg(feature = "rattle")]
    {
        assert!(!libpower_gedk_app::rattle::jury_is_safe_q30(a1_bug, a2_bug));
        assert!(libpower_gedk_app::rattle::jury_is_safe_q30(a1_fix, a2_fix));
        assert_eq!(
            libpower_gedk_app::rattle::jury_project_q30(a1_bug, a2_bug),
            (pa1, pa2)
        );
        assert_eq!(
            libpower_gedk_app::rattle::jury_project_q30(a1_fix, a2_fix),
            (a1_fix, a2_fix)
        );
    }
}
