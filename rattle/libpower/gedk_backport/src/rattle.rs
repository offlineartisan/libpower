//! Opt-in Rattle FFI dispatch (`--features rattle`) controlled by `LIBPOWER_RATTLE`.
//! The default Cargo build omits this module and has zero Bazel/Rattle/CDylib dependency.

use crate::dsp::{
    ButterworthHPF, ButterworthLPF, ChebyshevHPF, ChebyshevLPF, Coefficients2p2z, Coefficients3p3z,
    GridTelemetry, SPLL,
};
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KernelSelector {
    Rust,
    Transforms,
    Control,
    PllIir,
    All,
    Opt,
}

impl KernelSelector {
    pub fn active() -> Self {
        static SELECTED: OnceLock<KernelSelector> = OnceLock::new();
        *SELECTED.get_or_init(|| match std::env::var("LIBPOWER_RATTLE").as_deref() {
            Err(std::env::VarError::NotPresent) | Ok("all") => Self::All,
            Ok("rust") => Self::Rust,
            Ok("transforms") => Self::Transforms,
            Ok("control") => Self::Control,
            Ok("pll_iir") => Self::PllIir,
            Ok("opt") => Self::Opt,
            other => panic!(
                "LIBPOWER_RATTLE must be rust, transforms, control, pll_iir, all, or opt (got {other:?})"
            ),
        })
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Rust => "rust",
            Self::Transforms => "transforms",
            Self::Control => "control",
            Self::PllIir => "pll_iir",
            Self::All => "all",
            Self::Opt => "opt",
        }
    }
}

unsafe extern "C" {
    fn libpower_transforms_clarke_park_batch(
        input: *const [f32; 5],
        input_len: usize,
        out_rt: *mut [f32; 12],
        out_rt_len: usize,
        out_ai: *mut [f32; 3],
        out_ai_len: usize,
    );

    fn libpower_opt_clarke_park_batch(
        input: *const [f32; 5],
        input_len: usize,
        out_rt: *mut [f32; 12],
        out_rt_len: usize,
        out_ai: *mut [f32; 3],
        out_ai_len: usize,
    );

    fn libpower_control_loops_batch(
        pi_state: &mut [f32; 6],
        pid_state: &mut [f32; 6],
        pid_first: &mut u32,
        c2_coeffs: &[f32; 7],
        c2_state: &mut [f32; 6],
        c3_coeffs: &[f32; 9],
        c3_state: &mut [f32; 8],
        input: *const [f32; 3],
        input_len: usize,
        out_pi: *mut f32,
        out_pi_len: usize,
        out_pid: *mut f32,
        out_pid_len: usize,
        out_2p2z: *mut f32,
        out_2p2z_len: usize,
        out_3p3z: *mut f32,
        out_3p3z_len: usize,
    );

    fn libpower_opt_control_loops_batch(
        pi_state: &mut [f32; 6],
        pid_state: &mut [f32; 6],
        pid_first: &mut u32,
        c2_coeffs: &[f32; 7],
        c2_state: &mut [f32; 6],
        c3_coeffs: &[f32; 9],
        c3_state: &mut [f32; 8],
        input: *const [f32; 3],
        input_len: usize,
        out_pi: *mut f32,
        out_pi_len: usize,
        out_pid: *mut f32,
        out_pid_len: usize,
        out_2p2z: *mut f32,
        out_2p2z_len: usize,
        out_3p3z: *mut f32,
        out_3p3z_len: usize,
    );

    fn libpower_pll_sogi_batch(
        state: &mut [f32; 15],
        v_grid: *const f32,
        v_grid_len: usize,
        out: *mut [f32; 6],
        out_len: usize,
    );

    fn libpower_opt_sogi_pll_batch(
        state: &mut [f32; 15],
        v_grid: *const f32,
        v_grid_len: usize,
        out: *mut [f32; 6],
        out_len: usize,
    );

    fn libpower_opt_sogi_pll_abc_tile(
        state: &mut [f32; 15],
        in_abc: *const [f32; 3],
        in_abc_len: usize,
        out_pll: *mut [f32; 6],
        out_pll_len: usize,
        th_out: *mut f32,
        th_out_len: usize,
    );

    fn libpower_iir_filters_batch(
        blpf: &mut [f32; 12],
        bhpf: &mut [f32; 12],
        clpf: &mut [f32; 13],
        chpf: &mut [f32; 13],
        bhpf_reset_period: usize,
        input: *const f32,
        input_len: usize,
        out_blpf: *mut f32,
        out_blpf_len: usize,
        out_bhpf: *mut f32,
        out_bhpf_len: usize,
        out_clpf: *mut f32,
        out_clpf_len: usize,
        out_chpf: *mut f32,
        out_chpf_len: usize,
    );

    fn libpower_opt_iir_filters_batch(
        blpf: &mut [f32; 12],
        bhpf: &mut [f32; 12],
        clpf: &mut [f32; 13],
        chpf: &mut [f32; 13],
        bhpf_reset_period: usize,
        input: *const f32,
        input_len: usize,
        out_blpf: *mut f32,
        out_blpf_len: usize,
        out_bhpf: *mut f32,
        out_bhpf_len: usize,
        out_clpf: *mut f32,
        out_clpf_len: usize,
        out_chpf: *mut f32,
        out_chpf_len: usize,
    );

    fn libpower_opt_grid_stage2_tile(
        in_abc: *const [f32; 3],
        in_abc_len: usize,
        st_in: *const f32,
        st_in_len: usize,
        ct_in: *const f32,
        ct_in_len: usize,
        time_state: &mut [f32; 2],
        pi_state: &mut [f32; 6],
        pid_state: &mut [f32; 6],
        pid_first: &mut u32,
        c2_coeffs: &[f32; 7],
        c2_state: &mut [f32; 6],
        c3_coeffs: &[f32; 9],
        c3_state: &mut [f32; 8],
        blpf: &mut [f32; 12],
        bhpf: &mut [f32; 12],
        clpf: &mut [f32; 13],
        chpf: &mut [f32; 13],
        bhpf_phase: &mut [usize; 2],
        out_ctrl: *mut [f32; 4],
        out_ctrl_len: usize,
        out_filt: *mut [f32; 4],
        out_filt_len: usize,
        out_xform: *mut [f32; 6],
        out_xform_len: usize,
        last_clarke: &mut [f32; 3],
    );

    fn libpower_jury_is_safe_q30(a1: i64, a2: i64) -> u32;
    fn libpower_jury_project_q30(a1: i64, a2: i64, out: &mut [i64; 2]);
}

pub fn jury_is_safe_q30(a1: i64, a2: i64) -> bool {
    // SAFETY: Pure scalar FFI call.
    unsafe { libpower_jury_is_safe_q30(a1, a2) != 0 }
}

pub fn jury_project_q30(a1: i64, a2: i64) -> (i64, i64) {
    let mut out = [0i64; 2];
    // SAFETY: `out` is a live exclusive stack array.
    unsafe { libpower_jury_project_q30(a1, a2, &mut out) };
    (out[0], out[1])
}

pub(crate) fn run_clarke_park_batch(
    input: &[f32],
    out_rt: &mut [f32],
    out_ai: &mut [f32],
    opt: bool,
) {
    let frames = input.len() / 5;
    // SAFETY: Flat f32 slices have exact stride lengths verified by caller and natural f32 alignment.
    unsafe {
        if opt {
            libpower_opt_clarke_park_batch(
                input.as_ptr().cast::<[f32; 5]>(),
                frames,
                out_rt.as_mut_ptr().cast::<[f32; 12]>(),
                frames,
                out_ai.as_mut_ptr().cast::<[f32; 3]>(),
                frames,
            );
        } else {
            libpower_transforms_clarke_park_batch(
                input.as_ptr().cast::<[f32; 5]>(),
                frames,
                out_rt.as_mut_ptr().cast::<[f32; 12]>(),
                frames,
                out_ai.as_mut_ptr().cast::<[f32; 3]>(),
                frames,
            );
        }
    }
}

pub(crate) fn run_sogi_pll_batch(
    v_grid: &[f32],
    nominal_freq: f32,
    sampling_freq: f32,
    kp: f32,
    ki: f32,
    k_sogi: f32,
    out: &mut [f32],
    opt: bool,
) {
    let n = v_grid.len();
    let mut pll = SPLL::new(nominal_freq, sampling_freq);
    pll.set_pi_gains(kp, ki);
    pll.set_sogi_gain(k_sogi);
    let mut state = pll.pack_rattle_state();
    // SAFETY: Slices are live, disjoint, and sized to `n` and `n * 6`.
    unsafe {
        if opt {
            libpower_opt_sogi_pll_batch(
                &mut state,
                v_grid.as_ptr(),
                n,
                out.as_mut_ptr().cast::<[f32; 6]>(),
                n,
            );
        } else {
            libpower_pll_sogi_batch(
                &mut state,
                v_grid.as_ptr(),
                n,
                out.as_mut_ptr().cast::<[f32; 6]>(),
                n,
            );
        }
    }
}

pub(crate) fn run_control_loops_batch(
    input: &[f32],
    out_pi: &mut [f32],
    out_pid: &mut [f32],
    out_2p2z: &mut [f32],
    out_3p3z: &mut [f32],
    opt: bool,
) {
    let frames = input.len() / 3;
    let mut pi_state = [0.5f32, 0.05, -10.0, 10.0, 0.0, 0.0];
    let mut pid_state = [2.0f32, 0.1, 0.05, 0.0, 0.0, 0.0];
    let mut pid_first = 1u32;

    let mut c2 = Coefficients2p2z::with_default_values();
    c2.min = -10.0;
    c2.max = 10.0;
    let c2_coeffs = [
        c2.coeff_b2,
        c2.coeff_b1,
        c2.coeff_b0,
        c2.coeff_a2,
        c2.coeff_a1,
        c2.min,
        c2.max,
    ];
    let mut c2_state = [0.0f32; 6];

    let mut c3 = Coefficients3p3z::with_default_values();
    c3.min = -10.0;
    c3.max = 10.0;
    let c3_coeffs = [
        c3.coeff_b3,
        c3.coeff_b2,
        c3.coeff_b1,
        c3.coeff_b0,
        c3.coeff_a3,
        c3.coeff_a2,
        c3.coeff_a1,
        c3.min,
        c3.max,
    ];
    let mut c3_state = [0.0f32; 8];

    // SAFETY: State arrays and input/output slices are live and mutually disjoint.
    unsafe {
        if opt {
            libpower_opt_control_loops_batch(
                &mut pi_state,
                &mut pid_state,
                &mut pid_first,
                &c2_coeffs,
                &mut c2_state,
                &c3_coeffs,
                &mut c3_state,
                input.as_ptr().cast::<[f32; 3]>(),
                frames,
                out_pi.as_mut_ptr(),
                frames,
                out_pid.as_mut_ptr(),
                frames,
                out_2p2z.as_mut_ptr(),
                frames,
                out_3p3z.as_mut_ptr(),
                frames,
            );
        } else {
            libpower_control_loops_batch(
                &mut pi_state,
                &mut pid_state,
                &mut pid_first,
                &c2_coeffs,
                &mut c2_state,
                &c3_coeffs,
                &mut c3_state,
                input.as_ptr().cast::<[f32; 3]>(),
                frames,
                out_pi.as_mut_ptr(),
                frames,
                out_pid.as_mut_ptr(),
                frames,
                out_2p2z.as_mut_ptr(),
                frames,
                out_3p3z.as_mut_ptr(),
                frames,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_iir_filters_batch(
    input: &[f32],
    fs: f32,
    fc_butter: f32,
    bhpf_reset_period: usize,
    fc_cheb: f32,
    cheb_eps: f32,
    out_blpf: &mut [f32],
    out_bhpf: &mut [f32],
    out_clpf: &mut [f32],
    out_chpf: &mut [f32],
    opt: bool,
) {
    const ORDER: usize = 4;
    let mut b_lpf = ButterworthLPF::<4>::new_uninit();
    b_lpf.init(ORDER, fc_butter, fs);
    let mut b_hpf = ButterworthHPF::<4>::new_uninit();
    b_hpf.init(ORDER, fc_butter, fs);
    let mut c_lpf = ChebyshevLPF::<4>::new_uninit();
    c_lpf
        .init(ORDER, cheb_eps, fs, fc_cheb)
        .expect("ChebyshevLPF init");
    let mut c_hpf = ChebyshevHPF::<4>::new_uninit();
    c_hpf
        .init(ORDER, cheb_eps, fs, fc_cheb)
        .expect("ChebyshevHPF init");

    let mut bl = b_lpf.pack_rattle_2sec();
    let mut bh = b_hpf.pack_rattle_2sec();
    let mut cl = c_lpf.pack_rattle_2sec();
    let mut ch = c_hpf.pack_rattle_2sec();
    let n = input.len();

    // SAFETY: All state arrays and slices are live and mutually disjoint.
    unsafe {
        if opt {
            libpower_opt_iir_filters_batch(
                &mut bl,
                &mut bh,
                &mut cl,
                &mut ch,
                bhpf_reset_period,
                input.as_ptr(),
                n,
                out_blpf.as_mut_ptr(),
                n,
                out_bhpf.as_mut_ptr(),
                n,
                out_clpf.as_mut_ptr(),
                n,
                out_chpf.as_mut_ptr(),
                n,
            );
        } else {
            libpower_iir_filters_batch(
                &mut bl,
                &mut bh,
                &mut cl,
                &mut ch,
                bhpf_reset_period,
                input.as_ptr(),
                n,
                out_blpf.as_mut_ptr(),
                n,
                out_bhpf.as_mut_ptr(),
                n,
                out_clpf.as_mut_ptr(),
                n,
                out_chpf.as_mut_ptr(),
                n,
            );
        }
    }
}

pub(crate) fn run_grid_pipeline_batch_opt(
    in_abc: &[f32],
    out_pll: &mut [f32],
    out_ctrl: &mut [f32],
    out_filt: &mut [f32],
    out_xform: &mut [f32],
) -> GridTelemetry {
    const FS: f32 = 10_000.0;
    const F_NOM: f32 = 50.0;
    const KP_PLL: f32 = 0.02;
    const KI_PLL: f32 = 0.2;
    const K_SOGI: f32 = 1.414;
    const FC_CHEB: f32 = 1000.0;
    const FC_BUTTER: f32 = 4000.0;
    const BHPF_RESET_PERIOD: usize = 32;
    const ORDER: usize = 4;
    const EPS: f32 = 0.1;

    let n = in_abc.len() / 3;
    if n == 0 {
        return GridTelemetry::default();
    }

    let mut pll = SPLL::new(F_NOM, FS);
    pll.set_pi_gains(KP_PLL, KI_PLL);
    pll.set_sogi_gain(K_SOGI);
    let mut pll_state = pll.pack_rattle_state();

    let mut pi_state = [0.5f32, 0.05, -10.0, 10.0, 0.0, 0.0];
    let mut pid_state = [1.5f32, 0.05, 0.01, 0.0, 0.0, 0.0];
    let mut pid_first = 1u32;

    let mut c2 = Coefficients2p2z::with_default_values();
    c2.min = -10.0;
    c2.max = 10.0;
    let c2_coeffs = [
        c2.coeff_b2,
        c2.coeff_b1,
        c2.coeff_b0,
        c2.coeff_a2,
        c2.coeff_a1,
        c2.min,
        c2.max,
    ];
    let mut c2_state = [0.0f32; 6];

    let mut c3 = Coefficients3p3z::with_default_values();
    c3.min = -10.0;
    c3.max = 10.0;
    let c3_coeffs = [
        c3.coeff_b3,
        c3.coeff_b2,
        c3.coeff_b1,
        c3.coeff_b0,
        c3.coeff_a3,
        c3.coeff_a2,
        c3.coeff_a1,
        c3.min,
        c3.max,
    ];
    let mut c3_state = [0.0f32; 8];

    let mut b_lpf = ButterworthLPF::<4>::new_uninit();
    b_lpf.init(ORDER, FC_BUTTER, FS);
    let mut b_hpf = ButterworthHPF::<4>::new_uninit();
    b_hpf.init(ORDER, FC_BUTTER, FS);
    let mut c_lpf = ChebyshevLPF::<4>::new_uninit();
    c_lpf
        .init(ORDER, EPS, FS, FC_CHEB)
        .expect("ChebyshevLPF init");
    let mut c_hpf = ChebyshevHPF::<4>::new_uninit();
    c_hpf
        .init(ORDER, EPS, FS, FC_CHEB)
        .expect("ChebyshevHPF init");

    let mut bl = b_lpf.pack_rattle_2sec();
    let mut bh = b_hpf.pack_rattle_2sec();
    let mut cl = c_lpf.pack_rattle_2sec();
    let mut ch = c_hpf.pack_rattle_2sec();
    let mut bhpf_phase = [0usize, BHPF_RESET_PERIOD];
    let mut time_state = [0.0f32, 1.0 / FS];
    let mut last_clarke = [0.0f32; 3];

    // L1-resident tile buffers (512 * 3 * 4B = 6 KiB on stack, zero heap allocation).
    const TILE: usize = 512;
    let mut th_buf = [0.0f32; TILE];
    let mut st_buf = [0.0f32; TILE];
    let mut ct_buf = [0.0f32; TILE];

    let mut start = 0usize;
    while start < n {
        let len = (n - start).min(TILE);

        // SAFETY: All slices are in-bounds, disjoint, and aligned for f32 arrays.
        unsafe {
            libpower_opt_sogi_pll_abc_tile(
                &mut pll_state,
                in_abc.as_ptr().add(start * 3).cast::<[f32; 3]>(),
                len,
                out_pll.as_mut_ptr().add(start * 6).cast::<[f32; 6]>(),
                len,
                th_buf.as_mut_ptr(),
                len,
            );
        }

        // Exact platform libm sinf/cosf (matches oracle `th.sin()`/`th.cos()` 0 ULP).
        for k in 0..len {
            let th = th_buf[k];
            st_buf[k] = th.sin();
            ct_buf[k] = th.cos();
        }

        // SAFETY: All slices are in-bounds, disjoint, and aligned for f32 arrays.
        unsafe {
            libpower_opt_grid_stage2_tile(
                in_abc.as_ptr().add(start * 3).cast::<[f32; 3]>(),
                len,
                st_buf.as_ptr(),
                len,
                ct_buf.as_ptr(),
                len,
                &mut time_state,
                &mut pi_state,
                &mut pid_state,
                &mut pid_first,
                &c2_coeffs,
                &mut c2_state,
                &c3_coeffs,
                &mut c3_state,
                &mut bl,
                &mut bh,
                &mut cl,
                &mut ch,
                &mut bhpf_phase,
                out_ctrl.as_mut_ptr().add(start * 4).cast::<[f32; 4]>(),
                len,
                out_filt.as_mut_ptr().add(start * 4).cast::<[f32; 4]>(),
                len,
                out_xform.as_mut_ptr().add(start * 6).cast::<[f32; 6]>(),
                len,
                &mut last_clarke,
            );
        }

        start += len;
    }

    let last_xf = &out_xform[(n - 1) * 6..(n - 1) * 6 + 6];
    GridTelemetry {
        pll_frequency_hz: pll_state[9],
        pll_phase_rad: pll_state[8],
        pll_omega_rads: pll_state[10],
        pll_phase_error: pll_state[13],
        clarke_alpha: last_clarke[0],
        clarke_beta: last_clarke[1],
        clarke_zero: last_clarke[2],
        park_d: last_xf[0],
        park_q: last_xf[1],
    }
}
