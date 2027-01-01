pub mod butterworth_hpf_test;
pub mod butterworth_lpf_test;
pub mod chebyshev_hpf_test;
pub mod chebyshev_lpf_test;

#[test]
fn butterworth_half_power_at_cutoff() {
    use core::f32::consts::FRAC_1_SQRT_2 as S;
    use libpower::filter::{butterworth_hpf::ButterworthHPF, butterworth_lpf::ButterworthLPF};

    // One period at fs / 8. Compare power so the phase shift does not matter.
    let period = [0.0, S, 1.0, S, 0.0, -S, -1.0, -S];
    for order in [2, 4, 6, 8] {
        let mut low = ButterworthLPF::<4>::new_uninit();
        let mut high = ButterworthHPF::<4>::new_uninit();
        low.init(order, 1000.0, 8000.0);
        high.init(order, 1000.0, 8000.0);

        for x in period.into_iter().cycle().take(256) {
            low.process(x);
            high.process(x);
        }
        let input = period.iter().map(|x| x * x).sum::<f32>();
        let lp = period
            .into_iter()
            .map(|x| low.process(x).powi(2))
            .sum::<f32>();
        let hp = period
            .into_iter()
            .map(|x| high.process(x).powi(2))
            .sum::<f32>();
        assert!((lp / input - 0.5).abs() < 1e-4, "LPF order {order}");
        assert!((hp / input - 0.5).abs() < 1e-4, "HPF order {order}");
    }
}
