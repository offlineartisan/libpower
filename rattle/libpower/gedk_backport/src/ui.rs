//! Lightweight GEDK telemetry view for `libpower`.

use gedk::prelude::*;

use crate::dsp::{Backend, GridTelemetry};

/// Renders PLL frequency/phase, Clarke/Park telemetry, and active compute backend.
pub struct PowerTelemetryView {
    pub telemetry: GridTelemetry,
    pub backend: Backend,
}

impl PowerTelemetryView {
    pub fn new(telemetry: GridTelemetry, backend: Backend) -> Self {
        Self { telemetry, backend }
    }
}

impl Render for PowerTelemetryView {
    fn render(&mut self, _window: &mut Window, _cx: &mut Context<Self>) -> impl IntoElement {
        let t = self.telemetry;
        div()
            .size_full()
            .flex()
            .flex_col()
            .gap(px(12.0))
            .p(px(16.0))
            .bg(rgb(0x16181d))
            .text_color(white())
            .child(format!(
                "libpower GEDK — backend: {}",
                self.backend.as_str()
            ))
            .child(
                div()
                    .flex()
                    .flex_col()
                    .gap(px(4.0))
                    .child(format!("PLL freq:  {:.4} Hz", t.pll_frequency_hz))
                    .child(format!("PLL phase: {:.4} rad", t.pll_phase_rad))
                    .child(format!("PLL omega: {:.4} rad/s", t.pll_omega_rads))
                    .child(format!("PLL error: {:.6}", t.pll_phase_error)),
            )
            .child(
                div()
                    .flex()
                    .flex_col()
                    .gap(px(4.0))
                    .child(format!("Clarke alpha: {:.5}", t.clarke_alpha))
                    .child(format!("Clarke beta:  {:.5}", t.clarke_beta))
                    .child(format!("Clarke zero:  {:.5}", t.clarke_zero))
                    .child(format!("Park d:       {:.5}", t.park_d))
                    .child(format!("Park q:       {:.5}", t.park_q)),
            )
    }
}
