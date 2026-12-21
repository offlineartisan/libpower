//! Pure-Rust port of the frozen `libpower` 0.2.0 DSP kernels.
//!
//! Zero external dependencies (`core`/`std` only). Preserves upstream arithmetic
//! order and documented quirks for exact oracle parity across Regime B+C.

use core::cmp::{max, min};
use core::f32::consts::PI;

/// Pure-Rust `f32` elementary math matching `libm` 0.2.16 / FreeBSD `msun` bit-for-bit.
///
/// Derived from SunPro / FreeBSD `msun` (`s_sinf.c`, `s_cosf.c`, `s_tanf.c`, `k_sinf.c`,
/// `k_cosf.c`, `k_tan.c`, `e_rem_pio2f.c`, `e_logf.c`, `e_expf.c`, `s_expm1f.c`).
///
/// Copyright (C) 1993, 2004 by Sun Microsystems, Inc. All rights reserved.
/// Developed at SunPro, a Sun Microsystems, Inc. business.
/// Permission to use, copy, modify, and distribute this software is freely granted,
/// provided that this notice is preserved.
mod libm_exact {
    use core::f64::consts::FRAC_PI_2;

    const S1_PIO2: f64 = 1.0 * FRAC_PI_2;
    const S2_PIO2: f64 = 2.0 * FRAC_PI_2;
    const S3_PIO2: f64 = 3.0 * FRAC_PI_2;
    const S4_PIO2: f64 = 4.0 * FRAC_PI_2;

    const S1: f64 = -0.166666666416265235595;
    const S2: f64 = 0.0083333293858894631756;
    const S3: f64 = -0.000198393348360966317347;
    const S4: f64 = 0.0000027183114939898219064;

    const C0: f64 = -0.499999997251031003120;
    const C1: f64 = 0.0416666233237390631894;
    const C2: f64 = -0.00138867637746099294692;
    const C3: f64 = 0.0000243904487962774090654;

    const T: [f64; 6] = [
        0.333331395030791399758,
        0.133392002712976742718,
        0.0533812378445670393523,
        0.0245283181166547278873,
        0.00297435743359967304927,
        0.00946564784943673166728,
    ];

    const TOINT: f64 = 1.5 / f64::EPSILON;
    const INV_PIO2: f64 = 6.36619772367581382433e-01;
    const PIO2_1: f64 = 1.57079631090164184570e+00;
    const PIO2_1T: f64 = 1.58932547735281966916e-08;

    #[inline(always)]
    fn k_sinf(x: f64) -> f32 {
        let z = x * x;
        let w = z * z;
        let r = S3 + z * S4;
        let s = z * x;
        ((x + s * (S1 + z * S2)) + s * w * r) as f32
    }

    #[inline(always)]
    fn k_cosf(x: f64) -> f32 {
        let z = x * x;
        let w = z * z;
        let r = C2 + z * C3;
        (((1.0 + z * C0) + w * C1) + (w * z) * r) as f32
    }

    #[inline(always)]
    fn k_tanf(x: f64, odd: bool) -> f32 {
        let z = x * x;
        let mut r = T[4] + z * T[5];
        let t = T[2] + z * T[3];
        let w = z * z;
        let s = z * x;
        let u = T[0] + z * T[1];
        r = (x + s * u) + (s * w) * (t + w * r);
        (if odd { -1.0 / r } else { r }) as f32
    }

    #[inline(always)]
    fn rem_pio2f_medium(x: f32) -> (i32, f64) {
        let x64 = x as f64;
        let tmp = x64 * INV_PIO2 + TOINT;
        let f_n = tmp - TOINT;
        (f_n as i32, x64 - f_n * PIO2_1 - f_n * PIO2_1T)
    }

    #[inline(always)]
    fn k_sincosf(y: f64) -> (f32, f32) {
        let z = y * y;
        let w = z * z;
        let wz = w * z;
        let s = z * y;

        let sr = S3 + z * S4;
        let cr = C2 + z * C3;

        let sv = ((y + s * (S1 + z * S2)) + (s * w) * sr) as f32;
        let cv = (((1.0 + z * C0) + w * C1) + wz * cr) as f32;
        (sv, cv)
    }

    /// Single-copy fused bit-exact `msun` `(sinf(theta), cosf(theta))` for `theta in [0, 2*pi)`.
    #[inline(always)]
    pub fn sincosf_pos(theta: f32) -> (f32, f32) {
        let ix = theta.to_bits() & 0x7fff_ffff;
        if ix < 0x3980_0000 {
            return (theta, 1.0);
        }
        let x64 = theta as f64;
        let (y, q): (f64, u32) = if ix <= 0x3f49_0fda {
            (x64, 0)
        } else if ix <= 0x4016_cbe3 {
            (x64 - S1_PIO2, 1)
        } else if ix <= 0x407b_53d1 {
            (x64 - S2_PIO2, 2)
        } else if ix <= 0x40af_eddf {
            (x64 - S3_PIO2, 3)
        } else if ix <= 0x40e2_31d5 {
            (x64 - S4_PIO2, 0)
        } else {
            return (sinf(theta), cosf(theta));
        };
        let (sv, cv) = k_sincosf(y);
        let (a, b) = if (q & 1) != 0 { (cv, sv) } else { (sv, cv) };
        let sin_flip = (q & 2) << 30;
        let cos_flip = ((q ^ (q >> 1)) & 1) << 31;
        (
            f32::from_bits(a.to_bits() ^ sin_flip),
            f32::from_bits(b.to_bits() ^ cos_flip),
        )
    }

    pub fn sinf(x: f32) -> f32 {
        let x64 = x as f64;
        let mut ix = x.to_bits();
        let sign = (ix >> 31) != 0;
        ix &= 0x7fff_ffff;

        if ix <= 0x3f49_0fda {
            if ix < 0x3980_0000 {
                return x;
            }
            return k_sinf(x64);
        }
        if ix <= 0x407b_53d1 {
            if ix <= 0x4016_cbe3 {
                return if sign {
                    -k_cosf(x64 + S1_PIO2)
                } else {
                    k_cosf(x64 - S1_PIO2)
                };
            }
            return k_sinf(if sign {
                -(x64 + S2_PIO2)
            } else {
                -(x64 - S2_PIO2)
            });
        }
        if ix <= 0x40e2_31d5 {
            if ix <= 0x40af_eddf {
                return if sign {
                    k_cosf(x64 + S3_PIO2)
                } else {
                    -k_cosf(x64 - S3_PIO2)
                };
            }
            return k_sinf(if sign { x64 + S4_PIO2 } else { x64 - S4_PIO2 });
        }
        if ix >= 0x7f80_0000 {
            return x - x;
        }
        if ix < 0x4dc9_0fdb {
            let (n, y) = rem_pio2f_medium(x);
            return match n & 3 {
                0 => k_sinf(y),
                1 => k_cosf(y),
                2 => k_sinf(-y),
                _ => -k_cosf(y),
            };
        }
        x.sin()
    }

    pub fn cosf(x: f32) -> f32 {
        let x64 = x as f64;
        let mut ix = x.to_bits();
        let sign = (ix >> 31) != 0;
        ix &= 0x7fff_ffff;

        if ix <= 0x3f49_0fda {
            if ix < 0x3980_0000 {
                return 1.0;
            }
            return k_cosf(x64);
        }
        if ix <= 0x407b_53d1 {
            if ix > 0x4016_cbe3 {
                return -k_cosf(if sign { x64 + S2_PIO2 } else { x64 - S2_PIO2 });
            } else if sign {
                return k_sinf(x64 + S1_PIO2);
            } else {
                return k_sinf(S1_PIO2 - x64);
            }
        }
        if ix <= 0x40e2_31d5 {
            if ix > 0x40af_eddf {
                return k_cosf(if sign { x64 + S4_PIO2 } else { x64 - S4_PIO2 });
            } else if sign {
                return k_sinf(-x64 - S3_PIO2);
            } else {
                return k_sinf(x64 - S3_PIO2);
            }
        }
        if ix >= 0x7f80_0000 {
            return x - x;
        }
        if ix < 0x4dc9_0fdb {
            let (n, y) = rem_pio2f_medium(x);
            return match n & 3 {
                0 => k_cosf(y),
                1 => k_sinf(-y),
                2 => -k_cosf(y),
                _ => k_sinf(y),
            };
        }
        x.cos()
    }

    pub fn tanf(x: f32) -> f32 {
        let x64 = x as f64;
        let mut ix = x.to_bits();
        let sign = (ix >> 31) != 0;
        ix &= 0x7fff_ffff;

        if ix <= 0x3f49_0fda {
            if ix < 0x3980_0000 {
                return x;
            }
            return k_tanf(x64, false);
        }
        if ix <= 0x407b_53d1 {
            if ix <= 0x4016_cbe3 {
                return k_tanf(if sign { x64 + S1_PIO2 } else { x64 - S1_PIO2 }, true);
            } else {
                return k_tanf(if sign { x64 + S2_PIO2 } else { x64 - S2_PIO2 }, false);
            }
        }
        if ix <= 0x40e2_31d5 {
            if ix <= 0x40af_eddf {
                return k_tanf(if sign { x64 + S3_PIO2 } else { x64 - S3_PIO2 }, true);
            } else {
                return k_tanf(if sign { x64 + S4_PIO2 } else { x64 - S4_PIO2 }, false);
            }
        }
        if ix >= 0x7f80_0000 {
            return x - x;
        }
        if ix < 0x4dc9_0fdb {
            let (n, y) = rem_pio2f_medium(x);
            return k_tanf(y, n & 1 != 0);
        }
        x.tan()
    }

    pub fn logf(mut x: f32) -> f32 {
        const LN2_HI: f32 = 6.9313812256e-01;
        const LN2_LO: f32 = 9.0580006145e-06;
        const LG1: f32 = 0.66666662693;
        const LG2: f32 = 0.40000972152;
        const LG3: f32 = 0.28498786688;
        const LG4: f32 = 0.24279078841;

        let x1p25 = f32::from_bits(0x4c00_0000);
        let mut ix = x.to_bits();
        let mut k = 0i32;

        if (ix < 0x0080_0000) || ((ix >> 31) != 0) {
            if ix << 1 == 0 {
                return -1.0 / (x * x);
            }
            if (ix >> 31) != 0 {
                return (x - x) / 0.0;
            }
            k -= 25;
            x *= x1p25;
            ix = x.to_bits();
        } else if ix >= 0x7f80_0000 {
            return x;
        } else if ix == 0x3f80_0000 {
            return 0.0;
        }

        ix += 0x3f80_0000 - 0x3f35_04f3;
        k += ((ix >> 23) as i32) - 0x7f;
        ix = (ix & 0x007f_ffff) + 0x3f35_04f3;
        x = f32::from_bits(ix);

        let f = x - 1.0;
        let s = f / (2.0 + f);
        let z = s * s;
        let w = z * z;
        let t1 = w * (LG2 + w * LG4);
        let t2 = z * (LG1 + w * LG3);
        let r = t2 + t1;
        let hfsq = 0.5 * f * f;
        let dk = k as f32;
        s * (hfsq + r) + dk * LN2_LO - hfsq + f + dk * LN2_HI
    }

    fn scalbnf(mut x: f32, mut n: i32) -> f32 {
        let x1p127 = f32::from_bits(0x7f00_0000);
        let x1p_126 = f32::from_bits(0x0080_0000);
        let x1p24 = f32::from_bits(0x4b80_0000);
        if n > 127 {
            x *= x1p127;
            n -= 127;
            if n > 127 {
                x *= x1p127;
                n -= 127;
                if n > 127 {
                    n = 127;
                }
            }
        } else if n < -126 {
            x *= x1p_126 * x1p24;
            n += 126 - 24;
            if n < -126 {
                x *= x1p_126 * x1p24;
                n += 126 - 24;
                if n < -126 {
                    n = -126;
                }
            }
        }
        x * f32::from_bits(((0x7f + n) as u32) << 23)
    }

    fn expf(mut x: f32) -> f32 {
        const HALF: [f32; 2] = [0.5, -0.5];
        const LN2_HI: f32 = 6.9314575195e-01;
        const LN2_LO: f32 = 1.4286067653e-06;
        const INV_LN2: f32 = 1.4426950216e+00;
        const P1: f32 = 1.6666625440e-1;
        const P2: f32 = -2.7667332906e-3;

        let x1p127 = f32::from_bits(0x7f00_0000);
        let mut hx = x.to_bits();
        let sign = (hx >> 31) as i32;
        let signb = sign != 0;
        hx &= 0x7fff_ffff;

        if hx >= 0x42ae_ac50 {
            if hx > 0x7f80_0000 {
                return x;
            }
            if hx >= 0x42b1_7218 && !signb {
                x *= x1p127;
                return x;
            }
            if signb && hx >= 0x42cf_f1b5 {
                return 0.0;
            }
        }

        let (k, hi, lo) = if hx > 0x3eb1_7218 {
            let k = if hx > 0x3f85_1592 {
                (INV_LN2 * x + HALF[sign as usize]) as i32
            } else {
                1 - sign - sign
            };
            let kf = k as f32;
            let hi = x - kf * LN2_HI;
            let lo = kf * LN2_LO;
            x = hi - lo;
            (k, hi, lo)
        } else if hx > 0x3900_0000 {
            (0, x, 0.0)
        } else {
            return 1.0 + x;
        };

        let xx = x * x;
        let c = x - xx * (P1 + xx * P2);
        let y = 1.0 + (x * c / (2.0 - c) - lo + hi);
        if k == 0 { y } else { scalbnf(y, k) }
    }

    fn expm1f(mut x: f32) -> f32 {
        const LN2_HI: f32 = 6.9313812256e-01;
        const LN2_LO: f32 = 9.0580006145e-06;
        const INV_LN2: f32 = 1.4426950216e+00;
        const Q1: f32 = -3.3333212137e-2;
        const Q2: f32 = 1.5807170421e-3;

        let x1p127 = f32::from_bits(0x7f00_0000);
        let mut hx = x.to_bits();
        let sign = (hx >> 31) != 0;
        hx &= 0x7fff_ffff;

        if hx >= 0x4195_b844 {
            if hx > 0x7f80_0000 {
                return x;
            }
            if sign {
                return -1.0;
            }
            if hx > 0x42b1_7217 {
                x *= x1p127;
                return x;
            }
        }

        let k: i32;
        let hi: f32;
        let lo: f32;
        let mut c = 0.0f32;
        if hx > 0x3eb1_7218 {
            if hx < 0x3f85_1592 {
                if !sign {
                    hi = x - LN2_HI;
                    lo = LN2_LO;
                    k = 1;
                } else {
                    hi = x + LN2_HI;
                    lo = -LN2_LO;
                    k = -1;
                }
            } else {
                k = (INV_LN2 * x + if sign { -0.5 } else { 0.5 }) as i32;
                let t = k as f32;
                hi = x - t * LN2_HI;
                lo = t * LN2_LO;
            }
            x = hi - lo;
            c = (hi - x) - lo;
        } else if hx < 0x3300_0000 {
            return x;
        } else {
            k = 0;
        }

        let hfx = 0.5 * x;
        let hxs = x * hfx;
        let r1 = 1.0 + hxs * (Q1 + hxs * Q2);
        let t = 3.0 - r1 * hfx;
        let mut e = hxs * ((r1 - t) / (6.0 - x * t));
        if k == 0 {
            return x - (x * e - hxs);
        }
        e = x * (e - c) - c;
        e -= hxs;
        if k == -1 {
            return 0.5 * (x - e) - 0.5;
        }
        if k == 1 {
            if x < -0.25 {
                return -2.0 * (e - (x + 0.5));
            }
            return 1.0 + 2.0 * (x - e);
        }
        let twopk = f32::from_bits(((0x7f + k) << 23) as u32);
        if !(0..=56).contains(&k) {
            let mut y = x - e + 1.0;
            if k == 128 {
                y = y * 2.0 * x1p127;
            } else {
                y *= twopk;
            }
            return y - 1.0;
        }
        let uf = f32::from_bits(((0x7f - k) << 23) as u32);
        if k < 23 {
            (x - e + (1.0 - uf)) * twopk
        } else {
            (x - (e + uf) + 1.0) * twopk
        }
    }

    fn k_expo2f(x: f32) -> f32 {
        const K: i32 = 235;
        let k_ln2 = f32::from_bits(0x4322_e3bc);
        let scale = f32::from_bits(((0x7f + K / 2) as u32) << 23);
        expf(x - k_ln2) * scale * scale
    }

    pub fn sinhf(x: f32) -> f32 {
        let mut h = 0.5f32;
        let mut ix = x.to_bits();
        if (ix >> 31) != 0 {
            h = -h;
        }
        ix &= 0x7fff_ffff;
        let absx = f32::from_bits(ix);
        if ix < 0x42b1_7217 {
            let t = expm1f(absx);
            if ix < 0x3f80_0000 {
                if ix < (0x3f80_0000 - (12 << 23)) {
                    return x;
                }
                return h * (2.0 * t - t * t / (t + 1.0));
            }
            return h * (t + t / (t + 1.0));
        }
        2.0 * h * k_expo2f(absx)
    }

    pub fn coshf(mut x: f32) -> f32 {
        let mut ix = x.to_bits();
        ix &= 0x7fff_ffff;
        x = f32::from_bits(ix);
        if ix < 0x3f31_7217 {
            if ix < (0x3f80_0000 - (12 << 23)) {
                return 1.0;
            }
            let t = expm1f(x);
            return 1.0 + t * t / (2.0 * (1.0 + t));
        }
        if ix < 0x42b1_7217 {
            let t = expf(x);
            return 0.5 * (t + 1.0 / t);
        }
        k_expo2f(x)
    }
}

/// Active compute backend identifier.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Backend {
    /// Pure-Rust scalar baseline implementation.
    Rust,
}

impl Backend {
    pub const fn as_str(self) -> &'static str {
        match self {
            Backend::Rust => "rust",
        }
    }
}

// ============================================================================
// Transforms: Clarke, Park, IPark, IClarke
// ============================================================================

/// Result structure for Clarke transformation calculations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClarkeResult {
    pub alpha: f32,
    pub beta: f32,
    pub zero: f32,
}

/// Three-phase to two-phase Clarke transformation (abc -> alpha/beta/zero).
#[derive(Debug, Clone)]
pub struct Clarke {
    a: f32,
    b: f32,
    c: f32,
    alpha: f32,
    beta: f32,
    zero: f32,
}

impl Clarke {
    pub fn new(alpha: f32, beta: f32) -> Clarke {
        Clarke {
            a: 0.0,
            b: 0.0,
            c: 0.0,
            alpha,
            beta,
            zero: 0.0,
        }
    }

    pub fn set_inputs(&mut self, a: f32, b: f32, c: f32) {
        self.a = a;
        self.b = b;
        self.c = c;
    }

    pub fn get_a(&self) -> f32 {
        self.a
    }

    pub fn get_b(&self) -> f32 {
        self.b
    }

    pub fn get_c(&self) -> f32 {
        self.c
    }

    pub fn get_alpha(&self) -> f32 {
        self.alpha
    }

    pub fn get_beta(&self) -> f32 {
        self.beta
    }

    pub fn get_zero(&self) -> f32 {
        self.zero
    }

    pub fn calculate_stateful(&mut self) {
        const TWO_THIRDS: f32 = 2.0 / 3.0;
        const SQRT3_OVER_2: f32 = 0.8660254037844387;
        const ONE_THIRD: f32 = 1.0 / 3.0;

        self.alpha = TWO_THIRDS * (self.a - 0.5 * self.b - 0.5 * self.c);
        self.beta = TWO_THIRDS * SQRT3_OVER_2 * (self.b - self.c);
        self.zero = ONE_THIRD * (self.a + self.b + self.c);
    }

    pub fn calculate(&self, a: f32, b: f32, c: f32) -> ClarkeResult {
        const TWO_THIRDS: f32 = 2.0 / 3.0;
        const SQRT3_OVER_2: f32 = 0.8660254037844387;
        const ONE_THIRD: f32 = 1.0 / 3.0;

        let alpha = TWO_THIRDS * (a - 0.5 * b - 0.5 * c);
        let beta = TWO_THIRDS * SQRT3_OVER_2 * (b - c);
        let zero = ONE_THIRD * (a + b + c);

        ClarkeResult { alpha, beta, zero }
    }

    pub fn calculate_amplitude_invariant(&self, a: f32, b: f32, c: f32) -> ClarkeResult {
        const SQRT3_OVER_2: f32 = 0.8660254037844387;
        const ONE_THIRD: f32 = 1.0 / 3.0;

        let alpha = a - 0.5 * b - 0.5 * c;
        let beta = SQRT3_OVER_2 * (b - c);
        let zero = ONE_THIRD * (a + b + c);

        ClarkeResult { alpha, beta, zero }
    }

    pub fn magnitude(&self, result: &ClarkeResult) -> f32 {
        (result.alpha * result.alpha + result.beta * result.beta).sqrt()
    }

    pub fn angle(&self, result: &ClarkeResult) -> f32 {
        result.beta.atan2(result.alpha)
    }

    pub fn is_balanced(&self, result: &ClarkeResult, tolerance: f32) -> bool {
        result.zero.abs() <= tolerance
    }
}

impl Default for Clarke {
    fn default() -> Self {
        Self::new(0.0, 0.0)
    }
}

/// Park transformation (alpha/beta/zero -> dq0 rotating frame).
#[derive(Debug, Clone)]
pub struct Park {
    alpha: f32,
    beta: f32,
    zero: f32,
    sin: f32,
    cos: f32,
    d: f32,
    q: f32,
    z: f32,
}

impl Park {
    pub fn new(alpha: f32, beta: f32) -> Park {
        Park {
            alpha,
            beta,
            zero: 0.0,
            sin: 0.0,
            cos: 1.0,
            d: 0.0,
            q: 0.0,
            z: 0.0,
        }
    }

    pub fn set_inputs(&mut self, alpha: f32, beta: f32, zero: f32) {
        self.alpha = alpha;
        self.beta = beta;
        self.zero = zero;
    }

    pub fn set_angle(&mut self, sin_theta: f32, cos_theta: f32) {
        self.sin = sin_theta;
        self.cos = cos_theta;
    }

    pub fn get_alpha(&self) -> f32 {
        self.alpha
    }

    pub fn get_beta(&self) -> f32 {
        self.beta
    }

    pub fn get_zero(&self) -> f32 {
        self.zero
    }

    pub fn get_sin(&self) -> f32 {
        self.sin
    }

    pub fn get_cos(&self) -> f32 {
        self.cos
    }

    pub fn get_d(&self) -> f32 {
        self.d
    }

    pub fn get_q(&self) -> f32 {
        self.q
    }

    pub fn get_z(&self) -> f32 {
        self.z
    }

    pub fn calculate(&mut self) {
        self.d = self.alpha * self.cos + self.beta * self.sin;
        self.q = self.beta * self.cos - self.alpha * self.sin;
        // Preserves upstream quirk: zero-sequence output is set to 0.0.
        self.z = 0.0;
    }
}

impl Default for Park {
    fn default() -> Self {
        Self::new(0.0, 0.0)
    }
}

/// Inverse Park transformation (dq0 -> alpha/beta/zero stationary frame).
#[derive(Debug, Clone)]
pub struct IPark {
    alpha: f32,
    beta: f32,
    zero: f32,
    sin: f32,
    cos: f32,
    d: f32,
    q: f32,
    z: f32,
}

impl IPark {
    pub fn new(alpha: f32, beta: f32) -> IPark {
        IPark {
            alpha,
            beta,
            zero: 0.0,
            sin: 0.0,
            cos: 1.0,
            d: 0.0,
            q: 0.0,
            z: 0.0,
        }
    }

    pub fn set_inputs(&mut self, d: f32, q: f32, z: f32) {
        self.d = d;
        self.q = q;
        self.z = z;
    }

    pub fn set_angle(&mut self, sin_theta: f32, cos_theta: f32) {
        self.sin = sin_theta;
        self.cos = cos_theta;
    }

    pub fn get_alpha(&self) -> f32 {
        self.alpha
    }

    pub fn get_beta(&self) -> f32 {
        self.beta
    }

    pub fn get_zero(&self) -> f32 {
        self.zero
    }

    pub fn get_sin(&self) -> f32 {
        self.sin
    }

    pub fn get_cos(&self) -> f32 {
        self.cos
    }

    pub fn get_d(&self) -> f32 {
        self.d
    }

    pub fn get_q(&self) -> f32 {
        self.q
    }

    pub fn get_z(&self) -> f32 {
        self.z
    }

    pub fn calculate(&mut self) {
        self.alpha = self.d * self.cos - self.q * self.sin;
        self.beta = self.q * self.cos + self.d * self.sin;
        // Preserves upstream quirk: zero-sequence field left unchanged.
    }
}

impl Default for IPark {
    fn default() -> Self {
        Self::new(0.0, 0.0)
    }
}

/// Inverse Clarke transformation (alpha/beta/zero -> abc).
#[derive(Debug, Clone)]
pub struct IClarke {
    a: f32,
    b: f32,
    c: f32,
    alpha: f32,
    beta: f32,
    zero: f32,
}

impl IClarke {
    pub fn new(alpha: f32, beta: f32) -> IClarke {
        IClarke {
            a: 0.0,
            b: 0.0,
            c: 0.0,
            alpha,
            beta,
            zero: 0.0,
        }
    }

    pub fn set_inputs(&mut self, alpha: f32, beta: f32, zero: f32) {
        self.alpha = alpha;
        self.beta = beta;
        self.zero = zero;
    }

    pub fn get_a(&self) -> f32 {
        self.a
    }

    pub fn get_b(&self) -> f32 {
        self.b
    }

    pub fn get_c(&self) -> f32 {
        self.c
    }

    pub fn get_alpha(&self) -> f32 {
        self.alpha
    }

    pub fn get_beta(&self) -> f32 {
        self.beta
    }

    pub fn get_zero(&self) -> f32 {
        self.zero
    }

    pub fn calculate(&mut self) {
        // Preserves upstream quirks: ignores zero and uses 1.732 literal for sqrt(3).
        self.a = self.alpha;
        self.b = 0.5 * (-self.alpha + (1.732 * self.beta));
        self.c = 0.5 * (-self.alpha - (1.732 * self.beta));
    }
}

impl Default for IClarke {
    fn default() -> Self {
        Self::new(0.0, 0.0)
    }
}

// ============================================================================
// PLL: Single-Phase SOGI-PLL
// ============================================================================

/// Single-phase Second Order Generalized Integrator Phase-Locked Loop.
#[derive(Debug, Clone)]
pub struct SPLL {
    nominal_frequency: f32,
    #[allow(dead_code)]
    sampling_frequency: f32,
    ts: f32,
    kp: f32,
    ki: f32,
    pi_integrator: f32,
    k_sogi: f32,
    wn: f32,
    x1: f32,
    x2: f32,
    theta: f32,
    frequency: f32,
    omega: f32,
    v_alpha: f32,
    v_beta: f32,
    phase_error: f32,
    delta_omega: f32,
}

impl SPLL {
    pub fn new(nominal_freq: f32, sampling_freq: f32) -> Self {
        let ts = 1.0 / sampling_freq;
        let wn = 2.0 * PI * nominal_freq;

        SPLL {
            nominal_frequency: nominal_freq,
            sampling_frequency: sampling_freq,
            ts,
            kp: 100.0,
            ki: 5000.0,
            pi_integrator: 0.0,
            k_sogi: 1.414,
            wn,
            x1: 0.0,
            x2: 0.0,
            theta: 0.0,
            frequency: nominal_freq,
            omega: wn,
            v_alpha: 0.0,
            v_beta: 0.0,
            phase_error: 0.0,
            delta_omega: 0.0,
        }
    }

    pub fn set_pi_gains(&mut self, kp: f32, ki: f32) {
        self.kp = kp;
        self.ki = ki;
    }

    pub fn set_sogi_gain(&mut self, k: f32) {
        self.k_sogi = k;
    }

    pub fn get_frequency(&self) -> f32 {
        self.frequency
    }

    pub fn get_phase(&self) -> f32 {
        self.theta
    }

    pub fn get_omega(&self) -> f32 {
        self.omega
    }

    pub fn get_v_alpha(&self) -> f32 {
        self.v_alpha
    }

    pub fn get_v_beta(&self) -> f32 {
        self.v_beta
    }

    pub fn get_phase_error(&self) -> f32 {
        self.phase_error
    }

    pub fn calculate(&mut self, input: f32) {
        let x1_next =
            self.x1 + self.ts * (self.k_sogi * self.wn * (input - self.x1) - self.wn * self.x2);
        let x2_next = self.x2 + self.ts * self.wn * self.x1;

        self.x1 = x1_next;
        self.x2 = x2_next;

        self.v_alpha = self.x1;
        // Preserves upstream quirk: v_beta scaled by k_sogi * wn.
        self.v_beta = self.k_sogi * self.wn * self.x2;

        let sin_theta = libm_exact::sinf(self.theta);
        let cos_theta = libm_exact::cosf(self.theta);
        self.phase_error = self.v_alpha * sin_theta - self.v_beta * cos_theta;

        self.pi_integrator += self.ki * self.phase_error * self.ts;
        self.delta_omega = self.kp * self.phase_error + self.pi_integrator;
        self.omega = self.wn + self.delta_omega;
        self.frequency = self.omega / (2.0 * PI);
        self.theta += self.omega * self.ts;

        const TWO_PI: f32 = 2.0 * PI;
        while self.theta >= TWO_PI {
            self.theta -= TWO_PI;
        }
        while self.theta < 0.0 {
            self.theta += TWO_PI;
        }
    }

    pub fn reset(&mut self) {
        self.pi_integrator = 0.0;
        self.x1 = 0.0;
        self.x2 = 0.0;
        self.theta = 0.0;
        self.frequency = self.nominal_frequency;
        self.omega = self.wn;
        self.v_alpha = 0.0;
        self.v_beta = 0.0;
        self.phase_error = 0.0;
        self.delta_omega = 0.0;
    }

    #[cfg(feature = "rattle")]
    pub(crate) fn pack_rattle_state(&self) -> [f32; 15] {
        [
            self.ts,
            self.kp,
            self.ki,
            self.k_sogi,
            self.wn,
            self.pi_integrator,
            self.x1,
            self.x2,
            self.theta,
            self.frequency,
            self.omega,
            self.v_alpha,
            self.v_beta,
            self.phase_error,
            self.delta_omega,
        ]
    }
}

impl Default for SPLL {
    fn default() -> Self {
        Self::new(50.0, 10000.0)
    }
}

// ============================================================================
// Control Loops: PI, PID, 2P2Z, 3P3Z
// ============================================================================

/// Proportional-Integral (PI) controller with anti-windup protection.
#[derive(Debug, Clone)]
pub struct ControllerPI {
    ref_input: f32,
    fdbk: f32,
    out: f32,
    kp: f32,
    ki: f32,
    u_max: f32,
    u_min: f32,
    up: f32,
    ui: f32,
    v1: f32,
    i1: f32,
    w1: f32,
}

impl Default for ControllerPI {
    fn default() -> Self {
        ControllerPI {
            ref_input: 0.0,
            fdbk: 0.0,
            out: 0.0,
            kp: 0.2,
            ki: 0.1,
            u_max: f32::MAX,
            u_min: f32::MIN,
            up: 0.0,
            ui: 0.0,
            v1: 0.0,
            i1: 0.0,
            w1: 0.0,
        }
    }
}

impl ControllerPI {
    pub fn new() -> Self {
        Default::default()
    }

    pub fn with_gains(kp: f32, ki: f32) -> Self {
        let mut controller = Self::default();
        controller.kp = kp;
        controller.ki = ki;
        controller
    }

    pub fn get_kp(&self) -> f32 {
        self.kp
    }

    pub fn get_ki(&self) -> f32 {
        self.ki
    }

    pub fn set_gains(&mut self, kp: f32, ki: f32) {
        self.kp = kp;
        self.ki = ki;
    }

    pub fn set_limits(&mut self, u_min: f32, u_max: f32) {
        self.u_min = u_min;
        self.u_max = u_max;
    }

    pub fn calculate(&mut self, ref_input: f32, fdbk: f32) -> f32 {
        self.ref_input = ref_input;
        self.fdbk = fdbk;

        let error = self.ref_input - self.fdbk;
        self.up = self.kp * error;
        self.ui = self.i1 + (self.ki * error) + self.w1;
        self.v1 = self.up + self.ui;
        self.out = self.v1.min(self.u_max).max(self.u_min);
        self.w1 = self.out - self.v1;
        self.i1 = self.ui;

        self.out
    }

    pub fn reset(&mut self) {
        self.up = 0.0;
        self.ui = 0.0;
        self.v1 = 0.0;
        self.i1 = 0.0;
        self.w1 = 0.0;
        self.out = 0.0;
    }

    pub fn get_output(&self) -> f32 {
        self.out
    }

    pub fn get_proportional_term(&self) -> f32 {
        self.up
    }

    pub fn get_integral_term(&self) -> f32 {
        self.ui
    }
}

/// Proportional-Integral-Derivative (PID) controller.
#[derive(Debug, Clone)]
pub struct ControllerPID {
    kp: f32,
    ki: f32,
    kd: f32,
    last_position: f32,
    previous_time: f32,
    #[allow(dead_code)]
    current_time: f32,
    first_pass: bool,
    cumulative_error: f32,
}

impl ControllerPID {
    pub fn new(kp: f32, ki: f32, kd: f32) -> ControllerPID {
        ControllerPID {
            kp,
            ki,
            kd,
            last_position: 0.0,
            previous_time: 0.0,
            current_time: 0.0,
            first_pass: true,
            cumulative_error: 0.0,
        }
    }

    pub fn update(&mut self, setpoint: f32, current_position: f32, current_time: f32) -> f32 {
        let delta_time = current_time - self.previous_time;
        if delta_time <= 0.0 {
            return 0.0;
        }

        let error = setpoint - current_position;
        self.cumulative_error += error * delta_time;
        let delta_position = current_position - self.last_position;

        self.last_position = current_position;
        self.previous_time = current_time;

        let p_term = self.kp * error;
        let i_term = self.ki * self.cumulative_error;
        let d_term = if self.first_pass {
            0.0
        } else {
            self.kd * delta_position / delta_time
        };

        self.first_pass = false;

        p_term + i_term + d_term
    }

    pub fn cumulative_error(&self) -> f32 {
        self.cumulative_error
    }

    pub fn last_position(&self) -> f32 {
        self.last_position
    }

    pub fn reset(&mut self) {
        self.last_position = 0.0;
        self.previous_time = 0.0;
        self.current_time = 0.0;
        self.first_pass = true;
        self.cumulative_error = 0.0;
    }
}

/// Configuration structure for 2P2Z compensator coefficients.
#[derive(Debug, Clone)]
pub struct Coefficients2p2z {
    pub coeff_b2: f32,
    pub coeff_b1: f32,
    pub coeff_b0: f32,
    pub coeff_a2: f32,
    pub coeff_a1: f32,
    pub max: f32,
    pub i_min: f32,
    pub min: f32,
}

impl Default for Coefficients2p2z {
    fn default() -> Self {
        Coefficients2p2z {
            coeff_b2: 0.0,
            coeff_b1: 0.0,
            coeff_b0: 0.0,
            coeff_a2: 0.0,
            coeff_a1: 0.0,
            max: f32::MAX,
            i_min: f32::MIN,
            min: f32::MIN,
        }
    }
}

impl Coefficients2p2z {
    pub fn new() -> Self {
        Default::default()
    }

    pub fn with_default_values() -> Self {
        Coefficients2p2z {
            coeff_b2: 0.3,
            coeff_b1: 0.2,
            coeff_b0: 0.1,
            coeff_a2: 0.2,
            coeff_a1: 0.1,
            max: f32::MAX,
            i_min: f32::MIN,
            min: f32::MIN,
        }
    }
}

/// State variables for the 2P2Z compensator.
#[derive(Debug, Clone)]
pub struct Variables2p2z {
    pub out1: f32,
    pub out2: f32,
    pub errn: f32,
    pub errn1: f32,
    pub errn2: f32,
    pub ref_input: f32,
    pub fdbk: f32,
    pub out: f32,
}

impl Default for Variables2p2z {
    fn default() -> Self {
        Variables2p2z {
            out1: 0.0,
            out2: 0.0,
            errn: 0.0,
            errn1: 0.0,
            errn2: 0.0,
            ref_input: 0.0,
            fdbk: 0.0,
            out: 0.0,
        }
    }
}

impl Variables2p2z {
    pub fn new() -> Self {
        Default::default()
    }

    pub fn set_inputs(&mut self, ref_input: f32, fdbk: f32) {
        self.ref_input = ref_input;
        self.fdbk = fdbk;
    }
}

/// Two-pole, two-zero digital compensator.
#[derive(Debug, Clone)]
pub struct Controller2p2z {
    coeffs: Coefficients2p2z,
    vars: Variables2p2z,
}

impl Controller2p2z {
    pub fn new(coeffs: Coefficients2p2z) -> Self {
        Controller2p2z {
            coeffs,
            vars: Variables2p2z::default(),
        }
    }

    pub fn calculate(&mut self, ref_input: f32, fdbk: f32) -> f32 {
        self.vars.set_inputs(ref_input, fdbk);

        self.vars.errn2 = self.vars.errn1;
        self.vars.errn1 = self.vars.errn;
        self.vars.errn = self.vars.ref_input - self.vars.fdbk;

        self.vars.out2 = self.vars.out1;
        self.vars.out1 = self.vars.out;

        let mut out = self.coeffs.coeff_b2 * self.vars.errn2
            + self.coeffs.coeff_b1 * self.vars.errn1
            + self.coeffs.coeff_b0 * self.vars.errn
            + self.coeffs.coeff_a2 * self.vars.out2
            + self.coeffs.coeff_a1 * self.vars.out1;

        out = out.min(self.coeffs.max).max(self.coeffs.min);
        self.vars.out = out;
        out
    }

    pub fn get_output(&self) -> f32 {
        self.vars.out
    }

    pub fn get_error(&self) -> f32 {
        self.vars.errn
    }

    pub fn reset(&mut self) {
        self.vars = Variables2p2z::default();
    }
}

/// Configuration structure for 3P3Z compensator coefficients.
#[derive(Debug, Clone)]
pub struct Coefficients3p3z {
    pub coeff_b3: f32,
    pub coeff_b2: f32,
    pub coeff_b1: f32,
    pub coeff_b0: f32,
    pub coeff_a3: f32,
    pub coeff_a2: f32,
    pub coeff_a1: f32,
    pub max: f32,
    pub i_min: f32,
    pub min: f32,
}

impl Default for Coefficients3p3z {
    fn default() -> Self {
        Coefficients3p3z {
            coeff_b3: 0.0,
            coeff_b2: 0.0,
            coeff_b1: 0.0,
            coeff_b0: 0.0,
            coeff_a3: 0.0,
            coeff_a2: 0.0,
            coeff_a1: 0.0,
            max: f32::MAX,
            i_min: f32::MIN,
            min: f32::MIN,
        }
    }
}

impl Coefficients3p3z {
    pub fn new() -> Self {
        Default::default()
    }

    pub fn with_default_values() -> Self {
        Coefficients3p3z {
            coeff_b3: 0.15,
            coeff_b2: 0.1,
            coeff_b1: 0.05,
            coeff_b0: 0.01,
            coeff_a3: 0.1,
            coeff_a2: 0.05,
            coeff_a1: 0.01,
            max: f32::MAX,
            i_min: f32::MIN,
            min: f32::MIN,
        }
    }
}

/// State variables for the 3P3Z compensator.
#[derive(Debug, Clone)]
pub struct Variables3p3z {
    pub out1: f32,
    pub out2: f32,
    pub out3: f32,
    pub errn: f32,
    pub errn1: f32,
    pub errn2: f32,
    pub errn3: f32,
    pub ref_input: f32,
    pub fdbk: f32,
    pub out: f32,
}

impl Default for Variables3p3z {
    fn default() -> Self {
        Variables3p3z {
            out1: 0.0,
            out2: 0.0,
            out3: 0.0,
            errn: 0.0,
            errn1: 0.0,
            errn2: 0.0,
            errn3: 0.0,
            ref_input: 0.0,
            fdbk: 0.0,
            out: 0.0,
        }
    }
}

impl Variables3p3z {
    pub fn new() -> Self {
        Default::default()
    }

    pub fn set_inputs(&mut self, ref_input: f32, fdbk: f32) {
        self.ref_input = ref_input;
        self.fdbk = fdbk;
    }
}

/// Three-pole, three-zero digital compensator.
#[derive(Debug, Clone)]
pub struct Controller3p3z {
    coeffs: Coefficients3p3z,
    vars: Variables3p3z,
}

impl Controller3p3z {
    pub fn new(coeffs: Coefficients3p3z) -> Self {
        Controller3p3z {
            coeffs,
            vars: Variables3p3z::default(),
        }
    }

    pub fn calculate(&mut self, ref_input: f32, fdbk: f32) -> f32 {
        self.vars.set_inputs(ref_input, fdbk);

        self.vars.errn3 = self.vars.errn2;
        self.vars.errn2 = self.vars.errn1;
        self.vars.errn1 = self.vars.errn;
        self.vars.errn = self.vars.ref_input - self.vars.fdbk;

        self.vars.out3 = self.vars.out2;
        self.vars.out2 = self.vars.out1;
        self.vars.out1 = self.vars.out;

        let mut out = self.coeffs.coeff_b3 * self.vars.errn3
            + self.coeffs.coeff_b2 * self.vars.errn2
            + self.coeffs.coeff_b1 * self.vars.errn1
            + self.coeffs.coeff_b0 * self.vars.errn
            + self.coeffs.coeff_a3 * self.vars.out3
            + self.coeffs.coeff_a2 * self.vars.out2
            + self.coeffs.coeff_a1 * self.vars.out1;

        out = out.min(self.coeffs.max).max(self.coeffs.min);
        self.vars.out = out;
        out
    }

    pub fn get_output(&self) -> f32 {
        self.vars.out
    }

    pub fn get_error(&self) -> f32 {
        self.vars.errn
    }

    pub fn reset(&mut self) {
        self.vars = Variables3p3z::default();
    }
}

// ============================================================================
// IIR Filters: Butterworth LPF/HPF, Chebyshev Type I LPF/HPF
// ============================================================================

/// Butterworth low-pass filter using cascaded second-order sections.
///
/// Preserves upstream `libpower` 0.2.0 feedback sign convention for oracle parity.
#[derive(Debug, Clone)]
pub struct ButterworthLPF<const N: usize> {
    order: usize,
    n: usize,
    #[allow(dead_code)]
    wc: f32,
    t: f32,
    a: [f32; N],
    d1: [f32; N],
    d2: [f32; N],
    w0: [f32; N],
    w1: [f32; N],
    w2: [f32; N],
}

impl<const N: usize> ButterworthLPF<N> {
    pub const fn new_uninit() -> Self {
        Self {
            order: 0,
            n: 0,
            wc: 0.0,
            t: 0.0,
            a: [0.0; N],
            d1: [0.0; N],
            d2: [0.0; N],
            w0: [0.0; N],
            w1: [0.0; N],
            w2: [0.0; N],
        }
    }

    pub fn get_order(&self) -> usize {
        self.order
    }

    pub fn get_n(&self) -> usize {
        self.n
    }

    pub fn get_w0(&self) -> &[f32] {
        &self.w0[..self.n]
    }

    pub fn get_w1(&self) -> &[f32] {
        &self.w1[..self.n]
    }

    pub fn get_w2(&self) -> &[f32] {
        &self.w2[..self.n]
    }

    pub fn init(&mut self, order: usize, fc: f32, fs: f32) {
        self.order = min(max(order, 2), 8);
        self.order = self.order - (self.order % 2);
        self.n = self.order / 2;

        self.t = 1.0 / fs;

        let a = libm_exact::tanf(PI * fc * self.t / 2.0);
        let a2 = a * a;

        for i in 0..self.n {
            let r = libm_exact::sinf(PI * (2.0 * i as f32 + 1.0) / (4.0 * self.n as f32));
            let s = a2 + 2.0 * a * r + 1.0;

            self.a[i] = a2 / s;
            self.d1[i] = 2.0 * (1.0 - a2) / s;
            self.d2[i] = -(a2 - 2.0 * a * r + 1.0) / s;
        }
    }

    pub fn reset(&mut self) {
        for i in 0..self.n {
            self.w0[i] = 0.0;
            self.w1[i] = 0.0;
            self.w2[i] = 0.0;
        }
    }

    pub fn process(&mut self, input: f32) -> f32 {
        let mut x = input;

        for i in 0..self.n {
            self.w2[i] = self.w1[i];
            self.w1[i] = self.w0[i];

            self.w0[i] = self.a[i] * (x + 2.0 * self.w1[i] + self.w2[i])
                - self.d1[i] * self.w1[i]
                - self.d2[i] * self.w2[i];

            x = self.w0[i];
        }

        x
    }

    #[cfg(feature = "rattle")]
    pub(crate) fn pack_rattle_2sec(&self) -> [f32; 12] {
        debug_assert_eq!(self.n, 2);
        [
            self.a[0], self.a[1], self.d1[0], self.d1[1], self.d2[0], self.d2[1], self.w0[0],
            self.w0[1], self.w1[0], self.w1[1], self.w2[0], self.w2[1],
        ]
    }
}

/// Butterworth high-pass filter using cascaded second-order sections.
///
/// Preserves upstream `libpower` 0.2.0 feedback sign convention for oracle parity.
#[derive(Debug, Clone)]
pub struct ButterworthHPF<const N: usize> {
    order: usize,
    n: usize,
    #[allow(dead_code)]
    wc: f32,
    t: f32,
    a: [f32; N],
    d1: [f32; N],
    d2: [f32; N],
    w0: [f32; N],
    w1: [f32; N],
    w2: [f32; N],
}

impl<const N: usize> ButterworthHPF<N> {
    pub const fn new_uninit() -> Self {
        Self {
            order: 0,
            n: 0,
            wc: 0.0,
            t: 0.0,
            a: [0.0; N],
            d1: [0.0; N],
            d2: [0.0; N],
            w0: [0.0; N],
            w1: [0.0; N],
            w2: [0.0; N],
        }
    }

    pub fn get_order(&self) -> usize {
        self.order
    }

    pub fn get_n(&self) -> usize {
        self.n
    }

    pub fn get_w0(&self) -> &[f32] {
        &self.w0[..self.n]
    }

    pub fn get_w1(&self) -> &[f32] {
        &self.w1[..self.n]
    }

    pub fn get_w2(&self) -> &[f32] {
        &self.w2[..self.n]
    }

    pub fn init(&mut self, order: usize, fc: f32, fs: f32) {
        self.order = min(max(order, 2), 8);
        self.order = self.order - (self.order % 2);
        self.n = self.order / 2;

        self.t = 1.0 / fs;

        let a = libm_exact::tanf(PI * fc * self.t / 2.0);
        let a2 = a * a;

        for i in 0..self.n {
            let r = libm_exact::sinf(PI * (2.0 * i as f32 + 1.0) / (4.0 * self.n as f32));
            let s = a2 + 2.0 * a * r + 1.0;

            self.a[i] = 1.0 / s;
            self.d1[i] = 2.0 * (1.0 - a2) / s;
            self.d2[i] = -(a2 - 2.0 * a * r + 1.0) / s;
        }
    }

    pub fn reset(&mut self) {
        for i in 0..self.n {
            self.w0[i] = 0.0;
            self.w1[i] = 0.0;
            self.w2[i] = 0.0;
        }
    }

    pub fn process(&mut self, input: f32) -> f32 {
        let mut x = input;

        for i in 0..self.n {
            self.w2[i] = self.w1[i];
            self.w1[i] = self.w0[i];

            self.w0[i] = self.a[i] * (x - 2.0 * self.w1[i] + self.w2[i])
                - self.d1[i] * self.w1[i]
                - self.d2[i] * self.w2[i];

            x = self.w0[i];
        }

        x
    }

    #[cfg(feature = "rattle")]
    pub(crate) fn pack_rattle_2sec(&self) -> [f32; 12] {
        debug_assert_eq!(self.n, 2);
        [
            self.a[0], self.a[1], self.d1[0], self.d1[1], self.d2[0], self.d2[1], self.w0[0],
            self.w0[1], self.w1[0], self.w1[1], self.w2[0], self.w2[1],
        ]
    }
}

/// Chebyshev Type I low-pass filter using cascaded second-order sections.
#[derive(Debug, Clone)]
pub struct ChebyshevLPF<const N: usize> {
    m: usize,
    a: [f32; N],
    d1: [f32; N],
    d2: [f32; N],
    w0: [f32; N],
    w1: [f32; N],
    w2: [f32; N],
    ep: f32,
}

impl<const N: usize> ChebyshevLPF<N> {
    pub const fn new_uninit() -> Self {
        Self {
            m: 0,
            a: [0.0; N],
            d1: [0.0; N],
            d2: [0.0; N],
            w0: [0.0; N],
            w1: [0.0; N],
            w2: [0.0; N],
            ep: 0.0,
        }
    }

    pub fn get_m(&self) -> usize {
        self.m
    }

    pub fn get_w0(&self) -> &[f32] {
        &self.w0[..self.m]
    }

    pub fn get_w1(&self) -> &[f32] {
        &self.w1[..self.m]
    }

    pub fn get_w2(&self) -> &[f32] {
        &self.w2[..self.m]
    }

    pub fn init(
        &mut self,
        order: usize,
        epsilon: f32,
        sample_rate: f32,
        cutoff_freq: f32,
    ) -> Result<(), &'static str> {
        if order % 2 != 0 {
            return Err("Order must be even");
        }
        if order > N * 2 {
            return Err("Order too large for allocated size");
        }
        if epsilon <= 0.0 {
            return Err("Epsilon must be positive");
        }
        if cutoff_freq <= 0.0 || cutoff_freq >= sample_rate / 2.0 {
            return Err("Invalid cutoff frequency");
        }

        self.m = order / 2;

        let a = libm_exact::tanf(PI * cutoff_freq / sample_rate);
        let a2 = a * a;

        let u = libm_exact::logf(1.0 + (1.0 + epsilon * epsilon).sqrt() / epsilon);
        let su = libm_exact::sinhf(u / order as f32);
        let cu = libm_exact::coshf(u / order as f32);

        for i in 0..self.m {
            let b = libm_exact::sinf(PI * (2.0 * i as f32 + 1.0) / (2.0 * order as f32)) * su;
            let c = libm_exact::cosf(PI * (2.0 * i as f32 + 1.0) / (2.0 * order as f32)) * cu;
            let c = b * b + c * c;
            let s = a2 * c + 2.0 * a * b + 1.0;

            self.a[i] = a2 / (4.0 * s);
            self.d1[i] = 2.0 * (1.0 - a2 * c) / s;
            self.d2[i] = -(a2 * c - 2.0 * a * b + 1.0) / s;
        }

        self.ep = 2.0 / epsilon;
        self.reset();

        Ok(())
    }

    pub fn reset(&mut self) {
        for i in 0..self.m {
            self.w0[i] = 0.0;
            self.w1[i] = 0.0;
            self.w2[i] = 0.0;
        }
    }

    pub fn process(&mut self, input: f32) -> f32 {
        let mut output = input;

        for i in 0..self.m {
            self.w0[i] = self.d1[i] * self.w1[i] + self.d2[i] * self.w2[i] + output;
            output = self.a[i] * (self.w0[i] + 2.0 * self.w1[i] + self.w2[i]);
            self.w2[i] = self.w1[i];
            self.w1[i] = self.w0[i];
        }

        output * self.ep
    }

    #[cfg(feature = "rattle")]
    pub(crate) fn pack_rattle_2sec(&self) -> [f32; 13] {
        debug_assert_eq!(self.m, 2);
        [
            self.a[0], self.a[1], self.d1[0], self.d1[1], self.d2[0], self.d2[1], self.w0[0],
            self.w0[1], self.w1[0], self.w1[1], self.w2[0], self.w2[1], self.ep,
        ]
    }
}

/// Chebyshev Type I high-pass filter using cascaded second-order sections.
#[derive(Debug, Clone)]
pub struct ChebyshevHPF<const N: usize> {
    m: usize,
    a: [f32; N],
    d1: [f32; N],
    d2: [f32; N],
    w0: [f32; N],
    w1: [f32; N],
    w2: [f32; N],
    ep: f32,
}

impl<const N: usize> ChebyshevHPF<N> {
    pub const fn new_uninit() -> Self {
        Self {
            m: 0,
            a: [0.0; N],
            d1: [0.0; N],
            d2: [0.0; N],
            w0: [0.0; N],
            w1: [0.0; N],
            w2: [0.0; N],
            ep: 0.0,
        }
    }

    pub fn get_m(&self) -> usize {
        self.m
    }

    pub fn get_w0(&self) -> &[f32] {
        &self.w0[..self.m]
    }

    pub fn get_w1(&self) -> &[f32] {
        &self.w1[..self.m]
    }

    pub fn get_w2(&self) -> &[f32] {
        &self.w2[..self.m]
    }

    pub fn init(
        &mut self,
        order: usize,
        epsilon: f32,
        sample_rate: f32,
        cutoff_freq: f32,
    ) -> Result<(), &'static str> {
        if order % 2 != 0 {
            return Err("Order must be even");
        }
        if order > N * 2 {
            return Err("Order too large for allocated size");
        }
        if epsilon <= 0.0 {
            return Err("Epsilon must be positive");
        }
        if cutoff_freq <= 0.0 || cutoff_freq >= sample_rate / 2.0 {
            return Err("Invalid cutoff frequency");
        }

        self.m = order / 2;

        let a = libm_exact::tanf(PI * cutoff_freq / sample_rate);
        let a2 = a * a;

        let u = libm_exact::logf(1.0 + (1.0 + epsilon * epsilon).sqrt() / epsilon);
        let su = libm_exact::sinhf(u / order as f32);
        let cu = libm_exact::coshf(u / order as f32);

        for i in 0..self.m {
            let b = libm_exact::sinf(PI * (2.0 * i as f32 + 1.0) / (2.0 * order as f32)) * su;
            let c = libm_exact::cosf(PI * (2.0 * i as f32 + 1.0) / (2.0 * order as f32)) * cu;
            let c = b * b + c * c;
            let s = a2 + 2.0 * a * b + c;

            self.a[i] = 1.0 / (4.0 * s);
            self.d1[i] = 2.0 * (c - a2) / s;
            self.d2[i] = -(a2 - 2.0 * a * b + c) / s;
        }

        self.ep = 2.0 / epsilon;
        self.reset();

        Ok(())
    }

    pub fn reset(&mut self) {
        for i in 0..self.m {
            self.w0[i] = 0.0;
            self.w1[i] = 0.0;
            self.w2[i] = 0.0;
        }
    }

    pub fn process(&mut self, input: f32) -> f32 {
        let mut output = input;

        for i in 0..self.m {
            self.w0[i] = self.d1[i] * self.w1[i] + self.d2[i] * self.w2[i] + output;
            output = self.a[i] * (self.w0[i] - 2.0 * self.w1[i] + self.w2[i]);
            self.w2[i] = self.w1[i];
            self.w1[i] = self.w0[i];
        }

        output * self.ep
    }

    #[cfg(feature = "rattle")]
    pub(crate) fn pack_rattle_2sec(&self) -> [f32; 13] {
        debug_assert_eq!(self.m, 2);
        [
            self.a[0], self.a[1], self.d1[0], self.d1[1], self.d2[0], self.d2[1], self.w0[0],
            self.w0[1], self.w1[0], self.w1[1], self.w2[0], self.w2[1], self.ep,
        ]
    }
}

// ============================================================================
// Narrow Batch Entry Points (zero hot-path allocations)
// ============================================================================

/// Telemetry snapshot for UI display.
#[derive(Debug, Clone, Copy, Default)]
pub struct GridTelemetry {
    pub pll_frequency_hz: f32,
    pub pll_phase_rad: f32,
    pub pll_omega_rads: f32,
    pub pll_phase_error: f32,
    pub clarke_alpha: f32,
    pub clarke_beta: f32,
    pub clarke_zero: f32,
    pub park_d: f32,
    pub park_q: f32,
}

/// Runs the Clarke/Park/IPark/IClarke roundtrip batch.
///
/// - `input`: `[a, b, c, sin_theta, cos_theta]` per frame (len = `frames * 5`)
/// - `out_rt`: `[clarke_alpha, clarke_beta, clarke_zero, park_d, park_q, park_z, ipark_alpha, ipark_beta, ipark_zero, iclarke_a, iclarke_b, iclarke_c]` (len = `frames * 12`)
/// - `out_ai`: `[ai_alpha, ai_beta, ai_zero]` (len = `frames * 3`)
pub fn run_clarke_park_batch(input: &[f32], out_rt: &mut [f32], out_ai: &mut [f32]) {
    let frames = input.len() / 5;
    assert_eq!(input.len(), frames * 5);
    assert_eq!(out_rt.len(), frames * 12);
    assert_eq!(out_ai.len(), frames * 3);

    #[cfg(feature = "rattle")]
    {
        use crate::rattle::KernelSelector;
        match KernelSelector::active() {
            KernelSelector::Transforms | KernelSelector::All => {
                crate::rattle::run_clarke_park_batch(input, out_rt, out_ai, false);
                return;
            }
            KernelSelector::Opt => {
                crate::rattle::run_clarke_park_batch(input, out_rt, out_ai, true);
                return;
            }
            KernelSelector::Rust | KernelSelector::Control | KernelSelector::PllIir => {}
        }
    }

    // Bucket A backport: register-hoisted AoS CSE eliminating duplicate stateful Clarke call
    // and sharing `ai_alpha`, `b - c`, `zero`, `-ip_a`, and `1.732 * ip_b` (0 ULP).
    const TWO_THIRDS: f32 = 2.0 / 3.0;
    const SQRT3_OVER_2: f32 = 0.8660254037844387;
    const TWO_THIRDS_SQRT3_OVER_2: f32 = TWO_THIRDS * SQRT3_OVER_2;
    const ONE_THIRD: f32 = 1.0 / 3.0;

    for ((inp, ort), oai) in input
        .chunks_exact(5)
        .zip(out_rt.chunks_exact_mut(12))
        .zip(out_ai.chunks_exact_mut(3))
    {
        let a = inp[0];
        let b = inp[1];
        let c = inp[2];
        let sin_t = inp[3];
        let cos_t = inp[4];

        let ai_alpha = (a - 0.5 * b) - 0.5 * c;
        let b_m_c = b - c;
        let zero = ONE_THIRD * ((a + b) + c);

        let alpha = TWO_THIRDS * ai_alpha;
        let beta = TWO_THIRDS_SQRT3_OVER_2 * b_m_c;
        let ai_beta = SQRT3_OVER_2 * b_m_c;

        oai[0] = ai_alpha;
        oai[1] = ai_beta;
        oai[2] = zero;

        let d = alpha * cos_t + beta * sin_t;
        let q = beta * cos_t - alpha * sin_t;
        let ip_a = d * cos_t - q * sin_t;
        let ip_b = q * cos_t + d * sin_t;

        let neg_ip_a = -ip_a;
        let s3_ip_b = 1.732 * ip_b;
        let ic_b = 0.5 * (neg_ip_a + s3_ip_b);
        let ic_c = 0.5 * (neg_ip_a - s3_ip_b);

        ort[0] = alpha;
        ort[1] = beta;
        ort[2] = zero;
        ort[3] = d;
        ort[4] = q;
        ort[5] = 0.0;
        ort[6] = ip_a;
        ort[7] = ip_b;
        ort[8] = 0.0;
        ort[9] = ip_a;
        ort[10] = ic_b;
        ort[11] = ic_c;
    }
}

/// Runs SOGI-PLL batch over single-phase grid voltage samples.
///
/// - `out`: `[frequency, phase, omega, v_alpha, v_beta, phase_error]` per sample (len = `samples * 6`)
pub fn run_sogi_pll_batch(
    v_grid: &[f32],
    nominal_freq: f32,
    sampling_freq: f32,
    kp: f32,
    ki: f32,
    k_sogi: f32,
    out: &mut [f32],
) {
    let n = v_grid.len();
    assert_eq!(out.len(), n * 6);

    #[cfg(feature = "rattle")]
    {
        use crate::rattle::KernelSelector;
        match KernelSelector::active() {
            KernelSelector::PllIir | KernelSelector::All => {
                crate::rattle::run_sogi_pll_batch(
                    v_grid,
                    nominal_freq,
                    sampling_freq,
                    kp,
                    ki,
                    k_sogi,
                    out,
                    false,
                );
                return;
            }
            KernelSelector::Opt => {
                crate::rattle::run_sogi_pll_batch(
                    v_grid,
                    nominal_freq,
                    sampling_freq,
                    kp,
                    ki,
                    k_sogi,
                    out,
                    true,
                );
                return;
            }
            KernelSelector::Rust | KernelSelector::Transforms | KernelSelector::Control => {}
        }
    }

    // Bucket A backport: fused single-copy msun `sincosf_pos`, hoisted `k_wn`/`ts_wn`,
    // and register-resident PLL state (0 ULP).
    const TWO_PI: f32 = 2.0 * PI;
    let ts = 1.0 / sampling_freq;
    let wn = 2.0 * PI * nominal_freq;
    let k_wn = k_sogi * wn;
    let ts_wn = ts * wn;

    let mut pi_int = 0.0f32;
    let mut x1 = 0.0f32;
    let mut x2 = 0.0f32;
    let mut theta = 0.0f32;

    for (&inp, o) in v_grid.iter().zip(out.chunks_exact_mut(6)) {
        let x1_next = x1 + ts * (k_wn * (inp - x1) - wn * x2);
        let x2_next = x2 + ts_wn * x1;
        x1 = x1_next;
        x2 = x2_next;

        let va = x1;
        let vb = k_wn * x2;
        let (st, ct) = libm_exact::sincosf_pos(theta);
        let pe = va * st - vb * ct;

        pi_int += (ki * pe) * ts;
        let dw = kp * pe + pi_int;
        let om = wn + dw;
        let freq = om / TWO_PI;
        theta += om * ts;
        if theta >= TWO_PI {
            while theta >= TWO_PI {
                theta -= TWO_PI;
            }
        } else if theta < 0.0 {
            while theta < 0.0 {
                theta += TWO_PI;
            }
        }

        o[0] = freq;
        o[1] = theta;
        o[2] = om;
        o[3] = va;
        o[4] = vb;
        o[5] = pe;
    }
}

/// Runs PI, PID, 2P2Z, and 3P3Z control loops over `[ref_input, fdbk, time]` frames.
pub fn run_control_loops_batch(
    input: &[f32],
    out_pi: &mut [f32],
    out_pid: &mut [f32],
    out_2p2z: &mut [f32],
    out_3p3z: &mut [f32],
) {
    let frames = input.len() / 3;
    assert_eq!(input.len(), frames * 3);
    assert_eq!(out_pi.len(), frames);
    assert_eq!(out_pid.len(), frames);
    assert_eq!(out_2p2z.len(), frames);
    assert_eq!(out_3p3z.len(), frames);

    #[cfg(feature = "rattle")]
    {
        use crate::rattle::KernelSelector;
        match KernelSelector::active() {
            KernelSelector::Control | KernelSelector::All => {
                crate::rattle::run_control_loops_batch(
                    input, out_pi, out_pid, out_2p2z, out_3p3z, false,
                );
                return;
            }
            KernelSelector::Opt => {
                crate::rattle::run_control_loops_batch(
                    input, out_pi, out_pid, out_2p2z, out_3p3z, true,
                );
                return;
            }
            KernelSelector::Rust | KernelSelector::Transforms | KernelSelector::PllIir => {}
        }
    }

    // Bucket A backport: register-hoisted fused 4-controller loop sharing `err = ref - fdbk`
    // and overlapping all 4 independent recurrences with zero dead struct stores (0 ULP).
    let (pi_kp, pi_ki, pi_min, pi_max) = (0.5f32, 0.05f32, -10.0f32, 10.0f32);
    let (mut pi_i1, mut pi_w1) = (0.0f32, 0.0f32);

    let (pid_kp, pid_ki, pid_kd) = (2.0f32, 0.1f32, 0.05f32);
    let (mut pid_last_pos, mut pid_prev_t, mut pid_cum) = (0.0f32, 0.0f32, 0.0f32);
    let mut pid_first = true;

    let (c2_b2, c2_b1, c2_b0, c2_a2, c2_a1, c2_min, c2_max) =
        (0.3f32, 0.2f32, 0.1f32, 0.2f32, 0.1f32, -10.0f32, 10.0f32);
    let (mut c2_e0, mut c2_e1, mut c2_o0, mut c2_o1) = (0.0f32, 0.0f32, 0.0f32, 0.0f32);

    let (c3_b3, c3_b2, c3_b1, c3_b0, c3_a3, c3_a2, c3_a1, c3_min, c3_max) = (
        0.15f32, 0.1f32, 0.05f32, 0.01f32, 0.1f32, 0.05f32, 0.01f32, -10.0f32, 10.0f32,
    );
    let (mut c3_e0, mut c3_e1, mut c3_e2) = (0.0f32, 0.0f32, 0.0f32);
    let (mut c3_o0, mut c3_o1, mut c3_o2) = (0.0f32, 0.0f32, 0.0f32);

    for ((((inp, y_pi), y_pid), y_2p), y_3p) in input
        .chunks_exact(3)
        .zip(out_pi.iter_mut())
        .zip(out_pid.iter_mut())
        .zip(out_2p2z.iter_mut())
        .zip(out_3p3z.iter_mut())
    {
        let ref_in = inp[0];
        let fdbk = inp[1];
        let cur_t = inp[2];
        let err = ref_in - fdbk;

        // PI
        let ui = (pi_i1 + pi_ki * err) + pi_w1;
        let v1 = pi_kp * err + ui;
        let o_pi = v1.min(pi_max).max(pi_min);
        pi_w1 = o_pi - v1;
        pi_i1 = ui;
        *y_pi = o_pi;

        // PID
        let dt = cur_t - pid_prev_t;
        *y_pid = if dt <= 0.0 {
            0.0
        } else {
            pid_cum += err * dt;
            let dpos = fdbk - pid_last_pos;
            pid_last_pos = fdbk;
            pid_prev_t = cur_t;
            let p_t = pid_kp * err;
            let i_t = pid_ki * pid_cum;
            let d_t = if pid_first { 0.0 } else { (pid_kd * dpos) / dt };
            pid_first = false;
            (p_t + i_t) + d_t
        };

        // 2P2Z
        let c2_e2 = c2_e1;
        c2_e1 = c2_e0;
        c2_e0 = err;
        let c2_o2 = c2_o1;
        c2_o1 = c2_o0;
        let raw2 =
            (((c2_b2 * c2_e2 + c2_b1 * c2_e1) + c2_b0 * c2_e0) + c2_a2 * c2_o2) + c2_a1 * c2_o1;
        let o2 = raw2.min(c2_max).max(c2_min);
        c2_o0 = o2;
        *y_2p = o2;

        // 3P3Z
        let c3_e3 = c3_e2;
        c3_e2 = c3_e1;
        c3_e1 = c3_e0;
        c3_e0 = err;
        let c3_o3 = c3_o2;
        c3_o2 = c3_o1;
        c3_o1 = c3_o0;
        let raw3 = (((((c3_b3 * c3_e3 + c3_b2 * c3_e2) + c3_b1 * c3_e1) + c3_b0 * c3_e0)
            + c3_a3 * c3_o3)
            + c3_a2 * c3_o2)
            + c3_a1 * c3_o1;
        let o3 = raw3.min(c3_max).max(c3_min);
        c3_o0 = o3;
        *y_3p = o3;
    }
}

/// Runs the 4th-order Butterworth LPF/HPF and Chebyshev LPF/HPF filter bank.
pub fn run_iir_filters_batch(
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
) {
    let n = input.len();
    assert_eq!(out_blpf.len(), n);
    assert_eq!(out_bhpf.len(), n);
    assert_eq!(out_clpf.len(), n);
    assert_eq!(out_chpf.len(), n);

    #[cfg(feature = "rattle")]
    {
        use crate::rattle::KernelSelector;
        match KernelSelector::active() {
            KernelSelector::PllIir | KernelSelector::All => {
                crate::rattle::run_iir_filters_batch(
                    input,
                    fs,
                    fc_butter,
                    bhpf_reset_period,
                    fc_cheb,
                    cheb_eps,
                    out_blpf,
                    out_bhpf,
                    out_clpf,
                    out_chpf,
                    false,
                );
                return;
            }
            KernelSelector::Opt => {
                crate::rattle::run_iir_filters_batch(
                    input,
                    fs,
                    fc_butter,
                    bhpf_reset_period,
                    fc_cheb,
                    cheb_eps,
                    out_blpf,
                    out_bhpf,
                    out_clpf,
                    out_chpf,
                    true,
                );
                return;
            }
            KernelSelector::Rust | KernelSelector::Transforms | KernelSelector::Control => {}
        }
    }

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

    if n == 0 {
        return;
    }

    // Bucket A backport: unrolled 2-section pipelined 4-lane `[f32; 4]` arrays + chunked
    // BHPF reset (zero `%` in inner loop, auto-vectorizable SIMD, 0 ULP).
    let s2 = [2.0f32, -2.0, 2.0, -2.0];
    let bw_a = [b_lpf.a[0], b_hpf.a[0], b_lpf.a[1], b_hpf.a[1]];
    let bw_d1 = [b_lpf.d1[0], b_hpf.d1[0], b_lpf.d1[1], b_hpf.d1[1]];
    let bw_d2 = [b_lpf.d2[0], b_hpf.d2[0], b_lpf.d2[1], b_hpf.d2[1]];
    let mut bw_w0 = [0.0f32; 4];
    let mut bw_w1 = [0.0f32; 4];
    let mut bw_w2 = [0.0f32; 4];

    let ch_a = [c_lpf.a[0], c_hpf.a[0], c_lpf.a[1], c_hpf.a[1]];
    let ch_d1 = [c_lpf.d1[0], c_hpf.d1[0], c_lpf.d1[1], c_hpf.d1[1]];
    let ch_d2 = [c_lpf.d2[0], c_hpf.d2[0], c_lpf.d2[1], c_hpf.d2[1]];
    let mut ch_w0 = [0.0f32; 4];
    let mut ch_w1 = [0.0f32; 4];
    let mut ch_w2 = [0.0f32; 4];
    let cl_ep = c_lpf.ep;
    let ch_ep = c_hpf.ep;

    let chunk_size = if bhpf_reset_period == 0 {
        n
    } else {
        bhpf_reset_period
    };
    let mut start = 0usize;
    while start < n {
        if start > 0 {
            bw_w0[1] = 0.0;
            bw_w0[3] = 0.0;
            bw_w1[1] = 0.0;
            bw_w1[3] = 0.0;
            bw_w2[1] = 0.0;
            bw_w2[3] = 0.0;
        }
        let end = (start + chunk_size).min(n);

        // Prime stage 0 on sample `start`
        let x0 = input[start];
        for lane in 0..2 {
            bw_w2[lane] = bw_w1[lane];
            bw_w1[lane] = bw_w0[lane];
            bw_w0[lane] = bw_a[lane] * ((x0 + s2[lane] * bw_w1[lane]) + bw_w2[lane])
                - bw_d1[lane] * bw_w1[lane]
                - bw_d2[lane] * bw_w2[lane];
        }
        let mut ch_y0 = [0.0f32; 2];
        for lane in 0..2 {
            ch_w0[lane] = (ch_d1[lane] * ch_w1[lane] + ch_d2[lane] * ch_w2[lane]) + x0;
            ch_y0[lane] = ch_a[lane] * ((ch_w0[lane] + s2[lane] * ch_w1[lane]) + ch_w2[lane]);
            ch_w2[lane] = ch_w1[lane];
            ch_w1[lane] = ch_w0[lane];
        }

        // Steady-state 4-lane pipelined inner loop (zero `%`, zero branches)
        for t in (start + 1)..end {
            let xt = input[t];
            let bw_in = [xt, xt, bw_w0[0], bw_w0[1]];
            let mut next_bw = [0.0f32; 4];
            for k in 0..4 {
                let w2 = bw_w1[k];
                let w1 = bw_w0[k];
                next_bw[k] =
                    bw_a[k] * ((bw_in[k] + s2[k] * w1) + w2) - bw_d1[k] * w1 - bw_d2[k] * w2;
            }
            bw_w2 = bw_w1;
            bw_w1 = bw_w0;
            bw_w0 = next_bw;

            let ch_in = [xt, xt, ch_y0[0], ch_y0[1]];
            let mut ch_y = [0.0f32; 4];
            for k in 0..4 {
                let w0 = (ch_d1[k] * ch_w1[k] + ch_d2[k] * ch_w2[k]) + ch_in[k];
                ch_y[k] = ch_a[k] * ((w0 + s2[k] * ch_w1[k]) + ch_w2[k]);
                ch_w2[k] = ch_w1[k];
                ch_w1[k] = w0;
                ch_w0[k] = w0;
            }
            ch_y0 = [ch_y[0], ch_y[1]];

            out_blpf[t - 1] = bw_w0[2];
            out_bhpf[t - 1] = bw_w0[3];
            out_clpf[t - 1] = ch_y[2] * cl_ep;
            out_chpf[t - 1] = ch_y[3] * ch_ep;
        }

        // Drain stage 1 on sample `end - 1`
        for lane in 2..4 {
            let inp = bw_w0[lane - 2];
            bw_w2[lane] = bw_w1[lane];
            bw_w1[lane] = bw_w0[lane];
            bw_w0[lane] = bw_a[lane] * ((inp + s2[lane] * bw_w1[lane]) + bw_w2[lane])
                - bw_d1[lane] * bw_w1[lane]
                - bw_d2[lane] * bw_w2[lane];
        }
        let mut ch_y1 = [0.0f32; 2];
        for lane in 2..4 {
            let inp = ch_y0[lane - 2];
            ch_w0[lane] = (ch_d1[lane] * ch_w1[lane] + ch_d2[lane] * ch_w2[lane]) + inp;
            ch_y1[lane - 2] = ch_a[lane] * ((ch_w0[lane] + s2[lane] * ch_w1[lane]) + ch_w2[lane]);
            ch_w2[lane] = ch_w1[lane];
            ch_w1[lane] = ch_w0[lane];
        }
        out_blpf[end - 1] = bw_w0[2];
        out_bhpf[end - 1] = bw_w0[3];
        out_clpf[end - 1] = ch_y1[0] * cl_ep;
        out_chpf[end - 1] = ch_y1[1] * ch_ep;

        start = end;
    }
}

/// Runs the continuous closed-loop grid + transform + control + filter pipeline.
///
/// Matches the frozen `long_horizon_65k` oracle fixture identically.
pub fn run_grid_pipeline_batch(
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
    assert_eq!(in_abc.len(), n * 3);
    assert_eq!(out_pll.len(), n * 6);
    assert_eq!(out_ctrl.len(), n * 4);
    assert_eq!(out_filt.len(), n * 4);
    assert_eq!(out_xform.len(), n * 6);

    #[cfg(feature = "rattle")]
    {
        use crate::rattle::KernelSelector;
        if matches!(
            KernelSelector::active(),
            KernelSelector::Opt | KernelSelector::All
        ) {
            return crate::rattle::run_grid_pipeline_batch_opt(
                in_abc, out_pll, out_ctrl, out_filt, out_xform,
            );
        }
    }

    if n == 0 {
        return GridTelemetry::default();
    }

    // Bucket A backport: L1-tiled (512-frame) fused pipeline combining single-copy `sincosf_pos`,
    // register-hoisted Clarke/Park/Controls/IPark/IClarke, and chunked pipelined `[f32; 4]` IIRs.
    const TWO_PI: f32 = 2.0 * PI;
    const TWO_THIRDS: f32 = 2.0 / 3.0;
    const SQRT3_OVER_2: f32 = 0.8660254037844387;
    const TWO_THIRDS_SQRT3_OVER_2: f32 = TWO_THIRDS * SQRT3_OVER_2;
    const ONE_THIRD: f32 = 1.0 / 3.0;

    let ts = 1.0 / FS;
    let wn = TWO_PI * F_NOM;
    let k_wn = K_SOGI * wn;
    let ts_wn = ts * wn;
    let (mut pll_pi_int, mut pll_x1, mut pll_x2, mut pll_theta) = (0.0f32, 0.0f32, 0.0f32, 0.0f32);
    let (mut pll_freq, mut pll_omega, mut pll_pe) = (F_NOM, wn, 0.0f32);

    let (pi_kp, pi_ki, pi_min, pi_max) = (0.5f32, 0.05f32, -10.0f32, 10.0f32);
    let (mut pi_i1, mut pi_w1) = (0.0f32, 0.0f32);
    let (pid_kp, pid_ki, pid_kd) = (1.5f32, 0.05f32, 0.01f32);
    let (mut pid_last_pos, mut pid_prev_t, mut pid_cum) = (0.0f32, 0.0f32, 0.0f32);
    let mut pid_first = true;
    let (c2_b2, c2_b1, c2_b0, c2_a2, c2_a1, c2_min, c2_max) =
        (0.3f32, 0.2f32, 0.1f32, 0.2f32, 0.1f32, -10.0f32, 10.0f32);
    let (mut c2_e0, mut c2_e1, mut c2_o0, mut c2_o1) = (0.0f32, 0.0f32, 0.0f32, 0.0f32);
    let (c3_b3, c3_b2, c3_b1, c3_b0, c3_a3, c3_a2, c3_a1, c3_min, c3_max) = (
        0.15f32, 0.1f32, 0.05f32, 0.01f32, 0.1f32, 0.05f32, 0.01f32, -10.0f32, 10.0f32,
    );
    let (mut c3_e0, mut c3_e1, mut c3_e2) = (0.0f32, 0.0f32, 0.0f32);
    let (mut c3_o0, mut c3_o1, mut c3_o2) = (0.0f32, 0.0f32, 0.0f32);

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

    let s2 = [2.0f32, -2.0, 2.0, -2.0];
    let bw_a = [b_lpf.a[0], b_hpf.a[0], b_lpf.a[1], b_hpf.a[1]];
    let bw_d1 = [b_lpf.d1[0], b_hpf.d1[0], b_lpf.d1[1], b_hpf.d1[1]];
    let bw_d2 = [b_lpf.d2[0], b_hpf.d2[0], b_lpf.d2[1], b_hpf.d2[1]];
    let mut bw_w0 = [0.0f32; 4];
    let mut bw_w1 = [0.0f32; 4];
    let mut bw_w2 = [0.0f32; 4];

    let ch_a = [c_lpf.a[0], c_hpf.a[0], c_lpf.a[1], c_hpf.a[1]];
    let ch_d1 = [c_lpf.d1[0], c_hpf.d1[0], c_lpf.d1[1], c_hpf.d1[1]];
    let ch_d2 = [c_lpf.d2[0], c_hpf.d2[0], c_lpf.d2[1], c_hpf.d2[1]];
    let mut ch_w0 = [0.0f32; 4];
    let mut ch_w1 = [0.0f32; 4];
    let mut ch_w2 = [0.0f32; 4];
    let cl_ep = c_lpf.ep;
    let ch_ep = c_hpf.ep;

    let mut t_acc = 0.0f32;
    let dt_c = 1.0 / FS;
    let (mut last_al, mut last_be, mut last_ze, mut last_d, mut last_q) = (0.0, 0.0, 0.0, 0.0, 0.0);

    const TILE: usize = 512;
    let mut th_buf = [0.0f32; TILE];
    let mut st_buf = [0.0f32; TILE];
    let mut ct_buf = [0.0f32; TILE];

    let mut tile_start = 0usize;
    while tile_start < n {
        let len = (n - tile_start).min(TILE);

        // Pass 1: Fused SOGI-PLL over tile
        for k in 0..len {
            let idx = tile_start + k;
            let va_in = in_abc[idx * 3];
            let x1_next = pll_x1 + ts * (k_wn * (va_in - pll_x1) - wn * pll_x2);
            let x2_next = pll_x2 + ts_wn * pll_x1;
            pll_x1 = x1_next;
            pll_x2 = x2_next;

            let va = pll_x1;
            let vb = k_wn * pll_x2;
            let (st, ct) = libm_exact::sincosf_pos(pll_theta);
            pll_pe = va * st - vb * ct;
            pll_pi_int += (KI_PLL * pll_pe) * ts;
            let dw = KP_PLL * pll_pe + pll_pi_int;
            pll_omega = wn + dw;
            pll_freq = pll_omega / TWO_PI;
            pll_theta += pll_omega * ts;
            if pll_theta >= TWO_PI {
                while pll_theta >= TWO_PI {
                    pll_theta -= TWO_PI;
                }
            } else if pll_theta < 0.0 {
                while pll_theta < 0.0 {
                    pll_theta += TWO_PI;
                }
            }
            th_buf[k] = pll_theta;
            let op = &mut out_pll[idx * 6..idx * 6 + 6];
            op[0] = pll_freq;
            op[1] = pll_theta;
            op[2] = pll_omega;
            op[3] = va;
            op[4] = vb;
            op[5] = pll_pe;
        }

        // Pass 2: Platform libm sin/cos (auto-fused to sincosf by LLVM)
        for k in 0..len {
            let th = th_buf[k];
            st_buf[k] = th.sin();
            ct_buf[k] = th.cos();
        }

        // Pass 3: Fused Clarke/Park + PI/PID/2P2Z/3P3Z + IPark/IClarke
        for k in 0..len {
            t_acc += dt_c;
            let idx = tile_start + k;
            let va = in_abc[idx * 3];
            let vb = in_abc[idx * 3 + 1];
            let vc = in_abc[idx * 3 + 2];
            let st = st_buf[k];
            let ct = ct_buf[k];

            let alpha = TWO_THIRDS * ((va - 0.5 * vb) - 0.5 * vc);
            let beta = TWO_THIRDS_SQRT3_OVER_2 * (vb - vc);
            let zero = ONE_THIRD * ((va + vb) + vc);
            let d = alpha * ct + beta * st;
            let q = beta * ct - alpha * st;

            let err_d = 1.0 - d;
            let err_q = 0.0 - q;

            let ui = (pi_i1 + pi_ki * err_d) + pi_w1;
            let v1 = pi_kp * err_d + ui;
            let u_pi = v1.min(pi_max).max(pi_min);
            pi_w1 = u_pi - v1;
            pi_i1 = ui;

            let dt_m = t_acc - pid_prev_t;
            let u_pid = if dt_m <= 0.0 {
                0.0
            } else {
                pid_cum += err_q * dt_m;
                let dpos = q - pid_last_pos;
                pid_last_pos = q;
                pid_prev_t = t_acc;
                let p_t = pid_kp * err_q;
                let i_t = pid_ki * pid_cum;
                let d_t = if pid_first {
                    0.0
                } else {
                    (pid_kd * dpos) / dt_m
                };
                pid_first = false;
                (p_t + i_t) + d_t
            };

            let c2_e2 = c2_e1;
            c2_e1 = c2_e0;
            c2_e0 = err_d;
            let c2_o2 = c2_o1;
            c2_o1 = c2_o0;
            let raw2 =
                (((c2_b2 * c2_e2 + c2_b1 * c2_e1) + c2_b0 * c2_e0) + c2_a2 * c2_o2) + c2_a1 * c2_o1;
            let u_2p2z = raw2.min(c2_max).max(c2_min);
            c2_o0 = u_2p2z;

            let c3_e3 = c3_e2;
            c3_e2 = c3_e1;
            c3_e1 = c3_e0;
            c3_e0 = err_q;
            let c3_o3 = c3_o2;
            c3_o2 = c3_o1;
            c3_o1 = c3_o0;
            let raw3 = (((((c3_b3 * c3_e3 + c3_b2 * c3_e2) + c3_b1 * c3_e1) + c3_b0 * c3_e0)
                + c3_a3 * c3_o3)
                + c3_a2 * c3_o2)
                + c3_a1 * c3_o1;
            let u_3p3z = raw3.min(c3_max).max(c3_min);
            c3_o0 = u_3p3z;

            let oc = &mut out_ctrl[idx * 4..idx * 4 + 4];
            oc[0] = u_pi;
            oc[1] = u_pid;
            oc[2] = u_2p2z;
            oc[3] = u_3p3z;

            let ip_a = u_pi * ct - u_2p2z * st;
            let ip_b = u_2p2z * ct + u_pi * st;
            let neg_ip_a = -ip_a;
            let s3_ip_b = 1.732 * ip_b;
            let ox = &mut out_xform[idx * 6..idx * 6 + 6];
            ox[0] = d;
            ox[1] = q;
            ox[2] = zero;
            ox[3] = ip_a;
            ox[4] = 0.5 * (neg_ip_a + s3_ip_b);
            ox[5] = 0.5 * (neg_ip_a - s3_ip_b);

            last_al = alpha;
            last_be = beta;
            last_ze = zero;
            last_d = d;
            last_q = q;
        }

        // Pass 4: Chunked pipelined `[f32; 4]` 4-filter IIR bank over tile
        let mut sub = 0usize;
        while sub < len {
            let g_idx = tile_start + sub;
            if g_idx > 0 && (g_idx % BHPF_RESET_PERIOD == 0) {
                bw_w0[1] = 0.0;
                bw_w0[3] = 0.0;
                bw_w1[1] = 0.0;
                bw_w1[3] = 0.0;
                bw_w2[1] = 0.0;
                bw_w2[3] = 0.0;
            }
            let until_reset = BHPF_RESET_PERIOD - (g_idx % BHPF_RESET_PERIOD);
            let step_len = (len - sub).min(until_reset);
            let sub_end = sub + step_len;

            let x0 = in_abc[g_idx * 3];
            for lane in 0..2 {
                bw_w2[lane] = bw_w1[lane];
                bw_w1[lane] = bw_w0[lane];
                bw_w0[lane] = bw_a[lane] * ((x0 + s2[lane] * bw_w1[lane]) + bw_w2[lane])
                    - bw_d1[lane] * bw_w1[lane]
                    - bw_d2[lane] * bw_w2[lane];
            }
            let mut ch_y0 = [0.0f32; 2];
            for lane in 0..2 {
                ch_w0[lane] = (ch_d1[lane] * ch_w1[lane] + ch_d2[lane] * ch_w2[lane]) + x0;
                ch_y0[lane] = ch_a[lane] * ((ch_w0[lane] + s2[lane] * ch_w1[lane]) + ch_w2[lane]);
                ch_w2[lane] = ch_w1[lane];
                ch_w1[lane] = ch_w0[lane];
            }

            for t in (sub + 1)..sub_end {
                let xt = in_abc[(tile_start + t) * 3];
                let bw_in = [xt, xt, bw_w0[0], bw_w0[1]];
                let mut next_bw = [0.0f32; 4];
                for j in 0..4 {
                    let w2 = bw_w1[j];
                    let w1 = bw_w0[j];
                    next_bw[j] =
                        bw_a[j] * ((bw_in[j] + s2[j] * w1) + w2) - bw_d1[j] * w1 - bw_d2[j] * w2;
                }
                bw_w2 = bw_w1;
                bw_w1 = bw_w0;
                bw_w0 = next_bw;

                let ch_in = [xt, xt, ch_y0[0], ch_y0[1]];
                let mut ch_y = [0.0f32; 4];
                for j in 0..4 {
                    let w0 = (ch_d1[j] * ch_w1[j] + ch_d2[j] * ch_w2[j]) + ch_in[j];
                    ch_y[j] = ch_a[j] * ((w0 + s2[j] * ch_w1[j]) + ch_w2[j]);
                    ch_w2[j] = ch_w1[j];
                    ch_w1[j] = w0;
                    ch_w0[j] = w0;
                }
                ch_y0 = [ch_y[0], ch_y[1]];

                let of = &mut out_filt[(tile_start + t - 1) * 4..(tile_start + t - 1) * 4 + 4];
                of[0] = bw_w0[2];
                of[1] = bw_w0[3];
                of[2] = ch_y[2] * cl_ep;
                of[3] = ch_y[3] * ch_ep;
            }

            for lane in 2..4 {
                let inp = bw_w0[lane - 2];
                bw_w2[lane] = bw_w1[lane];
                bw_w1[lane] = bw_w0[lane];
                bw_w0[lane] = bw_a[lane] * ((inp + s2[lane] * bw_w1[lane]) + bw_w2[lane])
                    - bw_d1[lane] * bw_w1[lane]
                    - bw_d2[lane] * bw_w2[lane];
            }
            let mut ch_y1 = [0.0f32; 2];
            for lane in 2..4 {
                let inp = ch_y0[lane - 2];
                ch_w0[lane] = (ch_d1[lane] * ch_w1[lane] + ch_d2[lane] * ch_w2[lane]) + inp;
                ch_y1[lane - 2] =
                    ch_a[lane] * ((ch_w0[lane] + s2[lane] * ch_w1[lane]) + ch_w2[lane]);
                ch_w2[lane] = ch_w1[lane];
                ch_w1[lane] = ch_w0[lane];
            }
            let of =
                &mut out_filt[(tile_start + sub_end - 1) * 4..(tile_start + sub_end - 1) * 4 + 4];
            of[0] = bw_w0[2];
            of[1] = bw_w0[3];
            of[2] = ch_y1[0] * cl_ep;
            of[3] = ch_y1[1] * ch_ep;

            sub = sub_end;
        }

        tile_start += len;
    }

    GridTelemetry {
        pll_frequency_hz: pll_freq,
        pll_phase_rad: pll_theta,
        pll_omega_rads: pll_omega,
        pll_phase_error: pll_pe,
        clarke_alpha: last_al,
        clarke_beta: last_be,
        clarke_zero: last_ze,
        park_d: last_d,
        park_q: last_q,
    }
}

/// Q30 Schur-Cohn / Jury stability check matching the proved `pll_iir::jury_is_safe_q30` contract.
pub const Q30_ONE: i64 = 1_073_741_824;
pub const Q30_R: i64 = 1_068_373_114;
pub const Q30_EPS: i64 = 1_073_741;

pub fn jury_is_safe_q30(a1: i64, a2: i64) -> bool {
    if a2 >= -Q30_R && a2 <= Q30_R {
        let lim = Q30_ONE + a2 - Q30_EPS;
        a1 >= -lim && a1 <= lim
    } else {
        false
    }
}

pub fn jury_project_q30(a1: i64, a2: i64) -> (i64, i64) {
    let a2_safe = a2.clamp(-Q30_R, Q30_R);
    let lim = Q30_ONE + a2_safe - Q30_EPS;
    let a1_safe = a1.clamp(-lim, lim);
    (a1_safe, a2_safe)
}
