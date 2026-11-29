//! Mathematical and physical constants for exchange-correlation functionals.

use std::f64::consts::PI;

/// Density threshold below which density is treated as zero to prevent singularities
pub const MIN_DENSITY: f64 = 1.0e-15;

/// Gradient threshold
pub const MIN_GRADIENT: f64 = 1.0e-15;

/// Constant $C_x = \frac{3}{4} \left(\frac{3}{\pi}\right)^{1/3} \approx 0.7385587663820224$
pub const CX_SLATER: f64 = 0.738558766382022405884236043743;

/// $2^{1/3} \approx 1.259921049894873164767$
pub const TWO_CBRT: f64 = 1.259921049894873164767210607278;

/// $4/3$
pub const FOUR_THIRDS: f64 = 4.0 / 3.0;

/// $1/3$
pub const ONE_THIRD: f64 = 1.0 / 3.0;

/// $4/9$
pub const FOUR_NINTHS: f64 = 4.0 / 9.0;

/// $2/3$
pub const TWO_THIRDS: f64 = 2.0 / 3.0;

/// Computes Wigner-Seitz radius $r_s = \left(\frac{3}{4\pi\rho}\right)^{1/3}$
#[inline(always)]
pub fn rs(rho: f64) -> f64 {
    if rho < MIN_DENSITY {
        0.0
    } else {
        (3.0 / (4.0 * PI * rho)).cbrt()
    }
}

/// Derivative of $r_s$ with respect to $\rho$: $\frac{d r_s}{d \rho} = -\frac{r_s}{3\rho}$
#[inline(always)]
pub fn drs_drho(rho: f64, rs_val: f64) -> f64 {
    if rho < MIN_DENSITY {
        0.0
    } else {
        -rs_val / (3.0 * rho)
    }
}

/// Second derivative of $r_s$ with respect to $\rho$: $\frac{d^2 r_s}{d \rho^2} = \frac{4 r_s}{9\rho^2}$
#[inline(always)]
pub fn d2rs_drho2(rho: f64, rs_val: f64) -> f64 {
    if rho < MIN_DENSITY {
        0.0
    } else {
        4.0 * rs_val / (9.0 * rho * rho)
    }
}
