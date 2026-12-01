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

/// Wigner-Seitz radius prefactor $(3 / (4\pi))^{1/3}$
pub const RS_FACTOR: f64 = 0.6203504908994000166680068120477781673508;

/// Spin-channel 3D Dirac exchange prefactor: $\frac{3}{4} (6/\pi)^{1/3}$
pub const X_FACTOR_C: f64 = 0.9305257363491000250020102180716672510262;

/// Spin-channel 3D Thomas-Fermi kinetic prefactor: $\frac{3}{10} (6\pi^2)^{2/3}$
pub const K_FACTOR_C: f64 = 4.557799872345597137288163759599305358515;

/// Reduced gradient conversion factor for spin-channel variable $x_\sigma = |\nabla\rho_\sigma| / \rho_\sigma^{4/3}$:
/// $s = x_\sigma \cdot \text{X2S\_SPIN}$ where $\text{X2S\_SPIN} = \frac{1}{2 (6\pi^2)^{1/3}}$
pub const X2S_SPIN: f64 = 0.1282782438530421943003109254455883701296;

/// $\text{X2S\_SPIN}^2$
pub const X2S_SPIN_SQ: f64 = X2S_SPIN * X2S_SPIN;

/// Standard PBE correlation $\beta \approx 0.06672455060314922$
pub const BETA_PBE: f64 = 0.06672455060314922;

/// Standard PBE correlation $\gamma = (1 - \ln 2) / \pi^2$
pub const GAMMA_PBE: f64 = 0.03109069086965489503494086371273;

/// Standard PBE exchange $\mu = \beta \pi^2 / 3$
pub const MU_PBE: f64 = 0.2195149727645171;

/// Gradient expansion exchange $\mu_{\text{GE}} = 10/81$
pub const MU_GE: f64 = 10.0 / 81.0;

/// Standard PBE exchange $\kappa = 0.804$
pub const KAPPA_PBE: f64 = 0.8040;

/// 16-point Gauss-Legendre quadrature nodes on $[0, 1]$
pub const GL16_X: [f64; 16] = [
    0.005299532504175034, 0.027712488463383712, 0.06718439880608413,  0.12229779582249848,
    0.19106187779867812,  0.2709916111713863,   0.35919822461037054,  0.45249374508118127,
    0.5475062549188187,   0.6408017753896295,   0.7290083888286137,   0.8089381222013219,
    0.8777022041775015,   0.9328156011939159,   0.9722875115366163,   0.994700467495825,
];

/// 16-point Gauss-Legendre quadrature weights on $[0, 1]$
pub const GL16_W: [f64; 16] = [
    0.013576229705877047, 0.031126761969323946, 0.04757925584124639,  0.062314485627766936,
    0.07479799440828837,  0.08457825969750127,  0.09130170752246179,  0.09472530522753425,
    0.09472530522753425,  0.09130170752246179,  0.08457825969750127,  0.07479799440828837,
    0.062314485627766936, 0.04757925584124639,  0.031126761969323946, 0.013576229705877047,
];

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
