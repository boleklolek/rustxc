//! B97 / HCTH / wB97 / BMK / N12 / GAM GGA and Hybrid-GGA functionals (36 functionals):
//! - `gga_xc_b97.c` (24): B97, B97_1, B97_2, B97_D, B97_3C, B97_K, B97_3,
//!   HCTH_93, HCTH_120, HCTH_147, HCTH_407, SB98_1A..2C, B97_GGA1, HCTH_P14,
//!   HCTH_P76, HCTH_407P, B97_1P, HLE16, DLB97
//! - `hyb_gga_xc_wb97.c` (5): WB97, WB97X, WB97X_V, WB97X_D, WB97X_D3
//! - `gga_c_bmk.c` (6): N12, N12_SX, GAM, BMK, TAU_HCTH, HYB_TAU_HCTH
//! - `gga_c_hcth_a.c` (1): HCTH_A correlation

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::gga::eval_gga_from_spin_dual;
use crate::lda::erf_x::ErfLdaExchange;
use crate::lda::modern_c::PmgbCorrelation;
use crate::lda::rs_3d_dual;
use crate::lda::vwn::vwn5_dual;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy)]
enum B97ExchangeMode {
    None,
    Slater([f64; 5]),
    Erf { c_x: [f64; 5], omega: f64 },
}

#[derive(Debug, Clone, Copy)]
enum B97LdaCorr {
    Pw92Orig,
    Vwn5,
}

#[derive(Debug, Clone)]
pub struct B97Functional {
    id: i32,
    spin: Spin,
    x_mode: B97ExchangeMode,
    c_lda: B97LdaCorr,
    c_ss: [f64; 5],
    c_ab: [f64; 5],
}

impl B97Functional {
    pub fn from_id(id: i32, spin: Spin) -> Option<Self> {
        let mk_xc = |c_x, c_ss, c_ab| Self {
            id,
            spin,
            x_mode: B97ExchangeMode::Slater(c_x),
            c_lda: B97LdaCorr::Pw92Orig,
            c_ss,
            c_ab,
        };
        let mk_wb97 = |c_x, c_ss, c_ab, omega| Self {
            id,
            spin,
            x_mode: B97ExchangeMode::Erf { c_x, omega },
            c_lda: B97LdaCorr::Pw92Orig,
            c_ss,
            c_ab,
        };
        let mk_c = |c_ss, c_ab| Self {
            id,
            spin,
            x_mode: B97ExchangeMode::None,
            c_lda: B97LdaCorr::Pw92Orig,
            c_ss,
            c_ab,
        };

        let f = match id {
            // === gga_xc_b97.c (24 functionals) ===
            ids::XC_HYB_GGA_XC_B97 => mk_xc(
                [0.8094, 0.5073, 0.7481, 0.0, 0.0],
                [0.1737, 2.3487, -2.4868, 0.0, 0.0],
                [0.9454, 0.7471, -4.5961, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_B97_1 => mk_xc(
                [0.789518, 0.573805, 0.660975, 0.0, 0.0],
                [0.0820011, 2.71681, -2.87103, 0.0, 0.0],
                [0.955689, 0.788552, -5.47869, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_B97_2 => mk_xc(
                [0.827642, 0.04784, 1.76125, 0.0, 0.0],
                [0.585808, -0.691682, 0.394796, 0.0, 0.0],
                [0.999849, 1.40626, -7.4406, 0.0, 0.0],
            ),
            ids::XC_GGA_XC_B97_D => mk_xc(
                [1.08662, -0.52127, 3.25429, 0.0, 0.0],
                [0.2234, -1.56208, 1.94293, 0.0, 0.0],
                [0.69041, 6.3027, -14.9712, 0.0, 0.0],
            ),
            ids::XC_GGA_XC_B97_3C => mk_xc(
                [1.076616, -0.469912, 3.322442, 0.0, 0.0],
                [0.543788, -1.444420, 1.637436, 0.0, 0.0],
                [0.635047, 5.532103, -15.301575, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_B97_K => mk_xc(
                [0.507863, 1.46873, -1.51301, 0.0, 0.0],
                [0.12355, 2.65399, -3.20694, 0.0, 0.0],
                [1.58613, -6.20977, 6.46106, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_B97_3 => mk_xc(
                [0.7334648, 0.292527, 3.338789, -10.51158, 10.60907],
                [0.5623649, -1.32298, 6.359191, -7.464002, 1.827082],
                [1.13383, -2.811967, 7.431302, -1.969342, -11.74423],
            ),
            ids::XC_GGA_XC_HCTH_93 => mk_xc(
                [1.0932, -0.744056, 5.5992, -6.78549, 4.49357],
                [0.222601, -0.0338622, -0.012517, -0.802496, 1.55396],
                [0.729974, 3.35287, -11.543, 8.08564, -4.47857],
            ),
            ids::XC_GGA_XC_HCTH_120 => mk_xc(
                [1.09163, -0.747215, 5.07833, -4.10746, 1.17173],
                [0.489508, -0.260699, 0.432917, -1.99247, 2.48531],
                [0.51473, 6.92982, -24.7073, 23.1098, -11.3234],
            ),
            ids::XC_GGA_XC_HCTH_147 => mk_xc(
                [1.09025, -0.799194, 5.57212, -5.8676, 3.04544],
                [0.562576, 0.0171436, -1.30636, 1.05747, 0.885429],
                [0.542352, 7.01464, -28.3822, 35.0329, -20.4284],
            ),
            ids::XC_GGA_XC_HCTH_407 => mk_xc(
                [1.08184, -0.518339, 3.42562, -2.62901, 2.28855],
                [1.18777, -2.40292, 5.61741, -9.17923, 6.24798],
                [0.589076, 4.42374, -19.2218, 42.5721, -42.0052],
            ),
            ids::XC_HYB_GGA_XC_SB98_1A => mk_xc(
                [0.845975, 0.228183, 0.749949, 0.0, 0.0],
                [-0.817637, -0.054676, 0.592163, 0.0, 0.0],
                [0.975483, 0.398379, -3.7354, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_SB98_1B => mk_xc(
                [0.800103, -0.084192, 1.47742, 0.0, 0.0],
                [1.44946, -2.37073, 2.13564, 0.0, 0.0],
                [0.977621, 0.931199, -4.76973, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_SB98_1C => mk_xc(
                [0.810936, 0.49609, 0.772385, 0.0, 0.0],
                [0.262077, 2.12576, -2.30465, 0.0, 0.0],
                [0.939269, 0.898121, -4.91276, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_SB98_2A => mk_xc(
                [0.7492, 0.402322, 0.620779, 0.0, 0.0],
                [1.26686, 1.67146, -1.22565, 0.0, 0.0],
                [0.964641, 0.050527, -3.01966, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_SB98_2B => mk_xc(
                [0.770587, 0.180767, 0.955246, 0.0, 0.0],
                [0.170473, 1.24051, -0.862711, 0.0, 0.0],
                [0.965362, 0.8633, -4.61778, 0.0, 0.0],
            ),
            ids::XC_HYB_GGA_XC_SB98_2C => mk_xc(
                [0.790194, 0.400271, 0.832857, 0.0, 0.0],
                [-0.120163, 2.82332, -2.59412, 0.0, 0.0],
                [0.934715, 1.14105, -5.33398, 0.0, 0.0],
            ),
            ids::XC_GGA_XC_B97_GGA1 => mk_xc(
                [1.1068, -0.8765, 4.2639, 0.0, 0.0],
                [0.4883, -2.117, 2.3235, 0.0, 0.0],
                [0.7961, 5.706, -14.982, 0.0, 0.0],
            ),
            ids::XC_GGA_XC_HCTH_P14 => mk_xc(
                [1.03161, -0.360781, 3.51994, -4.95944, 2.41165],
                [2.82414, 0.0318843, -1.78512, 2.39795, -0.876909],
                [0.0821827, 4.56466, -13.5529, 13.382, -3.17493],
            ),
            ids::XC_GGA_XC_HCTH_P76 => mk_xc(
                [1.16525, -0.583033, 2.51769, 3.81278, -5.45906],
                [-3.92143, -1.10098, -0.091405, -0.859723, 2.07184],
                [0.192949, -5.73335, 50.8757, -135.475, 101.268],
            ),
            ids::XC_GGA_XC_HCTH_407P => mk_xc(
                [1.08018, -0.4117, 2.4368, 1.389, -1.3529],
                [0.80302, -1.0479, 4.9807, -12.89, 9.6446],
                [0.73604, 3.027, -10.075, 20.611, -29.418],
            ),
            ids::XC_HYB_GGA_XC_B97_1P => mk_xc(
                [0.8773, 0.2149, 1.5204, 0.0, 0.0],
                [0.2228, 1.3678, -1.5068, 0.0, 0.0],
                [0.9253, 2.027, -7.3431, 0.0, 0.0],
            ),
            ids::XC_GGA_XC_HLE16 => mk_xc(
                [1.3523, -0.64792375, 4.282025, -3.2862625, 2.8606875],
                [0.593885, -1.20146, 2.808705, -4.589615, 3.12399],
                [0.294538, 2.21187, -9.6109, 21.28605, -21.0026],
            ),
            ids::XC_GGA_XC_DLB97 => mk_xc(
                [1.0, 2.53490826, -1.10285303, 0.72671204, 0.0],
                [1.0, -12.30309938, 18.77585453, -8.69005644, 0.0],
                [1.0, -9.08688969, -1.23683738, 3.27806838, 0.0],
            ),

            // === hyb_gga_xc_wb97.c (5 functionals) ===
            ids::XC_HYB_GGA_XC_WB97 => mk_wb97(
                [1.00000e+00, 1.13116e+00, -2.74915e+00, 1.20900e+01, -5.71642e+00],
                [1.00000e+00, -2.55352e+00, 1.18926e+01, -2.69452e+01, 1.70927e+01],
                [1.00000e+00, 3.99051e+00, -1.70066e+01, 1.07292e+00, 8.88211e+00],
                0.4,
            ),
            ids::XC_HYB_GGA_XC_WB97X => mk_wb97(
                [8.42294e-01, 7.26479e-01, 1.04760e+00, -5.70635e+00, 1.32794e+01],
                [1.00000e+00, -4.33879e+00, 1.82308e+01, -3.17430e+01, 1.72901e+01],
                [1.00000e+00, 2.37031e+00, -1.13995e+01, 6.58405e+00, -3.78132e+00],
                0.3,
            ),
            ids::XC_HYB_GGA_XC_WB97X_V => mk_wb97(
                [0.833, 0.603, 1.194, 0.0, 0.0],
                [0.556, -0.257, 0.0, 0.0, 0.0],
                [1.219, -1.850, 0.0, 0.0, 0.0],
                0.3,
            ),
            ids::XC_HYB_GGA_XC_WB97X_D => mk_wb97(
                [7.77964e-01, 6.61160e-01, 5.74541e-01, -5.25671e+00, 1.16386e+01],
                [1.00000e+00, -6.90539e+00, 3.13343e+01, -5.10533e+01, 2.64423e+01],
                [1.00000e+00, 1.79413e+00, -1.20477e+01, 1.40847e+01, -8.50809e+00],
                0.2,
            ),
            ids::XC_HYB_GGA_XC_WB97X_D3 => mk_wb97(
                [0.804272, 0.698900, 0.508940, -3.744903, 10.060790],
                [1.000000, -4.868902, 21.295726, -36.020866, 19.177018],
                [1.000000, 2.433266, -15.446008, 17.644390, -8.879494],
                0.25,
            ),

            // === gga_c_bmk.c (6 functionals) ===
            ids::XC_GGA_C_N12 => mk_c(
                [1.00000e+00, -5.53170e+00, 3.07958e+01, -5.64196e+01, 3.21250e+01],
                [1.00000e+00, 3.24511e+00, -2.52893e+01, 1.44407e+01, 1.96870e+01],
            ),
            ids::XC_GGA_C_N12_SX => mk_c(
                [2.63373e+00, -1.05450e+00, -7.29853e-01, 4.94024e+00, -7.31760e+00],
                [8.33615e-01, 3.24128e+00, -1.06407e+01, -1.60471e+01, 2.51047e+01],
            ),
            ids::XC_GGA_C_GAM => mk_c(
                [0.231765, 0.575592, -3.43391, -5.77281, 9.52448],
                [0.860548, -2.94135, 15.4176, -5.99825, -23.4119],
            ),
            ids::XC_GGA_C_BMK => mk_c(
                [-2.19098, 23.8939, -44.3303, 22.5982, 0.0],
                [1.22334, -3.4631, 10.0731, -11.1974, 0.0],
            ),
            ids::XC_GGA_C_TAU_HCTH => mk_c(
                [0.41385, -0.9086, -0.0549, 1.7480, 0.0],
                [0.65262, 6.3638, -14.080, -3.3755, 0.0],
            ),
            ids::XC_GGA_C_HYB_TAU_HCTH => mk_c(
                [0.18600, 3.9782, -7.0694, 3.4747, 0.0],
                [0.80490, 3.8388, -13.547, 3.9133, 0.0],
            ),

            // === gga_c_hcth_a.c (1 functional) ===
            ids::XC_GGA_C_HCTH_A => Self {
                id,
                spin,
                x_mode: B97ExchangeMode::None,
                c_lda: B97LdaCorr::Vwn5,
                c_ss: [0.0136823, 0.268920, -0.550769, 1.03947, 0.0],
                c_ab: [0.836897, 1.72051, -2.78498, -4.57504, 0.0],
            },

            _ => return None,
        };
        Some(f)
    }
}

#[inline(always)]
fn b97_g(gamma: f64, c: &[f64; 5], p: Dual) -> Dual {
    let gp = p * gamma;
    let u = gp / (gp + 1.0);
    // Horner evaluation: c0 + u*(c1 + u*(c2 + u*(c3 + u*c4)))
    Dual::constant(c[0])
        + u * (Dual::constant(c[1])
            + u * (Dual::constant(c[2]) + u * (Dual::constant(c[3]) + u * c[4])))
}

#[inline(always)]
fn eval_lda_c(kind: B97LdaCorr, rs: Dual, zeta: Dual) -> Dual {
    match kind {
        B97LdaCorr::Pw92Orig => PmgbCorrelation::f_pw_dual(rs, zeta, false),
        B97LdaCorr::Vwn5 => vwn5_dual(rs, zeta),
    }
}

impl Functional for B97Functional {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("B97 info exists")
    }
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for B97Functional {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, sigma, Some(zk), None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        let x_mode = self.x_mode;
        let c_lda = self.c_lda;
        let c_ss = self.c_ss;
        let c_ab = self.c_ab;
        let c_spin_x = -CX_SLATER * 2.0_f64.powf(1.0 / 3.0);

        eval_gga_from_spin_dual(self.spin, np, rho, sigma, zk, vrho, vsigma, |ra, rb, saa, _sab, sbb| {
            let has_a = ra.val > MIN_DENSITY;
            let has_b = rb.val > MIN_DENSITY;

            let xa2 = if has_a { saa / ra.powf(8.0 / 3.0) } else { Dual::constant(0.0) };
            let xb2 = if has_b { sbb / rb.powf(8.0 / 3.0) } else { Dual::constant(0.0) };

            let mut e_tot = Dual::constant(0.0);

            // Exchange part
            match x_mode {
                B97ExchangeMode::None => {}
                B97ExchangeMode::Slater(c_x) => {
                    if has_a {
                        e_tot = e_tot + ra.powf(4.0 / 3.0) * c_spin_x * b97_g(0.004, &c_x, xa2);
                    }
                    if has_b {
                        e_tot = e_tot + rb.powf(4.0 / 3.0) * c_spin_x * b97_g(0.004, &c_x, xb2);
                    }
                }
                B97ExchangeMode::Erf { c_x, omega } => {
                    if has_a {
                        e_tot = e_tot
                            + ErfLdaExchange::eval_channel_dual_omega(ra, omega)
                                * b97_g(0.004, &c_x, xa2);
                    }
                    if has_b {
                        e_tot = e_tot
                            + ErfLdaExchange::eval_channel_dual_omega(rb, omega)
                                * b97_g(0.004, &c_x, xb2);
                    }
                }
            }

            // Correlation part (Stoll decomposition of LDA correlation)
            let rtot = ra + rb;
            let zeta = (ra - rb) / rtot;
            let e_lda_tot = rtot * eval_lda_c(c_lda, rs_3d_dual(rtot), zeta);
            let e_aa = if has_a {
                ra * eval_lda_c(c_lda, rs_3d_dual(ra), Dual::constant(1.0))
            } else {
                Dual::constant(0.0)
            };
            let e_bb = if has_b {
                rb * eval_lda_c(c_lda, rs_3d_dual(rb), Dual::constant(1.0))
            } else {
                Dual::constant(0.0)
            };
            let e_ab = e_lda_tot - e_aa - e_bb;

            if has_a {
                e_tot = e_tot + e_aa * b97_g(0.2, &c_ss, xa2);
            }
            if has_b {
                e_tot = e_tot + e_bb * b97_g(0.2, &c_ss, xb2);
            }
            if has_a && has_b {
                e_tot = e_tot + e_ab * b97_g(0.006, &c_ab, (xa2 + xb2) * 0.5);
            }

            e_tot
        });
    }

    fn eval_fxc(
        &self,
        _np: usize,
        _rho: &[f64],
        _sigma: &[f64],
        _v2rho2: Option<&mut [f64]>,
        _v2rhosigma: Option<&mut [f64]>,
        _v2sigma2: Option<&mut [f64]>,
    ) {
    }
}
