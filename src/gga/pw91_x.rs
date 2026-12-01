//! Perdew & Wang 91 GGA exchange functionals
//!
//! Implements:
//! - `XC_GGA_X_PW91` (ID = 109): Perdew & Wang 91 exchange
//! - `XC_GGA_X_MPW91` (ID = 119): Modified PW91 of Adamo & Barone
//! - `XC_GGA_X_PW91_MOD` (ID = 316): PW91 exchange with higher precision parameters
//!
//! References:
//! - J. P. Perdew, in *Electronic Structure of Solids '91*, edited by P. Ziesche and H. Eschrig (Akademie Verlag, Berlin, 1991), p. 11.
//! - J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)
//! - C. Adamo and V. Barone, J. Chem. Phys. 108, 664 (1998)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, FOUR_THIRDS, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pw91Params {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub f: f64,
    pub alpha: f64,
    pub expo: f64,
}

pub const PARAMS_PW91: Pw91Params = Pw91Params {
    a: 0.19645,
    b: 7.7956,
    c: 0.2743,
    d: -0.1508,
    f: 0.004,
    alpha: 100.0,
    expo: 4.0,
};

pub const PARAMS_MPW91: Pw91Params = Pw91Params {
    a: 0.19925436482652492,
    b: 7.795554179441507,
    c: 0.27821157721542716,
    d: -0.15475478709197044,
    f: 0.002233276157114453,
    alpha: 100.0,
    expo: 3.72,
};

pub const PARAMS_PW91_MOD: Pw91Params = Pw91Params {
    a: 0.196447965321926,
    b: 7.795554179441507,
    c: 0.2742931042969,
    d: -0.1508363141734433,
    f: 0.003968803415078375,
    alpha: 100.0,
    expo: 4.0,
};

#[derive(Debug, Clone)]
pub struct Pw91Exchange {
    spin: Spin,
    id: i32,
    params: Pw91Params,
}

impl Pw91Exchange {
    /// Creates standard Perdew & Wang 91 exchange (XC_GGA_X_PW91, ID = 109)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            id: 109,
            params: PARAMS_PW91,
        }
    }

    /// Creates modified PW91 exchange of Adamo & Barone (XC_GGA_X_MPW91, ID = 119)
    pub fn new_mpw91(spin: Spin) -> Self {
        Self {
            spin,
            id: 119,
            params: PARAMS_MPW91,
        }
    }

    /// Creates PW91 with higher precision parameters (XC_GGA_X_PW91_MOD, ID = 316)
    pub fn new_mod(spin: Spin) -> Self {
        Self {
            spin,
            id: 316,
            params: PARAMS_PW91_MOD,
        }
    }

    pub fn with_mpw_params(spin: Spin, bt: f64, alpha: f64, expo: f64) -> Self {
        let x2s = crate::gga::X2S_SPIN;
        let x_factor_c = 0.9305257363491000250020102180716672510262;
        let beta = 5.0 * (36.0 * std::f64::consts::PI).powf(-5.0 / 3.0);
        Self {
            spin,
            id: 119,
            params: Pw91Params {
                a: 6.0 * bt / x2s,
                b: 1.0 / x2s,
                c: bt / (x_factor_c * x2s * x2s),
                d: -(bt - beta) / (x_factor_c * x2s * x2s),
                f: 1.0e-6 / (x_factor_c * x2s.powf(expo)),
                alpha,
                expo,
            },
        }
    }

    #[inline(always)]
    fn eval_point_unpolarized(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * cbrt_rho;

        let factor_s2 = 4.0 * (3.0 * PI * PI).powf(2.0 / 3.0);
        let rho_8_3 = rho.powf(8.0 / 3.0);
        let s2 = if sigma > MIN_GRADIENT {
            sigma / (factor_s2 * rho_8_3)
        } else {
            0.0
        };

        let (fx, dfx_ds2) = if s2 > 1e-16 {
            let s2_dual = Dual::var(s2);
            let s_dual = s2_dual.sqrt();
            let asinh_term = s_dual * self.params.a * (s_dual * self.params.b).asinh();
            let fnum = Dual::constant(1.0)
                + asinh_term
                + (Dual::constant(self.params.c)
                    + Dual::constant(self.params.d) * (s2_dual * (-self.params.alpha)).exp())
                    * s2_dual;
            let s_expo = if self.params.expo == 4.0 {
                s2_dual * s2_dual
            } else {
                s_dual.powf(self.params.expo)
            };
            let fden = Dual::constant(1.0) + asinh_term + s_expo * self.params.f;
            let fx_dual = fnum / fden;
            (fx_dual.val, fx_dual.der)
        } else {
            (1.0, self.params.c + self.params.d)
        };

        let zk = eps_x0 * fx;
        let ds2_dsigma = 1.0 / (factor_s2 * rho_8_3);
        let vsigma = rho * eps_x0 * dfx_ds2 * ds2_dsigma;
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * s2 * dfx_ds2);

        (zk, vrho, vsigma)
    }
}

impl Functional for Pw91Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("Valid PW91 variant ID")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Pw91Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let (z, _, _) = self.eval_point_unpolarized(rho[i], sigma[i]);
                    zk[i] = z;
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let (za, _, _) = self.eval_point_unpolarized(2.0 * ra, 4.0 * sa);
                        let (zb, _, _) = self.eval_point_unpolarized(2.0 * rb, 4.0 * sb);
                        zk[i] = (ra * za + rb * zb) / rtot;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let (z, vr, vs) = self.eval_point_unpolarized(rho[i], sigma[i]);
                    if let Some(ref mut z_out) = zk {
                        z_out[i] = z;
                    }
                    if let Some(ref mut vr_out) = vrho {
                        vr_out[i] = vr;
                    }
                    if let Some(ref mut vs_out) = vsigma {
                        vs_out[i] = vs;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let (za, vra, vsa) = self.eval_point_unpolarized(2.0 * ra, 4.0 * sa);
                        let (zb, vrb, vsb) = self.eval_point_unpolarized(2.0 * rb, 4.0 * sb);

                        if let Some(ref mut z_out) = zk {
                            z_out[i] = (ra * za + rb * zb) / rtot;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * i] = vra;
                            vr_out[2 * i + 1] = vrb;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * i] = 2.0 * vsa;
                            vs_out[3 * i + 1] = 0.0;
                            vs_out[3 * i + 2] = 2.0 * vsb;
                        }
                    } else {
                        if let Some(ref mut z_out) = zk {
                            z_out[i] = 0.0;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * i] = 0.0;
                            vr_out[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * i] = 0.0;
                            vs_out[3 * i + 1] = 0.0;
                            vs_out[3 * i + 2] = 0.0;
                        }
                    }
                }
            }
        }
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
        unimplemented!("PW91 fxc (2nd derivatives) not yet implemented");
    }
}
