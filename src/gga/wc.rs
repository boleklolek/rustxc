//! Wu & Cohen GGA exchange functional (XC_GGA_X_WC, ID = 118)
//!
//! References:
//! - Z. Wu and R. E. Cohen, Phys. Rev. B 73, 235116 (2006)

use std::f64::consts::PI;

use crate::constants::{CX_SLATER, FOUR_THIRDS, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static WC_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 118,
    codename: "XC_GGA_X_WC",
    name: "Wu & Cohen",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["Z. Wu and R. E. Cohen, Phys. Rev. B 73, 235116 (2006)"],
    doi: &["10.1103/PhysRevB.73.235116"],
};

const MU_GE: f64 = 10.0 / 81.0;
const WC_MU: f64 = 0.2195149727645171;
const WC_C: f64 = (146.0 / 2025.0) * (4.0 / 9.0) - (73.0 / 405.0) * (2.0 / 3.0) + (WC_MU - MU_GE);
const WC_KAPPA: f64 = 0.8040;

#[derive(Debug, Clone)]
pub struct WcExchange {
    spin: Spin,
}

impl WcExchange {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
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

        let t = s2;
        let exp_neg_t = (-t).exp();
        let w = MU_GE * t + (WC_MU - MU_GE) * t * exp_neg_t + (WC_C * t * t).ln_1p();
        let w_prime = MU_GE + (WC_MU - MU_GE) * (1.0 - t) * exp_neg_t + (2.0 * WC_C * t) / (1.0 + WC_C * t * t);

        let aux = WC_KAPPA + w;
        let fx = 1.0 + WC_KAPPA * w / aux;
        let kappa_over_aux = WC_KAPPA / aux;
        let dfx_dt = kappa_over_aux * kappa_over_aux * w_prime;

        let zk = eps_x0 * fx;
        let ds2_dsigma = 1.0 / (factor_s2 * rho_8_3);
        let vsigma = rho * eps_x0 * dfx_dt * ds2_dsigma;
        let vrho = eps_x0 * (FOUR_THIRDS * fx - (8.0 / 3.0) * s2 * dfx_dt);

        (zk, vrho, vsigma)
    }
}

impl Functional for WcExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &WC_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for WcExchange {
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
                        let ea = ra * za;
                        let eb = rb * zb;
                        zk[i] = (ea + eb) / rtot;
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
                            let ea = ra * za;
                            let eb = rb * zb;
                            z_out[i] = (ea + eb) / rtot;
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
    }
}
