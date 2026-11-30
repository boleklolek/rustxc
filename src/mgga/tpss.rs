//! Tao, Perdew, Staroverov & Scuseria (TPSS) meta-GGA exchange functional (XC_MGGA_X_TPSS, ID = 202)
//!
//! References:
//! - J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)

use std::f64::consts::PI;

use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static TPSS_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 202,
    codename: "XC_MGGA_X_TPSS",
    name: "Tao, Perdew, Staroverov & Scuseria (TPSS exchange)",
    family: Family::Mgga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)",
    ],
    doi: &["10.1103/PhysRevLett.91.146401"],
};

#[derive(Debug, Clone)]
pub struct TpssExchange {
    spin: Spin,
    kappa: f64,
    mu: f64,
    c: f64,
    e: f64,
}

impl TpssExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            kappa: 0.804,
            mu: 0.2195149727645171,
            c: 1.59096,
            e: 1.537,
        }
    }

    #[inline(always)]
    fn eval_channel_energy(&self, rho: f64, sigma: f64, tau: f64) -> f64 {
        if rho <= MIN_DENSITY {
            return 0.0;
        }

        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * (2.0_f64).powf(ONE_THIRD) * cbrt_rho;

        let kf = (6.0 * PI * PI * rho).powf(ONE_THIRD);
        let p = if sigma > MIN_GRADIENT {
            sigma / (4.0 * kf * kf * rho * rho)
        } else {
            0.0
        };

        let tau_w = if sigma > MIN_GRADIENT {
            sigma / (8.0 * rho)
        } else {
            0.0
        };

        let z = if tau > MIN_DENSITY {
            (tau_w / tau).clamp(0.0, 1.0)
        } else {
            0.0
        };

        let z2 = z * z;
        let c_term = self.c * z2 / ((1.0 + z2) * (1.0 + z2));
        let q_tilde = (9.0 / 20.0) * (z - 1.0) / (1.0 + 0.4 * (1.0 - z)).sqrt();

        let sqrt_e = self.e.sqrt();
        let term1 = (10.0 / 81.0 + c_term) * p;
        let term2 = (146.0 / 2025.0) * q_tilde * q_tilde;
        let term3 = -(73.0 / 405.0) * q_tilde * (0.5 * (0.6 * z).powi(2) + 0.5 * p * p).sqrt();
        let term4 = (1.0 / self.kappa) * (10.0_f64 / 81.0).powi(2) * p * p;
        let term5 = 2.0 * sqrt_e * (10.0 / 81.0) * (0.6 * z).powi(2);
        let term6 = self.e * self.mu * p.powi(3);

        let denom = (1.0 + sqrt_e * p).powi(2);
        let x = (term1 + term2 + term3 + term4 + term5 + term6) / denom;

        let fx = 1.0 + self.kappa - self.kappa / (1.0 + x / self.kappa);

        rho * eps_x0 * fx
    }
}

impl Functional for TpssExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &TPSS_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssExchange {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        let e = 2.0 * self.eval_channel_energy(0.5 * r, 0.25 * sigma[i], 0.5 * tau[i]);
                        zk[i] = e / r;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot > MIN_DENSITY {
                        let ea = self.eval_channel_energy(ra, sigma[3 * i], tau[2 * i]);
                        let eb = self.eval_channel_energy(rb, sigma[3 * i + 2], tau[2 * i + 1]);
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
        lapl: Option<&[f64]>,
        tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        _vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(ref mut z) = zk {
            self.eval_exc(np, rho, sigma, lapl, tau, z);
        }

        let h_r = 1.0e-6;
        let h_s = 1.0e-6;
        let h_t = 1.0e-6;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    let s = sigma[i];
                    let t = tau[i];

                    if r <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }

                    if let Some(ref mut vr) = vrho {
                        let ep = 2.0 * self.eval_channel_energy(0.5 * (r + h_r), 0.25 * s, 0.5 * t);
                        let em = 2.0 * self.eval_channel_energy(0.5 * (r - h_r), 0.25 * s, 0.5 * t);
                        vr[i] = (ep - em) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        let ep = 2.0 * self.eval_channel_energy(0.5 * r, 0.25 * (s + h_s), 0.5 * t);
                        let em = 2.0 * self.eval_channel_energy(0.5 * r, 0.25 * (s - h_s), 0.5 * t);
                        vs[i] = (ep - em) / (2.0 * h_s);
                    }

                    if let Some(ref mut vt) = vtau {
                        let ep = 2.0 * self.eval_channel_energy(0.5 * r, 0.25 * s, 0.5 * (t + h_t));
                        let em = 2.0 * self.eval_channel_energy(0.5 * r, 0.25 * s, 0.5 * (t - h_t));
                        vt[i] = (ep - em) / (2.0 * h_t);
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let saa = sigma[3 * i];
                    let sbb = sigma[3 * i + 2];
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }

                    if let Some(ref mut vr) = vrho {
                        let ep_a = self.eval_channel_energy(ra + h_r, saa, ta);
                        let em_a = self.eval_channel_energy(ra - h_r, saa, ta);
                        vr[2 * i] = (ep_a - em_a) / (2.0 * h_r);

                        let ep_b = self.eval_channel_energy(rb + h_r, sbb, tb);
                        let em_b = self.eval_channel_energy(rb - h_r, sbb, tb);
                        vr[2 * i + 1] = (ep_b - em_b) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        let ep_aa = self.eval_channel_energy(ra, saa + h_s, ta);
                        let em_aa = self.eval_channel_energy(ra, saa - h_s, ta);
                        vs[3 * i] = (ep_aa - em_aa) / (2.0 * h_s);
                        vs[3 * i + 1] = 0.0;

                        let ep_bb = self.eval_channel_energy(rb, sbb + h_s, tb);
                        let em_bb = self.eval_channel_energy(rb, sbb - h_s, tb);
                        vs[3 * i + 2] = (ep_bb - em_bb) / (2.0 * h_s);
                    }

                    if let Some(ref mut vt) = vtau {
                        let ep_ta = self.eval_channel_energy(ra, saa, ta + h_t);
                        let em_ta = self.eval_channel_energy(ra, saa, ta - h_t);
                        vt[2 * i] = (ep_ta - em_ta) / (2.0 * h_t);

                        let ep_tb = self.eval_channel_energy(rb, sbb, tb + h_t);
                        let em_tb = self.eval_channel_energy(rb, sbb, tb - h_t);
                        vt[2 * i + 1] = (ep_tb - em_tb) / (2.0 * h_t);
                    }
                }
            }
        }
    }
}
