//! Regularized-Restored SCAN meta-GGA exchange functional (XC_MGGA_X_R2SCAN, ID = 497)
//!
//! References:
//! - J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)

use std::f64::consts::PI;

use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static R2SCAN_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 497,
    codename: "XC_MGGA_X_R2SCAN",
    name: "r2SCAN (regularized restored SCAN exchange)",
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
        "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)",
    ],
    doi: &["10.1021/acs.jpclett.0c02405"],
};

#[derive(Debug, Clone)]
pub struct R2scanExchange {
    spin: Spin,
    c1x: f64,
    c2x: f64,
    dx: f64,
    hx0: f64,
    k1: f64,
    mu_ak: f64,
    eta: f64,
}

impl R2scanExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            c1x: 0.667,
            c2x: 0.8,
            dx: 1.24,
            hx0: 1.174,
            k1: 0.065,
            mu_ak: 10.0 / 81.0,
            eta: 1.0e-3,
        }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * PI * PI).powf(2.0 / 3.0)
    }

    /// Evaluates energy density for a single spin channel
    #[inline(always)]
    fn eval_channel_energy(&self, rho: f64, sigma: f64, tau: f64) -> f64 {
        if rho <= MIN_DENSITY {
            return 0.0;
        }

        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * (2.0_f64).powf(ONE_THIRD) * cbrt_rho;

        // k_F = (6*pi^2*rho)^(1/3) for single spin channel
        let kf = (6.0 * PI * PI * rho).powf(ONE_THIRD);
        let s2 = if sigma > MIN_GRADIENT {
            sigma / (4.0 * kf * kf * rho * rho)
        } else {
            0.0
        };

        // tau_W = sigma / (8 * rho)
        let tau_w = if sigma > MIN_GRADIENT {
            sigma / (8.0 * rho)
        } else {
            0.0
        };

        // tau_unif = C_F * (2*rho)^(5/3) / 2
        let tau_unif = self.cf() * (2.0 * rho).powf(5.0 / 3.0) * 0.5;

        // alpha = (tau - tau_W) / tau_unif
        let tau_eff = tau.max(tau_w);
        let alpha = (tau_eff - tau_w) / tau_unif.max(1.0e-15);

        // Regularized alpha_bar = alpha^3 / (alpha^2 + eta)
        let alpha_bar = (alpha * alpha * alpha) / (alpha * alpha + self.eta);

        // Interpolation function fx(alpha_bar)
        let fx = if alpha_bar < 1.0 {
            let arg = -self.c1x * alpha_bar / (1.0 - alpha_bar).max(1.0e-14);
            arg.exp()
        } else {
            let arg = self.c2x / (1.0 - alpha_bar).min(-1.0e-14);
            -self.dx * arg.exp()
        };

        // hx1 = 1 + k1 - k1 / (1 + x / k1) with x = mu_AK * s^2
        let x = self.mu_ak * s2;
        let hx1 = 1.0 + self.k1 - self.k1 / (1.0 + x / self.k1);

        // Fx = hx1 + fx * (hx0 - hx1)
        let fx_enh = hx1 + fx * (self.hx0 - hx1);

        // Energy density e = rho * eps_x0 * Fx
        rho * eps_x0 * fx_enh
    }
}

impl Functional for R2scanExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &R2SCAN_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for R2scanExchange {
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
