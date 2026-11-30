//! Strongly Constrained and Appropriately Normed (SCAN) meta-GGA functionals
//! (XC_MGGA_X_SCAN, ID = 263; XC_MGGA_C_SCAN, ID = 267)
//!
//! References:
//! - J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)

use std::f64::consts::PI;

use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD};
use crate::lda::Pw92Correlation;
use crate::traits::{Functional, LdaFunctional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static SCAN_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 263,
    codename: "XC_MGGA_X_SCAN",
    name: "SCAN (meta-GGA exchange)",
    family: Family::Mgga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)"],
    doi: &["10.1103/PhysRevLett.115.036402"],
};

pub static SCAN_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 267,
    codename: "XC_MGGA_C_SCAN",
    name: "SCAN (meta-GGA correlation)",
    family: Family::Mgga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. Sun, A. Ruzsinszky, and J. P. Perdew, Phys. Rev. Lett. 115, 036402 (2015)"],
    doi: &["10.1103/PhysRevLett.115.036402"],
};

#[derive(Debug, Clone)]
pub struct ScanExchange {
    spin: Spin,
    c1x: f64,
    c2x: f64,
    dx: f64,
    hx0: f64,
    k1: f64,
    mu_ak: f64,
}

impl ScanExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            c1x: 0.667,
            c2x: 0.8,
            dx: 1.24,
            hx0: 1.174,
            k1: 0.065,
            mu_ak: 10.0 / 81.0,
        }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * PI * PI).powf(2.0 / 3.0)
    }

    #[inline(always)]
    fn eval_channel_energy(&self, rho: f64, sigma: f64, tau: f64) -> f64 {
        if rho <= MIN_DENSITY {
            return 0.0;
        }

        let cbrt_rho = rho.powf(ONE_THIRD);
        let eps_x0 = -CX_SLATER * (2.0_f64).powf(ONE_THIRD) * cbrt_rho;

        let kf = (6.0 * PI * PI * rho).powf(ONE_THIRD);
        let s2 = if sigma > MIN_GRADIENT {
            sigma / (4.0 * kf * kf * rho * rho)
        } else {
            0.0
        };

        let tau_w = if sigma > MIN_GRADIENT {
            sigma / (8.0 * rho)
        } else {
            0.0
        };

        let tau_unif = self.cf() * (2.0 * rho).powf(5.0 / 3.0) * 0.5;
        let tau_eff = tau.max(tau_w);
        let alpha = (tau_eff - tau_w) / tau_unif.max(1.0e-15);

        let fx = if alpha < 1.0 {
            let arg = -self.c1x * alpha / (1.0 - alpha).max(1.0e-14);
            arg.exp()
        } else {
            let arg = self.c2x / (1.0 - alpha).min(-1.0e-14);
            -self.dx * arg.exp()
        };

        let x = self.mu_ak * s2;
        let hx1 = 1.0 + self.k1 - self.k1 / (1.0 + x / self.k1);
        let fx_enh = hx1 + fx * (self.hx0 - hx1);

        rho * eps_x0 * fx_enh
    }
}

impl Functional for ScanExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &SCAN_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanExchange {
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

#[derive(Debug, Clone)]
pub struct ScanCorrelation {
    spin: Spin,
    c1c: f64,
    c2c: f64,
    dc: f64,
    pw92: Pw92Correlation,
}

impl ScanCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            c1c: 0.64,
            c2c: 1.5,
            dc: 0.7,
            pw92: Pw92Correlation::new(spin),
        }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * PI * PI).powf(2.0 / 3.0)
    }

    #[inline(always)]
    fn eval_point(&self, rho: f64, sigma: f64, tau: f64, ec_lda: f64) -> f64 {
        if rho <= MIN_DENSITY {
            return 0.0;
        }

        let tau_w = sigma / (8.0 * rho);
        let tau_unif = self.cf() * rho.powf(5.0 / 3.0);
        let tau_eff = tau.max(tau_w);

        let alpha = (tau_eff - tau_w) / tau_unif.max(1.0e-15);

        let fc = if alpha < 1.0 {
            let arg = -self.c1c * alpha / (1.0 - alpha).max(1.0e-14);
            arg.exp()
        } else {
            let arg = self.c2c / (1.0 - alpha).min(-1.0e-14);
            -self.dc * arg.exp()
        };

        let ec0 = -0.044;
        let ec1 = ec_lda;

        ec1 + fc * (ec0 - ec1)
    }
}

impl Functional for ScanCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &SCAN_C_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanCorrelation {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        let mut ec_lda = vec![0.0; np];
        self.pw92.eval_exc(np, rho, &mut ec_lda);

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        zk[i] = self.eval_point(r, sigma[i], tau[i], ec_lda[i]);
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
                        let stot = sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2];
                        let ttot = tau[2 * i] + tau[2 * i + 1];
                        zk[i] = self.eval_point(rtot, stot, ttot, ec_lda[i]);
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

        let mut ec_lda_buf = [0.0];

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
                        self.pw92.eval_exc(1, &[r + h_r], &mut ec_lda_buf);
                        let ep = (r + h_r) * self.eval_point(r + h_r, s, t, ec_lda_buf[0]);

                        self.pw92.eval_exc(1, &[r - h_r], &mut ec_lda_buf);
                        let em = (r - h_r) * self.eval_point(r - h_r, s, t, ec_lda_buf[0]);

                        vr[i] = (ep - em) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        self.pw92.eval_exc(1, &[r], &mut ec_lda_buf);
                        let ep = r * self.eval_point(r, s + h_s, t, ec_lda_buf[0]);
                        let em = r * self.eval_point(r, s - h_s, t, ec_lda_buf[0]);
                        vs[i] = (ep - em) / (2.0 * h_s);
                    }

                    if let Some(ref mut vt) = vtau {
                        self.pw92.eval_exc(1, &[r], &mut ec_lda_buf);
                        let ep = r * self.eval_point(r, s, t + h_t, ec_lda_buf[0]);
                        let em = r * self.eval_point(r, s, t - h_t, ec_lda_buf[0]);
                        vt[i] = (ep - em) / (2.0 * h_t);
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    let stot = sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2];
                    let ttot = tau[2 * i] + tau[2 * i + 1];

                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[3 * i] = 0.0; vs[3 * i + 1] = 0.0; vs[3 * i + 2] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }

                    if let Some(ref mut vr) = vrho {
                        self.pw92.eval_exc(1, &[ra + h_r, rb], &mut ec_lda_buf);
                        let ep_a = (rtot + h_r) * self.eval_point(rtot + h_r, stot, ttot, ec_lda_buf[0]);

                        self.pw92.eval_exc(1, &[ra - h_r, rb], &mut ec_lda_buf);
                        let em_a = (rtot - h_r) * self.eval_point(rtot - h_r, stot, ttot, ec_lda_buf[0]);
                        vr[2 * i] = (ep_a - em_a) / (2.0 * h_r);

                        self.pw92.eval_exc(1, &[ra, rb + h_r], &mut ec_lda_buf);
                        let ep_b = (rtot + h_r) * self.eval_point(rtot + h_r, stot, ttot, ec_lda_buf[0]);

                        self.pw92.eval_exc(1, &[ra, rb - h_r], &mut ec_lda_buf);
                        let em_b = (rtot - h_r) * self.eval_point(rtot - h_r, stot, ttot, ec_lda_buf[0]);
                        vr[2 * i + 1] = (ep_b - em_b) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        self.pw92.eval_exc(1, &[ra, rb], &mut ec_lda_buf);
                        let ep = rtot * self.eval_point(rtot, stot + h_s, ttot, ec_lda_buf[0]);
                        let em = rtot * self.eval_point(rtot, stot - h_s, ttot, ec_lda_buf[0]);
                        let val_vs = (ep - em) / (2.0 * h_s);
                        vs[3 * i] = val_vs;
                        vs[3 * i + 1] = 2.0 * val_vs;
                        vs[3 * i + 2] = val_vs;
                    }

                    if let Some(ref mut vt) = vtau {
                        self.pw92.eval_exc(1, &[ra, rb], &mut ec_lda_buf);
                        let ep = rtot * self.eval_point(rtot, stot, ttot + h_t, ec_lda_buf[0]);
                        let em = rtot * self.eval_point(rtot, stot, ttot - h_t, ec_lda_buf[0]);
                        let val_vt = (ep - em) / (2.0 * h_t);
                        vt[2 * i] = val_vt;
                        vt[2 * i + 1] = val_vt;
                    }
                }
            }
        }
    }
}
