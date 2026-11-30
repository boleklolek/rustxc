//! Regularized-Restored SCAN meta-GGA correlation functional (XC_MGGA_C_R2SCAN, ID = 498)
//!
//! References:
//! - J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)

use std::f64::consts::PI;

use crate::constants::MIN_DENSITY;
use crate::lda::Pw92Correlation;
use crate::traits::{Functional, LdaFunctional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static R2SCAN_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 498,
    codename: "XC_MGGA_C_R2SCAN",
    name: "r2SCAN (regularized restored SCAN correlation)",
    family: Family::Mgga,
    kind: Kind::Correlation,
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
pub struct R2scanCorrelation {
    spin: Spin,
    eta: f64,
    c1c: f64,
    c2c: f64,
    dc: f64,
    pw92: Pw92Correlation,
}

impl R2scanCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            eta: 1.0e-3,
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
        let alpha_bar = (alpha * alpha * alpha) / (alpha * alpha + self.eta);

        let fc = if alpha_bar < 1.0 {
            let arg = -self.c1c * alpha_bar / (1.0 - alpha_bar).max(1.0e-14);
            arg.exp()
        } else {
            let arg = self.c2c / (1.0 - alpha_bar).min(-1.0e-14);
            -self.dc * arg.exp()
        };

        // In r2SCAN: ec0 is single-orbital bound, ec1 is uniform electron gas
        let ec0 = -0.044; // single orbital limit
        let ec1 = ec_lda;

        ec1 + fc * (ec0 - ec1)
    }
}

impl Functional for R2scanCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &R2SCAN_C_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for R2scanCorrelation {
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
