//! Tao, Perdew, Staroverov & Scuseria (TPSS) meta-GGA correlation functional (XC_MGGA_C_TPSS, ID = 231)
//!
//! References:
//! - J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)

use crate::constants::MIN_DENSITY;
use crate::gga::PbeCorrelation;
use crate::traits::{Functional, GgaFunctional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static TPSS_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 231,
    codename: "XC_MGGA_C_TPSS",
    name: "Tao, Perdew, Staroverov & Scuseria (TPSS correlation)",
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
        "J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)",
    ],
    doi: &["10.1103/PhysRevLett.91.146401"],
};

#[derive(Debug, Clone)]
pub struct TpssCorrelation {
    spin: Spin,
    d: f64,
    pbe_c: PbeCorrelation,
}

impl TpssCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            d: 2.8,
            pbe_c: PbeCorrelation::new(spin),
        }
    }

    #[inline(always)]
    fn eval_point(&self, rho: f64, sigma: f64, tau: f64, ec_pbe: f64) -> f64 {
        if rho <= MIN_DENSITY || tau <= MIN_DENSITY {
            return ec_pbe;
        }

        let tau_w = sigma / (8.0 * rho);
        let z = (tau_w / tau).clamp(0.0, 1.0);
        let z3 = z * z * z;

        // eps_c_TPSS = eps_c_PBE * (1 + d * eps_c_PBE * z^3)
        ec_pbe * (1.0 + self.d * ec_pbe * z3)
    }
}

impl Functional for TpssCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &TPSS_C_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssCorrelation {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        let mut ec_pbe = vec![0.0; np];
        self.pbe_c.eval_exc(np, rho, sigma, &mut ec_pbe);

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        zk[i] = self.eval_point(r, sigma[i], tau[i], ec_pbe[i]);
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
                        zk[i] = self.eval_point(rtot, stot, ttot, ec_pbe[i]);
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

        let mut ec_buf = [0.0];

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
                        self.pbe_c.eval_exc(1, &[r + h_r], &[s], &mut ec_buf);
                        let ep = (r + h_r) * self.eval_point(r + h_r, s, t, ec_buf[0]);

                        self.pbe_c.eval_exc(1, &[r - h_r], &[s], &mut ec_buf);
                        let em = (r - h_r) * self.eval_point(r - h_r, s, t, ec_buf[0]);

                        vr[i] = (ep - em) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        self.pbe_c.eval_exc(1, &[r], &[s + h_s], &mut ec_buf);
                        let ep = r * self.eval_point(r, s + h_s, t, ec_buf[0]);

                        self.pbe_c.eval_exc(1, &[r], &[s - h_s], &mut ec_buf);
                        let em = r * self.eval_point(r, s - h_s, t, ec_buf[0]);

                        vs[i] = (ep - em) / (2.0 * h_s);
                    }

                    if let Some(ref mut vt) = vtau {
                        self.pbe_c.eval_exc(1, &[r], &[s], &mut ec_buf);
                        let ep = r * self.eval_point(r, s, t + h_t, ec_buf[0]);
                        let em = r * self.eval_point(r, s, t - h_t, ec_buf[0]);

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
                        self.pbe_c.eval_exc(1, &[ra + h_r, rb], &sigma[3*i..3*i+3], &mut ec_buf);
                        let ep_a = (rtot + h_r) * self.eval_point(rtot + h_r, stot, ttot, ec_buf[0]);

                        self.pbe_c.eval_exc(1, &[ra - h_r, rb], &sigma[3*i..3*i+3], &mut ec_buf);
                        let em_a = (rtot - h_r) * self.eval_point(rtot - h_r, stot, ttot, ec_buf[0]);
                        vr[2 * i] = (ep_a - em_a) / (2.0 * h_r);

                        self.pbe_c.eval_exc(1, &[ra, rb + h_r], &sigma[3*i..3*i+3], &mut ec_buf);
                        let ep_b = (rtot + h_r) * self.eval_point(rtot + h_r, stot, ttot, ec_buf[0]);

                        self.pbe_c.eval_exc(1, &[ra, rb - h_r], &sigma[3*i..3*i+3], &mut ec_buf);
                        let em_b = (rtot - h_r) * self.eval_point(rtot - h_r, stot, ttot, ec_buf[0]);
                        vr[2 * i + 1] = (ep_b - em_b) / (2.0 * h_r);
                    }

                    if let Some(ref mut vs) = vsigma {
                        self.pbe_c.eval_exc(1, &[ra, rb], &sigma[3*i..3*i+3], &mut ec_buf);
                        let ep = rtot * self.eval_point(rtot, stot + h_s, ttot, ec_buf[0]);
                        let em = rtot * self.eval_point(rtot, stot - h_s, ttot, ec_buf[0]);
                        let val_vs = (ep - em) / (2.0 * h_s);
                        vs[3 * i] = val_vs;
                        vs[3 * i + 1] = 2.0 * val_vs;
                        vs[3 * i + 2] = val_vs;
                    }

                    if let Some(ref mut vt) = vtau {
                        self.pbe_c.eval_exc(1, &[ra, rb], &sigma[3*i..3*i+3], &mut ec_buf);
                        let ep = rtot * self.eval_point(rtot, stot, ttot + h_t, ec_buf[0]);
                        let em = rtot * self.eval_point(rtot, stot, ttot - h_t, ec_buf[0]);
                        let val_vt = (ep - em) / (2.0 * h_t);
                        vt[2 * i] = val_vt;
                        vt[2 * i + 1] = val_vt;
                    }
                }
            }
        }
    }
}
