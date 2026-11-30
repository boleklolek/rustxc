//! Keal & Tozer GGA exchange functional (XC_GGA_X_KT1, ID = 145)
//!
//! References:
//! - T. W. Keal and D. J. Tozer, J. Chem. Phys. 119, 3015 (2003)

use crate::constants::{CX_SLATER, FOUR_THIRDS, MIN_DENSITY, ONE_THIRD, TWO_CBRT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static KT1_X_INFO: FunctionalInfo = FunctionalInfo {
    id: 145,
    codename: "XC_GGA_X_KT1",
    name: "Exchange part of Keal and Tozer version 1",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: true,
        kxc: false,
        lxc: false,
    },
    references: &["T. W. Keal and D. J. Tozer, J. Chem. Phys. 119, 3015 (2003)"],
    doi: &["10.1063/1.1590634"],
};

#[derive(Debug, Clone)]
pub struct Kt1Exchange {
    spin: Spin,
    gamma: f64,
    delta: f64,
}

impl Kt1Exchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            gamma: -0.006,
            delta: 0.1,
        }
    }

    pub fn with_params(spin: Spin, gamma: f64, delta: f64) -> Self {
        Self { spin, gamma, delta }
    }

    #[inline(always)]
    fn eval_channel(&self, n: f64, sigma: f64) -> (f64, f64, f64) {
        if n <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let n13 = n.powf(ONE_THIRD);
        let n43 = n * n13;
        let denom = n43 + self.delta;
        let denom2 = denom * denom;

        let cx_spin = CX_SLATER * TWO_CBRT;
        let e_lda = -cx_spin * n43;
        let de_lda_dn = -FOUR_THIRDS * cx_spin * n13;

        let delta_e = self.gamma * sigma / denom;
        let e_tot = e_lda + delta_e;

        let de_dn = de_lda_dn - FOUR_THIRDS * self.gamma * sigma * n13 / denom2;
        let de_dsigma = self.gamma / denom;

        (e_tot, de_dn, de_dsigma)
    }
}

impl Functional for Kt1Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &KT1_X_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Kt1Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let (ea, _, _) = self.eval_channel(0.5 * r, 0.25 * sigma[i]);
                    zk[i] = (2.0 * ea) / r;
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let (ea, _, _) = self.eval_channel(ra, sigma[3 * i]);
                    let (eb, _, _) = self.eval_channel(rb, sigma[3 * i + 2]);
                    zk[i] = (ea + eb) / r_tot;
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
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        continue;
                    }
                    let (ea, de_dn, de_ds) = self.eval_channel(0.5 * r, 0.25 * sigma[i]);
                    if let Some(ref mut z) = zk {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho {
                        vr[i] = de_dn;
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[i] = 0.5 * de_ds;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        continue;
                    }
                    let (ea, de_dra, de_dsa) = self.eval_channel(ra, sigma[3 * i]);
                    let (eb, de_drb, de_dsb) = self.eval_channel(rb, sigma[3 * i + 2]);
                    if let Some(ref mut z) = zk {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = de_dra;
                        vr[2 * i + 1] = de_drb;
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = de_dsa;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = de_dsb;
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
