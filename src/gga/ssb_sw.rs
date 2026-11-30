//! Swart, Sola and Bickelhaupt correction to PBE (XC_GGA_X_SSB_SW, ID = 90)
//!
//! References:
//! - M. Swart, M. Sola, and F. M. Bickelhaupt, J. Chem. Phys. 131, 094103 (2009)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const M_CBRT2: f64 = 1.259921049894873164767210607278228350570;

#[derive(Debug, Clone)]
pub struct SsbSwExchange {
    spin: Spin,
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub e: f64,
}

impl SsbSwExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            a: 1.05151,
            b: 0.191458,
            c: 0.254433,
            d: 0.180708,
            e: 4.036674,
        }
    }

    pub fn with_params(spin: Spin, a: f64, b: f64, c: f64, d: f64, e: f64) -> Self {
        Self { spin, a, b, c, d, e }
    }

    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual, sigma_s: Dual) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let s = sigma_s.sqrt();
        let rho_4_3 = rho_s.powf(4.0 / 3.0);
        let x = s / rho_4_3;

        let pi = std::f64::consts::PI;
        let p = x / (2.0 * (6.0 * pi * pi).cbrt());
        let p2 = p * p;
        let p4 = p2 * p2;

        let fx = Dual::constant(self.a) + (p2 * self.b) / (p2 * self.c + 1.0)
            - (p2 * self.d) / (p4 * self.e + 1.0);

        rho_4_3 * (fx * (-CX_SLATER * M_CBRT2))
    }

    #[inline(always)]
    fn eval_spin_channel(&self, rho_s: f64, sigma_s: f64) -> (f64, f64, f64) {
        if rho_s <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let e_val = self
            .eval_channel_dual(Dual::constant(rho_s), Dual::constant(sigma_s))
            .val;
        let de_drho = self
            .eval_channel_dual(Dual::var(rho_s), Dual::constant(sigma_s))
            .der;
        let de_dsigma = if sigma_s <= MIN_GRADIENT {
            0.0
        } else {
            self.eval_channel_dual(Dual::constant(rho_s), Dual::var(sigma_s))
                .der
        };

        (e_val, de_drho, de_dsigma)
    }
}

impl Functional for SsbSwExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(90).expect("XC_GGA_X_SSB_SW info must exist")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for SsbSwExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let s = sigma[i];
                    let (ea, _, _) = self.eval_spin_channel(0.5 * r, 0.25 * s);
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
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let (ea, _, _) = self.eval_spin_channel(ra, sa);
                    let (eb, _, _) = self.eval_spin_channel(rb, sb);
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
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        let mut zk_out = zk;
        let mut vrho_out = vrho;
        let mut vsigma_out = vsigma;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk_out {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho_out {
                            vr[i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma_out {
                            vs[i] = 0.0;
                        }
                        continue;
                    }

                    let s = sigma[i];
                    let (ea, de_drho_a, de_dsigma_a) = self.eval_spin_channel(0.5 * r, 0.25 * s);

                    if let Some(ref mut z) = zk_out {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho_out {
                        vr[i] = de_drho_a;
                    }
                    if let Some(ref mut vs) = vsigma_out {
                        vs[i] = 0.5 * de_dsigma_a;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk_out {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho_out {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma_out {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        continue;
                    }

                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let (ea, dea_drho, dea_dsigma) = self.eval_spin_channel(ra, sa);
                    let (eb, deb_drho, deb_dsigma) = self.eval_spin_channel(rb, sb);

                    if let Some(ref mut z) = zk_out {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho_out {
                        vr[2 * i] = dea_drho;
                        vr[2 * i + 1] = deb_drho;
                    }
                    if let Some(ref mut vs) = vsigma_out {
                        vs[3 * i] = dea_dsigma;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = deb_dsigma;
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
