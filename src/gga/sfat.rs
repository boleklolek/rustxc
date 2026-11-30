//! Short-range recipe for B88 and PBE functionals with Yukawa attenuation
//!
//! Implements:
//! - `XC_GGA_X_SFAT` (ID = 530): Short-range B88 functional with Yukawa kernel
//! - `XC_GGA_X_SFAT_PBE` (ID = 601): Short-range PBE functional with Yukawa kernel
//!
//! References:
//! - A. Savin, in Recent Developments and Applications of Modern Density Functional Theory, edited by J. M. Seminario (Elsevier, Amsterdam, 1996), pp. 327-380
//! - Y. Akinaga and S. Ten-no, Chem. Phys. Lett. 462, 348 (2008)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const M_CBRTPI: f64 = 1.464591887561523263020142527263790391739;
const M_CBRT2: f64 = 1.259921049894873164767210607278228350570;
const M_CBRT3: f64 = 1.442249570307408382321638310780109588392;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SfatKind {
    B88,
    Pbe,
}

#[derive(Debug, Clone)]
pub struct SfatExchange {
    spin: Spin,
    id: i32,
    omega: f64,
    kind: SfatKind,
    beta: f64,
}

impl SfatExchange {
    pub fn new_b88(spin: Spin) -> Self {
        Self {
            spin,
            id: 530,
            omega: 0.44,
            kind: SfatKind::B88,
            beta: 0.0042,
        }
    }

    pub fn new_pbe(spin: Spin) -> Self {
        Self {
            spin,
            id: 601,
            omega: 0.44,
            kind: SfatKind::Pbe,
            beta: 0.0042,
        }
    }

    pub fn with_omega(spin: Spin, id: i32, omega: f64) -> Self {
        let kind = if id == 601 { SfatKind::Pbe } else { SfatKind::B88 };
        Self {
            spin,
            id,
            omega,
            kind,
            beta: 0.0042,
        }
    }

    pub fn omega(&self) -> f64 {
        self.omega
    }

    pub fn set_omega(&mut self, omega: f64) {
        self.omega = omega;
    }

    #[inline(always)]
    fn attenuation_yukawa_dual(a: Dual) -> Dual {
        if a.val < 1.92 {
            let inv_a = Dual::constant(1.0) / a;
            let inv_a2 = inv_a * inv_a;
            let log_term = inv_a2.ln_1p();
            let bracket = a * 0.25 * (Dual::constant(1.0) - (a * a + 3.0) * log_term);
            Dual::constant(1.0) - a * (8.0 / 3.0) * (inv_a.atan() + bracket)
        } else {
            let a2 = a * a;
            let a4 = a2 * a2;
            let a6 = a4 * a2;
            let a8 = a4 * a4;
            let a10 = a8 * a2;
            let a12 = a8 * a4;
            let a14 = a8 * a6;
            let a16 = a8 * a8;
            let a18 = a16 * a2;
            let a20 = a16 * a4;
            let a22 = a16 * a6;
            let a24 = a16 * a8;
            let a26 = a16 * a10;
            let a28 = a16 * a12;
            let a30 = a16 * a14;
            let a32 = a16 * a16;
            let a34 = a32 * a2;

            Dual::constant(1.0 / 9.0) / a2
                - Dual::constant(1.0 / 30.0) / a4
                + Dual::constant(1.0 / 70.0) / a6
                - Dual::constant(1.0 / 135.0) / a8
                + Dual::constant(1.0 / 231.0) / a10
                - Dual::constant(1.0 / 364.0) / a12
                + Dual::constant(1.0 / 540.0) / a14
                - Dual::constant(1.0 / 765.0) / a16
                + Dual::constant(1.0 / 1045.0) / a18
                - Dual::constant(1.0 / 1386.0) / a20
                + Dual::constant(1.0 / 1794.0) / a22
                - Dual::constant(1.0 / 2275.0) / a24
                + Dual::constant(1.0 / 2835.0) / a26
                - Dual::constant(1.0 / 3480.0) / a28
                + Dual::constant(1.0 / 4216.0) / a30
                - Dual::constant(1.0 / 5049.0) / a32
                + Dual::constant(1.0 / 5985.0) / a34
        }
    }

    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual, sigma_s: Dual) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let s = sigma_s.sqrt();
        let rho_4_3 = rho_s.powf(4.0 / 3.0);
        let x = s / rho_4_3;

        let f_enh = match self.kind {
            SfatKind::B88 => {
                let asinh_x = x.asinh();
                let b_t3 = x * asinh_x * (6.0 * self.beta) + 1.0;
                let b_t4 = 2.0_f64.powf(2.0 / 3.0) * M_CBRTPI / M_CBRT3;
                (b_t4 / b_t3) * (x * x) * (2.0 / 3.0 * self.beta) + 1.0
            }
            SfatKind::Pbe => {
                let pi = std::f64::consts::PI;
                let p = x / (2.0 * (6.0 * pi * pi).cbrt());
                let kappa = 0.804;
                let mu = 0.2195149727645171;
                Dual::constant(1.0 + kappa) - Dual::constant(kappa) / (p * p * (mu / kappa) + 1.0)
            }
        };

        let a = (f_enh.sqrt()
            * (self.omega / (6.0 * M_CBRT2) * (3.0 / std::f64::consts::PI).powf(2.0 / 3.0)))
            * rho_s.powf(-1.0 / 3.0);

        let att = Self::attenuation_yukawa_dual(a);
        rho_4_3 * (f_enh * att * (-CX_SLATER * M_CBRT2))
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

impl Functional for SfatExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("FunctionalInfo must exist for SFAT")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for SfatExchange {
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
