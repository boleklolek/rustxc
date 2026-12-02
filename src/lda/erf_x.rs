//! Short-range LDA exchange with error function kernel (XC_LDA_X_ERF, ID = 546)
//!
//! References:
//! - P. M. W. Gill, R. D. Adamson, and J. A. Pople, Mol. Phys. 88, 1005 (1996)
//! - J. Toulouse, A. Savin, and H.-J. Flad, Int. J. Quantum Chem. 100, 1047 (2004)
//! - Y. Tawada, T. Tsuneda, S. Yanagisawa, T. Yanai, and K. Hirao, J. Chem. Phys. 120, 8425 (2004)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone)]
pub struct ErfLdaExchange {
    id: i32,
    spin: Spin,
    omega: f64,
}

impl ErfLdaExchange {
    pub fn new(spin: Spin) -> Self {
        Self::with_omega(spin, 0.3)
    }

    pub fn new_hyb(spin: Spin) -> Self {
        Self { id: 653, spin, omega: 0.3 }
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self { id: 546, spin, omega }
    }

    pub fn omega(&self) -> f64 {
        self.omega
    }

    pub fn set_omega(&mut self, omega: f64) {
        self.omega = omega;
    }

    #[inline(always)]
    pub(crate) fn attenuation_erf_dual(a: Dual) -> Dual {
        if a.val < 1.35 {
            let pi = std::f64::consts::PI;
            let aux1 = (Dual::constant(0.5) / a).erf() * pi.sqrt();
            let aux2 = (Dual::constant(-0.25) / (a * a)).expm1();
            let aux3 = a * a * aux2 * 2.0 + 0.5;
            let t1 = a * (-aux3 + aux2);
            let t2 = a * (8.0 / 3.0);
            -(t2 * (aux1 + t1 * 2.0)) + 1.0
        } else {
            let t3 = a;
            let t4 = t3.powf(-14.0);
            let t5 = t3.powf(-12.0);
            let t6 = t3.powf(-10.0);
            let t7 = t3.powf(-8.0);
            let t8 = t3.powf(-6.0);
            let t9 = t3.powf(-4.0);
            t4 * (1.0 / 44590694400.0) - t5 * (1.0 / 1073479680.0) + t6 * (1.0 / 28385280.0)
                - t7 * (1.0 / 829440.0)
                + t8 * (1.0 / 26880.0)
                - t9 * (1.0 / 960.0)
                + t3.powf(-2.0) * (1.0 / 36.0)
        }
    }

    #[inline(always)]
    pub(crate) fn eval_channel_dual_omega(rho_s: Dual, omega: f64) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let pi = std::f64::consts::PI;
        let kf = (rho_s * (6.0 * pi * pi)).cbrt();
        let a = Dual::constant(omega) / (kf * 2.0);

        let att = Self::attenuation_erf_dual(a);

        let two_cbrt = 2.0_f64.powf(1.0 / 3.0);
        let rho_4_3 = rho_s.powf(4.0 / 3.0);
        rho_4_3 * att * (-CX_SLATER * two_cbrt)
    }

    #[inline(always)]
    pub(crate) fn eval_channel_dv_omega<const N: usize>(
        rho_s: crate::autodiff::DualVec<N>,
        omega: f64,
    ) -> crate::autodiff::DualVec<N> {
        if rho_s.val <= MIN_DENSITY {
            return crate::autodiff::DualVec::constant(0.0);
        }
        let pi = std::f64::consts::PI;
        let kf = (rho_s * (6.0 * pi * pi)).cbrt();
        let a = crate::autodiff::DualVec::constant(omega) / (kf * 2.0);
        let att = crate::mgga::common::attenuation_erf_dv(a);
        let two_cbrt = 2.0_f64.powf(1.0 / 3.0);
        let rho_4_3 = rho_s.powf(4.0 / 3.0);
        rho_4_3 * att * (-CX_SLATER * two_cbrt)
    }

    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual) -> Dual {
        Self::eval_channel_dual_omega(rho_s, self.omega)
    }

    #[inline(always)]
    fn eval_spin_channel(&self, rho_s: f64) -> (f64, f64) {
        if rho_s <= MIN_DENSITY {
            return (0.0, 0.0);
        }

        let e_val = self.eval_channel_dual(Dual::constant(rho_s)).val;
        let de_drho = self.eval_channel_dual(Dual::var(rho_s)).der;
        (e_val, de_drho)
    }
}

impl Functional for ErfLdaExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("XC_LDA_X_ERF info must exist")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for ErfLdaExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let (ea, _) = self.eval_spin_channel(0.5 * r);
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
                    let (ea, _) = self.eval_spin_channel(ra);
                    let (eb, _) = self.eval_spin_channel(rb);
                    zk[i] = (ea + eb) / r_tot;
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
    ) {
        let mut zk_out = zk;
        let mut vrho_out = vrho;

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
                        continue;
                    }

                    let (ea, de_drho_a) = self.eval_spin_channel(0.5 * r);

                    if let Some(ref mut z) = zk_out {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho_out {
                        vr[i] = de_drho_a;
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
                        continue;
                    }

                    let (ea, dea_drho) = self.eval_spin_channel(ra);
                    let (eb, deb_drho) = self.eval_spin_channel(rb);

                    if let Some(ref mut z) = zk_out {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho_out {
                        vr[2 * i] = dea_drho;
                        vr[2 * i + 1] = deb_drho;
                    }
                }
            }
        }
    }
}
