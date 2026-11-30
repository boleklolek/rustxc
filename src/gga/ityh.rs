//! Short-range recipe B88 exchange functional with erf attenuation (XC_GGA_X_ITYH, ID = 529)
//!
//! References:
//! - H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao, J. Chem. Phys. 115, 3540 (2001)

use crate::autodiff::Dual;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static ITYH_INFO: FunctionalInfo = FunctionalInfo {
    id: 529,
    codename: "XC_GGA_X_ITYH",
    name: "Short-range recipe for B88 functional - erf",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao, J. Chem. Phys. 115, 3540 (2001)",
    ],
    doi: &["10.1063/1.1388041"],
};

const M_CBRTPI: f64 = 1.464591887561523263020142527263790391739;
const M_CBRT2: f64 = 1.259921049894873164767210607278228350570;
const M_CBRT3: f64 = 1.442249570307408382321638310780109588392;

#[derive(Debug, Clone)]
pub struct ItyhExchange {
    spin: Spin,
    omega: f64,
    beta: f64,
}

impl ItyhExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            omega: 0.2,
            beta: 0.0042,
        }
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self {
            spin,
            omega,
            beta: 0.0042,
        }
    }

    pub fn omega(&self) -> f64 {
        self.omega
    }

    pub fn set_omega(&mut self, omega: f64) {
        self.omega = omega;
    }

    /// Evaluates exchange energy density $e_{x,\sigma}(\rho_\sigma, \sigma_{\sigma\sigma})$ for a single spin channel
    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual, sigma_s: Dual) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let s = sigma_s.sqrt();
        let rho_4_3 = rho_s.powf(4.0 / 3.0);
        let x = s / rho_4_3;

        let asinh_x = x.asinh();
        let b_t3 = x * asinh_x * (6.0 * self.beta) + 1.0;
        let b_t4 = 2.0_f64.powf(2.0 / 3.0) * M_CBRTPI / M_CBRT3;
        let f_b88 = (b_t4 / b_t3) * (x * x) * (2.0 / 3.0 * self.beta) + 1.0;

        let a = (f_b88.sqrt() * (self.omega / (6.0 * M_CBRT2) * (3.0 / std::f64::consts::PI).powf(2.0 / 3.0)))
            * rho_s.powf(-1.0 / 3.0);

        let hc1 = if a.val < 1.35 {
            let aux1 = (Dual::constant(0.5) / a).erf() * std::f64::consts::PI.sqrt();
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
        };

        rho_4_3 * (f_b88 * hc1 * (-CX_SLATER * M_CBRT2))
    }

    #[inline(always)]
    fn eval_spin_channel(&self, rho_s: f64, sigma_s: f64) -> (f64, f64, f64) {
        if rho_s <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let e_val = self.eval_channel_dual(Dual::constant(rho_s), Dual::constant(sigma_s)).val;
        let de_drho = self.eval_channel_dual(Dual::var(rho_s), Dual::constant(sigma_s)).der;
        let de_dsigma = if sigma_s <= MIN_GRADIENT {
            0.0
        } else {
            self.eval_channel_dual(Dual::constant(rho_s), Dual::var(sigma_s)).der
        };

        (e_val, de_drho, de_dsigma)
    }
}

impl Functional for ItyhExchange {
    fn info(&self) -> &FunctionalInfo {
        &ITYH_INFO
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for ItyhExchange {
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[i] = 0.0;
                        }
                        continue;
                    }
                    let s = sigma[i];
                    let (ea, de_drho, de_dsigma) = self.eval_spin_channel(0.5 * r, 0.25 * s);
                    if let Some(ref mut z) = zk {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho {
                        vr[i] = de_drho;
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[i] = 0.5 * de_dsigma;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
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
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let (ea, de_dra, de_dsa) = self.eval_spin_channel(ra, sa);
                    let (eb, de_drb, de_dsb) = self.eval_spin_channel(rb, sb);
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
