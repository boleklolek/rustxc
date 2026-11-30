//! Short-range recipe B88 exchange functional with erf attenuation (XC_GGA_X_ITYH, ID = 529)
//! and short-range recipe for OPTX functional (XC_GGA_X_ITYH_OPTX, ID = 622)
//!
//! References:
//! - H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao, J. Chem. Phys. 115, 3540 (2001)
//! - N. C. Handy and A. J. Cohen, Mol. Phys. 99, 403 (2001)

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

pub static ITYH_OPTX_INFO: FunctionalInfo = FunctionalInfo {
    id: 622,
    codename: "XC_GGA_X_ITYH_OPTX",
    name: "Short-range recipe for OPTX functional",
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
        "N. C. Handy and A. J. Cohen, Mol. Phys. 99, 403 (2001)",
        "H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao, J. Chem. Phys. 115, 3540 (2001)",
    ],
    doi: &["10.1080/00268970010018431", "10.1063/1.1388041"],
};

pub static ITYH_PBE_INFO: FunctionalInfo = FunctionalInfo {
    id: 623,
    codename: "XC_GGA_X_ITYH_PBE",
    name: "Short-range recipe for PBE functional",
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
        "J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)",
        "H. Iikura, T. Tsuneda, T. Yanai, and K. Hirao, J. Chem. Phys. 115, 3540 (2001)",
    ],
    doi: &["10.1103/PhysRevLett.77.3865", "10.1063/1.1388041"],
};

const M_CBRTPI: f64 = 1.464591887561523263020142527263790391739;
const M_CBRT2: f64 = 1.259921049894873164767210607278228350570;
const M_CBRT3: f64 = 1.442249570307408382321638310780109588392;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ItyhVariant {
    B88,
    Optx,
    Pbe,
}

#[derive(Debug, Clone)]
pub struct ItyhExchange {
    spin: Spin,
    variant: ItyhVariant,
    omega: f64,
    beta: f64,
}

impl ItyhExchange {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            variant: ItyhVariant::B88,
            omega: 0.2,
            beta: 0.0042,
        }
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        Self {
            spin,
            variant: ItyhVariant::B88,
            omega,
            beta: 0.0042,
        }
    }

    pub fn new_optx(spin: Spin) -> Self {
        Self {
            spin,
            variant: ItyhVariant::Optx,
            omega: 0.2,
            beta: 0.0042,
        }
    }

    pub fn with_optx_omega(spin: Spin, omega: f64) -> Self {
        Self {
            spin,
            variant: ItyhVariant::Optx,
            omega,
            beta: 0.0042,
        }
    }

    pub fn new_pbe(spin: Spin) -> Self {
        Self {
            spin,
            variant: ItyhVariant::Pbe,
            omega: 0.33,
            beta: 0.0042,
        }
    }

    pub fn with_pbe_omega(spin: Spin, omega: f64) -> Self {
        Self {
            spin,
            variant: ItyhVariant::Pbe,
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

        let f_enh = match self.variant {
            ItyhVariant::B88 => {
                let asinh_x = x.asinh();
                let b_t3 = x * asinh_x * (6.0 * self.beta) + 1.0;
                let b_t4 = 2.0_f64.powf(2.0 / 3.0) * M_CBRTPI / M_CBRT3;
                (b_t4 / b_t3) * (x * x) * (2.0 / 3.0 * self.beta) + 1.0
            }
            ItyhVariant::Optx => {
                // In LibXC's Maple implementation of gga_x_ityh_optx.mpl,
                // params_a_gamma = 6.0 from gga_x_ityh.mpl was used in optx_f
                let x2 = x * x;
                let denom = x2 * 6.0 + 1.0;
                let u = (x2 * 6.0) / denom;
                let x_factor_c = 3.0 / 8.0 * (3.0 / std::f64::consts::PI).powf(1.0 / 3.0) * 4.0_f64.powf(2.0 / 3.0);
                let b_param = 1.43169 / x_factor_c;
                Dual::constant(1.05151) + u * u * b_param
            }
            ItyhVariant::Pbe => {
                let x2s = 1.0 / (2.0 * (6.0 * std::f64::consts::PI * std::f64::consts::PI).powf(1.0 / 3.0));
                let s_pbe = x * x2s;
                let s2_pbe = s_pbe * s_pbe;
                let kappa = 0.8040;
                let mu = 0.2195149727645171;
                Dual::constant(1.0 + kappa) - Dual::constant(kappa) / (s2_pbe * (mu / kappa) + 1.0)
            }
        };

        let a = (f_enh.sqrt() * (self.omega / (6.0 * M_CBRT2) * (3.0 / std::f64::consts::PI).powf(2.0 / 3.0)))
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

        rho_4_3 * (f_enh * hc1 * (-CX_SLATER * M_CBRT2))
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
        match self.variant {
            ItyhVariant::B88 => &ITYH_INFO,
            ItyhVariant::Optx => &ITYH_OPTX_INFO,
            ItyhVariant::Pbe => &ITYH_PBE_INFO,
        }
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
                    let (ea, vr, vs) = self.eval_spin_channel(0.5 * r, 0.25 * s);

                    if let Some(ref mut z) = zk {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut v_r) = vrho {
                        v_r[i] = vr;
                    }
                    if let Some(ref mut v_s) = vsigma {
                        v_s[i] = 0.5 * vs;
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
                    let (ea, vra, vsa) = self.eval_spin_channel(ra, sa);
                    let (eb, vrb, vsb) = self.eval_spin_channel(rb, sb);

                    if let Some(ref mut z) = zk {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho {
                        vr[2 * i] = vra;
                        vr[2 * i + 1] = vrb;
                    }
                    if let Some(ref mut vs) = vsigma {
                        vs[3 * i] = vsa;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = vsb;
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
