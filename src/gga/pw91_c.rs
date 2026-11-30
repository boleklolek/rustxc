//! Perdew & Wang 91 GGA correlation functional (XC_GGA_C_PW91, ID = 134)
//!
//! References:
//! - J. P. Perdew et al., Phys. Rev. B 46, 6671 (1992)
//! - J. P. Perdew, in *Electronic Structure of Solids '91*, edited by P. Ziesche and H. Eschrig (Akademie Verlag, Berlin, 1991), p. 11.

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::lda::pw92::PARAMS_PW;
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const PW91_C_C0: f64 = 4.235e-3;
const PW91_ALPHA: f64 = 0.09;

// Nu = 16/pi * (3*pi^2)^(1/3)
// Beta = nu * C_c0
// c1 = beta^2 / (2 * alpha)
// c2 = 2 * alpha / beta
const C_XC0: f64 = 2.568e-3;
const C_X: f64 = -0.001667;

const RS_A: [f64; 3] = [2.568, 23.266, 0.007389];
const RS_B: [f64; 3] = [1.0, 8.723, 0.472];

#[inline(always)]
fn rg_c_xc(rs: f64) -> f64 {
    (RS_A[0] + RS_A[1] * rs + RS_A[2] * rs * rs) / (1000.0 * (RS_B[0] + RS_B[1] * rs + RS_B[2] * rs * rs))
}

#[inline(always)]
fn rg_c_xc_dual(rs: Dual) -> Dual {
    let num = Dual::constant(RS_A[0]) + rs * RS_A[1] + (rs * rs) * RS_A[2];
    let den = Dual::constant(1000.0) * (Dual::constant(RS_B[0]) + rs * RS_B[1] + (rs * rs) * RS_B[2]);
    num / den
}

#[inline(always)]
fn mphi(z: f64) -> f64 {
    let opz = (1.0 + z).max(0.0);
    let omz = (1.0 - z).max(0.0);
    0.5 * (opz.powf(2.0 / 3.0) + omz.powf(2.0 / 3.0))
}

#[inline(always)]
fn mphi_dual(z: Dual) -> Dual {
    let opz = Dual::constant(1.0) + z;
    let omz = Dual::constant(1.0) - z;
    (opz.powf(2.0 / 3.0) + omz.powf(2.0 / 3.0)) * 0.5
}

#[inline(always)]
fn g_pw92(rs: f64, p: &crate::lda::pw92::Pw92ComponentParams) -> f64 {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs2 = rs * rs;
    let q0 = 2.0 * p.a * (p.beta1 * rs12 + p.beta2 * rs + p.beta3 * rs32 + p.beta4 * rs2);
    -2.0 * p.a * (1.0 + p.alpha1 * rs) * (1.0 + 1.0 / q0).ln()
}

#[inline(always)]
fn g_pw92_dual(rs: Dual, p: &crate::lda::pw92::Pw92ComponentParams) -> Dual {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs2 = rs * rs;
    let q0 = Dual::constant(2.0 * p.a) * (rs12 * p.beta1 + rs * p.beta2 + rs32 * p.beta3 + rs2 * p.beta4);
    Dual::constant(-2.0 * p.a) * (Dual::constant(1.0) + rs * p.alpha1) * (Dual::constant(1.0) + Dual::constant(1.0) / q0).ln()
}

#[inline(always)]
fn lda_pw92_exc(rs: f64, zeta: f64) -> f64 {
    let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    let c0 = 1.0 / PARAMS_PW.fz20;

    let ec0 = g_pw92(rs, &PARAMS_PW.para);
    if zeta.abs() < 1e-12 {
        return ec0;
    }

    let ec1 = g_pw92(rs, &PARAMS_PW.ferro);
    let ac = -g_pw92(rs, &PARAMS_PW.alpha);

    let opz = (1.0 + zeta).max(0.0);
    let omz = (1.0 - zeta).max(0.0);
    let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
    let zeta4 = zeta.powi(4);

    ec0 + ac * c0 * f_zeta * (1.0 - zeta4) + (ec1 - ec0) * f_zeta * zeta4
}

#[inline(always)]
fn lda_pw92_exc_dual_rs(rs: Dual, zeta: f64) -> Dual {
    let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    let c0 = 1.0 / PARAMS_PW.fz20;

    let ec0 = g_pw92_dual(rs, &PARAMS_PW.para);
    if zeta.abs() < 1e-12 {
        return ec0;
    }

    let ec1 = g_pw92_dual(rs, &PARAMS_PW.ferro);
    let ac = -g_pw92_dual(rs, &PARAMS_PW.alpha);

    let opz = (1.0 + zeta).max(0.0);
    let omz = (1.0 - zeta).max(0.0);
    let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
    let zeta4 = zeta.powi(4);

    ec0 + ac * (c0 * f_zeta * (1.0 - zeta4)) + (ec1 - ec0) * (f_zeta * zeta4)
}

#[inline(always)]
fn lda_pw92_exc_dual_zeta(rs: f64, zeta: Dual) -> Dual {
    let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    let c0 = 1.0 / PARAMS_PW.fz20;

    let ec0 = g_pw92(rs, &PARAMS_PW.para);
    let ec1 = g_pw92(rs, &PARAMS_PW.ferro);
    let ac = -g_pw92(rs, &PARAMS_PW.alpha);

    let opz = Dual::constant(1.0) + zeta;
    let omz = Dual::constant(1.0) - zeta;
    let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
    let zeta2 = zeta * zeta;
    let zeta4 = zeta2 * zeta2;

    Dual::constant(ec0) + Dual::constant(ac * c0) * f_zeta * (Dual::constant(1.0) - zeta4)
        + Dual::constant(ec1 - ec0) * f_zeta * zeta4
}

#[derive(Debug, Clone)]
pub struct Pw91Correlation {
    spin: Spin,
    nu: f64,
    beta: f64,
    c1: f64,
    c2: f64,
    h_a1: f64,
}

impl Pw91Correlation {
    pub fn new(spin: Spin) -> Self {
        let nu = 16.0 / PI * (3.0 * PI * PI).powf(1.0 / 3.0);
        let beta = nu * PW91_C_C0;
        let c1 = beta * beta / (2.0 * PW91_ALPHA);
        let c2 = 2.0 * PW91_ALPHA / beta;
        let h_a1 = -100.0 * (4.0 / PI) * (4.0 / (9.0 * PI)).powf(1.0 / 3.0);

        Self {
            spin,
            nu,
            beta,
            c1,
            c2,
            h_a1,
        }
    }

    #[inline(always)]
    fn calc_pw91_c(&self, rs: f64, zeta: f64, sigma_tot: f64, rho: f64) -> f64 {
        let ec_lda = lda_pw92_exc(rs, zeta);
        if sigma_tot <= MIN_GRADIENT {
            return ec_lda;
        }

        let phi = mphi(zeta);
        let phi3 = phi * phi * phi;
        let phi4 = phi3 * phi;

        let xt = sigma_tot.sqrt() / rho.powf(4.0 / 3.0);
        let t = xt / (4.0 * 2.0_f64.powf(1.0 / 3.0) * phi * rs.sqrt());
        let t2 = t * t;
        let t4 = t2 * t2;

        let expm1_arg = -2.0 * PW91_ALPHA * ec_lda / (phi3 * self.beta * self.beta);
        let a = self.c2 / expm1_arg.exp_m1();

        let num_h0 = self.c2 * (t2 + a * t4);
        let den_h0 = 1.0 + a * t2 + a * a * t4;
        let h0 = self.c1 * phi3 * (1.0 + num_h0 / den_h0).ln();

        let rg = rg_c_xc(rs);
        let delta_c = rg - C_XC0 - 3.0 * C_X / 7.0;
        let h1 = self.nu * delta_c * phi3 * t2 * (self.h_a1 * rs * phi4 * t2).exp();

        ec_lda + h0 + h1
    }

    #[inline(always)]
    fn calc_pw91_c_dual_rho(&self, rho_dual: Dual, zeta: f64, sigma_tot: f64) -> Dual {
        let four_pi_third = 4.0 * PI / 3.0;
        let rs_dual = (Dual::constant(1.0) / (rho_dual * four_pi_third)).powf(1.0 / 3.0);

        let ec_lda = lda_pw92_exc_dual_rs(rs_dual, zeta);
        if sigma_tot <= MIN_GRADIENT {
            return ec_lda;
        }

        let phi = mphi(zeta);
        let phi3 = phi * phi * phi;
        let phi4 = phi3 * phi;

        let xt = Dual::constant(sigma_tot.sqrt()) / rho_dual.powf(4.0 / 3.0);
        let t = xt / (rs_dual.sqrt() * (4.0 * 2.0_f64.powf(1.0 / 3.0) * phi));
        let t2 = t * t;
        let t4 = t2 * t2;

        let expm1_arg = ec_lda * (-2.0 * PW91_ALPHA / (phi3 * self.beta * self.beta));
        let a = Dual::constant(self.c2) / (expm1_arg.exp() - Dual::constant(1.0));

        let num_h0 = (t2 + a * t4) * self.c2;
        let den_h0 = Dual::constant(1.0) + a * t2 + (a * a) * t4;
        let h0 = (Dual::constant(1.0) + num_h0 / den_h0).ln() * (self.c1 * phi3);

        let rg = rg_c_xc_dual(rs_dual);
        let delta_c = rg - Dual::constant(C_XC0 + 3.0 * C_X / 7.0);
        let h1 = delta_c * t2 * (rs_dual * (self.h_a1 * phi4) * t2).exp() * (self.nu * phi3);

        ec_lda + h0 + h1
    }

    #[inline(always)]
    fn calc_pw91_c_dual_zeta(&self, rs: f64, zeta_dual: Dual, sigma_tot: f64, rho: f64) -> Dual {
        let ec_lda = lda_pw92_exc_dual_zeta(rs, zeta_dual);
        if sigma_tot <= MIN_GRADIENT {
            return ec_lda;
        }

        let phi = mphi_dual(zeta_dual);
        let phi3 = phi * phi * phi;
        let phi4 = phi3 * phi;

        let xt = sigma_tot.sqrt() / rho.powf(4.0 / 3.0);
        let t = Dual::constant(xt / (4.0 * 2.0_f64.powf(1.0 / 3.0) * rs.sqrt())) / phi;
        let t2 = t * t;
        let t4 = t2 * t2;

        let expm1_arg = ec_lda * (-2.0 * PW91_ALPHA / (self.beta * self.beta)) / phi3;
        let a = Dual::constant(self.c2) / (expm1_arg.exp() - Dual::constant(1.0));

        let num_h0 = (t2 + a * t4) * self.c2;
        let den_h0 = Dual::constant(1.0) + a * t2 + (a * a) * t4;
        let h0 = (Dual::constant(1.0) + num_h0 / den_h0).ln() * (phi3 * self.c1);

        let rg = rg_c_xc(rs);
        let delta_c = rg - C_XC0 - 3.0 * C_X / 7.0;
        let h1 = phi3 * t2 * (phi4 * (self.h_a1 * rs) * t2).exp() * (self.nu * delta_c);

        ec_lda + h0 + h1
    }

    #[inline(always)]
    fn calc_pw91_c_dual_sigma(&self, rs: f64, zeta: f64, sigma_dual: Dual, rho: f64) -> Dual {
        let ec_lda = lda_pw92_exc(rs, zeta);

        let phi = mphi(zeta);
        let phi3 = phi * phi * phi;
        let phi4 = phi3 * phi;

        let xt = sigma_dual.sqrt() / rho.powf(4.0 / 3.0);
        let t = xt / (4.0 * 2.0_f64.powf(1.0 / 3.0) * phi * rs.sqrt());
        let t2 = t * t;
        let t4 = t2 * t2;

        let expm1_arg = -2.0 * PW91_ALPHA * ec_lda / (phi3 * self.beta * self.beta);
        let a = self.c2 / expm1_arg.exp_m1();

        let num_h0 = (t2 + t4 * a) * self.c2;
        let den_h0 = Dual::constant(1.0) + t2 * a + t4 * (a * a);
        let h0 = (Dual::constant(1.0) + num_h0 / den_h0).ln() * (self.c1 * phi3);

        let rg = rg_c_xc(rs);
        let delta_c = rg - C_XC0 - 3.0 * C_X / 7.0;
        let h1 = t2 * (t2 * (self.h_a1 * rs * phi4)).exp() * (self.nu * delta_c * phi3);

        Dual::constant(ec_lda) + h0 + h1
    }
}

impl Functional for Pw91Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(134).expect("Valid PW91 correlation info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Pw91Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let r = (3.0 / (4.0 * PI * d)).powf(1.0 / 3.0);
                        zk[i] = self.calc_pw91_c(r, 0.0, sigma[i], d);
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
                        let r = (3.0 / (4.0 * PI * rtot)).powf(1.0 / 3.0);
                        let zeta = ((ra - rb) / rtot).clamp(-0.999999999999, 0.999999999999);
                        let sa = sigma[3 * i];
                        let sab = sigma[3 * i + 1];
                        let sb = sigma[3 * i + 2];
                        let sigma_tot = (sa + 2.0 * sab + sb).max(0.0);

                        zk[i] = self.calc_pw91_c(r, zeta, sigma_tot, rtot);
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    let s = sigma[i];
                    if d > MIN_DENSITY {
                        let r = (3.0 / (4.0 * PI * d)).powf(1.0 / 3.0);
                        let ec = self.calc_pw91_c(r, 0.0, s, d);

                        if let Some(ref mut z) = zk {
                            z[i] = ec;
                        }

                        if vrho.is_some() || vsigma.is_some() {
                            let dec_drho = self.calc_pw91_c_dual_rho(Dual::var(d), 0.0, s).der;
                            let dec_dsigma = if s > MIN_GRADIENT {
                                self.calc_pw91_c_dual_sigma(r, 0.0, Dual::var(s), d).der
                            } else {
                                0.0
                            };

                            if let Some(ref mut vr) = vrho {
                                vr[i] = ec + d * dec_drho;
                            }
                            if let Some(ref mut vs) = vsigma {
                                vs[i] = d * dec_dsigma;
                            }
                        }
                    } else {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[i] = 0.0;
                        }
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let r = (3.0 / (4.0 * PI * rtot)).powf(1.0 / 3.0);
                        let zeta = ((ra - rb) / rtot).clamp(-0.999999999999, 0.999999999999);
                        let sa = sigma[3 * i];
                        let sab = sigma[3 * i + 1];
                        let sb = sigma[3 * i + 2];
                        let sigma_tot = (sa + 2.0 * sab + sb).max(0.0);

                        let ec = self.calc_pw91_c(r, zeta, sigma_tot, rtot);
                        if let Some(ref mut z) = zk {
                            z[i] = ec;
                        }

                        if vrho.is_some() || vsigma.is_some() {
                            let dec_drho = self.calc_pw91_c_dual_rho(Dual::var(rtot), zeta, sigma_tot).der;
                            let dec_dzeta = self.calc_pw91_c_dual_zeta(r, Dual::var(zeta), sigma_tot, rtot).der;
                            let dec_dsigma = if sigma_tot > MIN_GRADIENT {
                                self.calc_pw91_c_dual_sigma(r, zeta, Dual::var(sigma_tot), rtot).der
                            } else {
                                0.0
                            };

                            if let Some(ref mut vr) = vrho {
                                let common = ec + rtot * dec_drho;
                                vr[2 * i] = common + (1.0 - zeta) * dec_dzeta;
                                vr[2 * i + 1] = common - (1.0 + zeta) * dec_dzeta;
                            }

                            if let Some(ref mut vs) = vsigma {
                                let v_stot = rtot * dec_dsigma;
                                vs[3 * i] = v_stot;
                                vs[3 * i + 1] = 2.0 * v_stot;
                                vs[3 * i + 2] = v_stot;
                            }
                        }
                    } else {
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
        unimplemented!("PW91 correlation fxc (2nd derivatives) not yet implemented");
    }
}
