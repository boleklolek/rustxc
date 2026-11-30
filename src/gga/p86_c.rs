//! Perdew 1986 GGA correlation functionals
//!
//! Implements:
//! - `XC_GGA_C_P86` (ID = 132): Perdew 1986 correlation
//! - `XC_GGA_C_P86_FT` (ID = 217): Perdew 1986 with more accurate ftilde parameter
//!
//! References:
//! - J. P. Perdew, Phys. Rev. B 33, 8822 (1986)
//! - J. P. Perdew, Phys. Rev. B 34, 7406 (1986) (Erratum)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const AA: f64 = 0.001667;
const BB: f64 = 0.002568;
const MALPHA: f64 = 0.023266;
const MBETA: f64 = 7.389e-6;
const MGAMMA: f64 = 8.723;
const MDELTA: f64 = 0.472;

pub const FTILDE_P86: f64 = 1.745 * 0.11;
pub const FTILDE_P86_FT: f64 = 1.7454151061251239789 * 0.11;

const VWN5_PARA_A: f64 = 0.0310907;
const VWN5_PARA_B: f64 = 3.72744;
const VWN5_PARA_C: f64 = 12.9352;
const VWN5_PARA_X0: f64 = -0.10498;

const VWN5_FERRO_A: f64 = 0.01554535;
const VWN5_FERRO_B: f64 = 7.06042;
const VWN5_FERRO_C: f64 = 18.0578;
const VWN5_FERRO_X0: f64 = -0.32500;

const VWN5_ALPHA_A: f64 = -1.0 / (6.0 * std::f64::consts::PI * std::f64::consts::PI);
const VWN5_ALPHA_B: f64 = 1.13107;
const VWN5_ALPHA_C: f64 = 13.0045;
const VWN5_ALPHA_X0: f64 = -0.0047584;

#[inline(always)]
fn vwn_kernel_dual(x: Dual, a: f64, b: f64, c: f64, x0: f64) -> Dual {
    let q = (4.0 * c - b * b).sqrt();
    let xx = x * x + x * b + c;
    let xx0 = x0 * x0 + b * x0 + c;

    let atan1 = (Dual::constant(q) / (x * 2.0 + b)).atan();
    let term1 = (x * x / xx).ln() + atan1 * (2.0 * b / q);

    let term2 = ((x - x0) * (x - x0) / xx).ln()
        + atan1 * (2.0 * (b + 2.0 * x0) / q);

    (term1 - term2 * (b * x0 / xx0)) * a
}

#[inline(always)]
fn vwn_kernel_f64(x: f64, a: f64, b: f64, c: f64, x0: f64) -> f64 {
    let q = (4.0 * c - b * b).sqrt();
    let xx = x * x + b * x + c;
    let xx0 = x0 * x0 + b * x0 + c;

    let atan1 = (q / (2.0 * x + b)).atan();
    let term1 = (x * x / xx).ln() + (2.0 * b / q) * atan1;

    let term2 = ((x - x0) * (x - x0) / xx).ln()
        + (2.0 * (b + 2.0 * x0) / q) * atan1;

    a * (term1 - (b * x0 / xx0) * term2)
}

#[inline(always)]
fn pz_kernel(r: f64, para: bool) -> f64 {
    if r >= 1.0 {
        let (gamma, beta1, beta2) = if para {
            (-0.1423, 1.0529, 0.3334)
        } else {
            (-0.0843, 1.3981, 0.2611)
        };
        gamma / (1.0 + beta1 * r.sqrt() + beta2 * r)
    } else {
        let (a, b, c, d) = if para {
            (0.0311, -0.0480, 0.0020, -0.0116)
        } else {
            (0.01555, -0.0269, 0.0007, -0.0048)
        };
        let lnr = r.ln();
        a * lnr + b + c * r * lnr + d * r
    }
}

#[inline(always)]
fn pz_kernel_dual(r: Dual, para: bool) -> Dual {
    if r.val >= 1.0 {
        let (gamma, beta1, beta2) = if para {
            (-0.1423, 1.0529, 0.3334)
        } else {
            (-0.0843, 1.3981, 0.2611)
        };
        Dual::constant(gamma) / (Dual::constant(1.0) + r.sqrt() * beta1 + r * beta2)
    } else {
        let (a, b, c, d) = if para {
            (0.0311, -0.0480, 0.0020, -0.0116)
        } else {
            (0.01555, -0.0269, 0.0007, -0.0048)
        };
        let lnr = r.ln();
        Dual::constant(a) * lnr + Dual::constant(b) + Dual::constant(c) * r * lnr + Dual::constant(d) * r
    }
}

#[derive(Debug, Clone)]
pub struct P86Correlation {
    spin: Spin,
    id: i32,
    ftilde: f64,
    pub lda_vwn: bool,
}

impl P86Correlation {
    /// Creates standard Perdew 86 correlation (XC_GGA_C_P86, ID = 132)
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            id: 132,
            ftilde: FTILDE_P86,
            lda_vwn: false,
        }
    }

    /// Creates Perdew 86 correlation with high-precision ftilde (XC_GGA_C_P86_FT, ID = 217)
    pub fn new_ft(spin: Spin) -> Self {
        Self {
            spin,
            id: 217,
            ftilde: FTILDE_P86_FT,
            lda_vwn: false,
        }
    }

    /// Creates Perdew 86 correlation based on VWN5 (XC_GGA_C_P86VWN, ID = 252)
    pub fn new_vwn(spin: Spin) -> Self {
        Self {
            spin,
            id: 252,
            ftilde: FTILDE_P86,
            lda_vwn: true,
        }
    }

    /// Creates Perdew 86 correlation based on VWN5 with high-precision ftilde (XC_GGA_C_P86VWN_FT, ID = 253)
    pub fn new_vwn_ft(spin: Spin) -> Self {
        Self {
            spin,
            id: 253,
            ftilde: FTILDE_P86_FT,
            lda_vwn: true,
        }
    }

    #[inline(always)]
    fn calc_p86(&self, rho: f64, zeta: f64, sigma_tot: f64) -> f64 {
        let rs_factor = (3.0 / (4.0 * PI)).powf(1.0 / 3.0);
        let rs = rs_factor / rho.powf(1.0 / 3.0);

        let f_lda = if self.lda_vwn {
            let x = rs.sqrt();
            let ec0 = vwn_kernel_f64(x, VWN5_PARA_A, VWN5_PARA_B, VWN5_PARA_C, VWN5_PARA_X0);
            if zeta.abs() < 1e-12 {
                ec0
            } else {
                let ec1 = vwn_kernel_f64(x, VWN5_FERRO_A, VWN5_FERRO_B, VWN5_FERRO_C, VWN5_FERRO_X0);
                let ac = vwn_kernel_f64(x, VWN5_ALPHA_A, VWN5_ALPHA_B, VWN5_ALPHA_C, VWN5_ALPHA_X0);
                let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
                let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
                let opz = (1.0 + zeta).max(0.0);
                let omz = (1.0 - zeta).max(0.0);
                let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                let zeta4 = zeta.powi(4);
                ec0 + ac * c0 * f_zeta * (1.0 - zeta4) + (ec1 - ec0) * f_zeta * zeta4
            }
        } else {
            let ec_para = pz_kernel(rs, true);
            if zeta.abs() < 1e-12 {
                ec_para
            } else {
                let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
                let opz = (1.0 + zeta).max(0.0);
                let omz = (1.0 - zeta).max(0.0);
                let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                let ec_ferro = pz_kernel(rs, false);
                ec_para + f_zeta * (ec_ferro - ec_para)
            }
        };

        if sigma_tot <= MIN_GRADIENT {
            return f_lda;
        }

        let opz = (1.0 + zeta).max(0.0);
        let omz = (1.0 - zeta).max(0.0);
        let dd = ((opz.powf(5.0 / 3.0) + omz.powf(5.0 / 3.0)) * 0.5).sqrt();

        let rs2 = rs * rs;
        let rs3 = rs2 * rs;
        let cc = AA + (BB + MALPHA * rs + MBETA * rs2) / (1.0 + MGAMMA * rs + MDELTA * rs2 + 1.0e4 * MBETA * rs3);
        let ccinf = AA + BB;

        let x1 = sigma_tot.sqrt() / rho.powf(7.0 / 6.0);
        let m_phi = self.ftilde * (ccinf / cc) * x1;

        let h = (x1 * x1) * (-m_phi).exp() * (cc / dd);
        f_lda + h
    }

    #[inline(always)]
    fn calc_p86_dual_rho(&self, rho_dual: Dual, zeta: f64, sigma_tot: f64) -> Dual {
        let rs_factor = (3.0 / (4.0 * PI)).powf(1.0 / 3.0);
        let rs_dual = Dual::constant(rs_factor) / rho_dual.powf(1.0 / 3.0);

        let f_lda = if self.lda_vwn {
            let x = rs_dual.sqrt();
            let ec0 = vwn_kernel_dual(x, VWN5_PARA_A, VWN5_PARA_B, VWN5_PARA_C, VWN5_PARA_X0);
            if zeta.abs() < 1e-12 {
                ec0
            } else {
                let ec1 = vwn_kernel_dual(x, VWN5_FERRO_A, VWN5_FERRO_B, VWN5_FERRO_C, VWN5_FERRO_X0);
                let ac = vwn_kernel_dual(x, VWN5_ALPHA_A, VWN5_ALPHA_B, VWN5_ALPHA_C, VWN5_ALPHA_X0);
                let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
                let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
                let opz = (1.0 + zeta).max(0.0);
                let omz = (1.0 - zeta).max(0.0);
                let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                let zeta4 = zeta.powi(4);
                ec0 + ac * (c0 * f_zeta * (1.0 - zeta4)) + (ec1 - ec0) * (f_zeta * zeta4)
            }
        } else {
            let ec_para = pz_kernel_dual(rs_dual, true);
            if zeta.abs() < 1e-12 {
                ec_para
            } else {
                let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
                let opz = (1.0 + zeta).max(0.0);
                let omz = (1.0 - zeta).max(0.0);
                let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                let ec_ferro = pz_kernel_dual(rs_dual, false);
                ec_para + (ec_ferro - ec_para) * f_zeta
            }
        };

        if sigma_tot <= MIN_GRADIENT {
            return f_lda;
        }

        let opz = (1.0 + zeta).max(0.0);
        let omz = (1.0 - zeta).max(0.0);
        let dd = ((opz.powf(5.0 / 3.0) + omz.powf(5.0 / 3.0)) * 0.5).sqrt();

        let rs2 = rs_dual * rs_dual;
        let rs3 = rs2 * rs_dual;
        let cc = Dual::constant(AA)
            + (Dual::constant(BB) + rs_dual * MALPHA + rs2 * MBETA)
                / (Dual::constant(1.0) + rs_dual * MGAMMA + rs2 * MDELTA + rs3 * (1.0e4 * MBETA));
        let ccinf = AA + BB;

        let x1 = Dual::constant(sigma_tot.sqrt()) / rho_dual.powf(7.0 / 6.0);
        let m_phi = x1 * (Dual::constant(self.ftilde * ccinf) / cc);

        let h = (x1 * x1) * (Dual::constant(0.0) - m_phi).exp() * (cc / Dual::constant(dd));
        f_lda + h
    }

    #[inline(always)]
    fn calc_p86_dual_zeta(&self, rho: f64, zeta_dual: Dual, sigma_tot: f64) -> Dual {
        let rs_factor = (3.0 / (4.0 * PI)).powf(1.0 / 3.0);
        let rs = rs_factor / rho.powf(1.0 / 3.0);

        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let opz = Dual::constant(1.0) + zeta_dual;
        let omz = Dual::constant(1.0) - zeta_dual;
        let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - Dual::constant(2.0)) / fz_denom;

        let f_lda = if self.lda_vwn {
            let x = rs.sqrt();
            let ec0 = vwn_kernel_f64(x, VWN5_PARA_A, VWN5_PARA_B, VWN5_PARA_C, VWN5_PARA_X0);
            let ec1 = vwn_kernel_f64(x, VWN5_FERRO_A, VWN5_FERRO_B, VWN5_FERRO_C, VWN5_FERRO_X0);
            let ac = vwn_kernel_f64(x, VWN5_ALPHA_A, VWN5_ALPHA_B, VWN5_ALPHA_C, VWN5_ALPHA_X0);
            let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
            let zeta4 = zeta_dual.powf(4.0);
            Dual::constant(ec0) + f_zeta * (Dual::constant(ac * c0) * (Dual::constant(1.0) - zeta4) + Dual::constant(ec1 - ec0) * zeta4)
        } else {
            let ec_para = pz_kernel(rs, true);
            let ec_ferro = pz_kernel(rs, false);
            Dual::constant(ec_para) + f_zeta * (ec_ferro - ec_para)
        };

        if sigma_tot <= MIN_GRADIENT {
            return f_lda;
        }

        let dd = ((opz.powf(5.0 / 3.0) + omz.powf(5.0 / 3.0)) * 0.5).sqrt();

        let rs2 = rs * rs;
        let rs3 = rs2 * rs;
        let cc = AA + (BB + MALPHA * rs + MBETA * rs2) / (1.0 + MGAMMA * rs + MDELTA * rs2 + 1.0e4 * MBETA * rs3);
        let ccinf = AA + BB;

        let x1 = sigma_tot.sqrt() / rho.powf(7.0 / 6.0);
        let m_phi = self.ftilde * (ccinf / cc) * x1;

        let h = Dual::constant((x1 * x1) * (-m_phi).exp() * cc) / dd;
        f_lda + h
    }

    #[inline(always)]
    fn calc_p86_dual_sigma(&self, rho: f64, zeta: f64, sigma_dual: Dual) -> Dual {
        let rs_factor = (3.0 / (4.0 * PI)).powf(1.0 / 3.0);
        let rs = rs_factor / rho.powf(1.0 / 3.0);

        let f_lda = if self.lda_vwn {
            let x = rs.sqrt();
            let ec0 = vwn_kernel_f64(x, VWN5_PARA_A, VWN5_PARA_B, VWN5_PARA_C, VWN5_PARA_X0);
            if zeta.abs() < 1e-12 {
                ec0
            } else {
                let ec1 = vwn_kernel_f64(x, VWN5_FERRO_A, VWN5_FERRO_B, VWN5_FERRO_C, VWN5_FERRO_X0);
                let ac = vwn_kernel_f64(x, VWN5_ALPHA_A, VWN5_ALPHA_B, VWN5_ALPHA_C, VWN5_ALPHA_X0);
                let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
                let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
                let opz = (1.0 + zeta).max(0.0);
                let omz = (1.0 - zeta).max(0.0);
                let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                let zeta4 = zeta.powi(4);
                ec0 + ac * c0 * f_zeta * (1.0 - zeta4) + (ec1 - ec0) * f_zeta * zeta4
            }
        } else {
            let ec_para = pz_kernel(rs, true);
            if zeta.abs() < 1e-12 {
                ec_para
            } else {
                let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
                let opz = (1.0 + zeta).max(0.0);
                let omz = (1.0 - zeta).max(0.0);
                let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                let ec_ferro = pz_kernel(rs, false);
                ec_para + f_zeta * (ec_ferro - ec_para)
            }
        };

        let opz = (1.0 + zeta).max(0.0);
        let omz = (1.0 - zeta).max(0.0);
        let dd = ((opz.powf(5.0 / 3.0) + omz.powf(5.0 / 3.0)) * 0.5).sqrt();

        let rs2 = rs * rs;
        let rs3 = rs2 * rs;
        let cc = AA + (BB + MALPHA * rs + MBETA * rs2) / (1.0 + MGAMMA * rs + MDELTA * rs2 + 1.0e4 * MBETA * rs3);
        let ccinf = AA + BB;

        let x1 = sigma_dual.sqrt() / rho.powf(7.0 / 6.0);
        let m_phi = x1 * (self.ftilde * (ccinf / cc));

        let h = (x1 * x1) * (Dual::constant(0.0) - m_phi).exp() * (cc / dd);
        Dual::constant(f_lda) + h
    }
}

impl Functional for P86Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("Valid P86 correlation info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for P86Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        zk[i] = self.calc_p86(d, 0.0, sigma[i]);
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
                        let zeta = ((ra - rb) / rtot).clamp(-0.999999999999, 0.999999999999);
                        let sa = sigma[3 * i];
                        let sab = sigma[3 * i + 1];
                        let sb = sigma[3 * i + 2];
                        let sigma_tot = (sa + 2.0 * sab + sb).max(0.0);

                        zk[i] = self.calc_p86(rtot, zeta, sigma_tot);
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
                        let ec = self.calc_p86(d, 0.0, s);
                        if let Some(ref mut z) = zk {
                            z[i] = ec;
                        }

                        if vrho.is_some() || vsigma.is_some() {
                            let dec_drho = self.calc_p86_dual_rho(Dual::var(d), 0.0, s).der;
                            let dec_dsigma = if s > MIN_GRADIENT {
                                self.calc_p86_dual_sigma(d, 0.0, Dual::var(s)).der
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
                        let zeta = ((ra - rb) / rtot).clamp(-0.999999999999, 0.999999999999);
                        let sa = sigma[3 * i];
                        let sab = sigma[3 * i + 1];
                        let sb = sigma[3 * i + 2];
                        let sigma_tot = (sa + 2.0 * sab + sb).max(0.0);

                        let ec = self.calc_p86(rtot, zeta, sigma_tot);
                        if let Some(ref mut z) = zk {
                            z[i] = ec;
                        }

                        if vrho.is_some() || vsigma.is_some() {
                            let dec_drho = self.calc_p86_dual_rho(Dual::var(rtot), zeta, sigma_tot).der;
                            let dec_dzeta = self.calc_p86_dual_zeta(rtot, Dual::var(zeta), sigma_tot).der;
                            let dec_dsigma = if sigma_tot > MIN_GRADIENT {
                                self.calc_p86_dual_sigma(rtot, zeta, Dual::var(sigma_tot)).der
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
        unimplemented!("P86 correlation fxc (2nd derivatives) not yet implemented");
    }
}
