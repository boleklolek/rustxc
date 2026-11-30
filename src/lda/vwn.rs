//! Vosko, Wilk & Nusair LDA correlation functionals
//!
//! Implements:
//! - `XC_LDA_C_VWN` (ID = 7): VWN5 (Monte Carlo fit)
//! - `XC_LDA_C_VWN_RPA` (ID = 8): VWN-RPA (RPA fit)
//! - `XC_LDA_C_VWN_1` (ID = 28): VWN1
//! - `XC_LDA_C_VWN_2` (ID = 29): VWN2
//! - `XC_LDA_C_VWN_3` (ID = 30): VWN3 (used in Gaussian B3LYP)
//! - `XC_LDA_C_VWN_4` (ID = 31): VWN4
//!
//! References:
//! - S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)

use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, rs};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VwnVariant {
    Vwn1,   // ID 28
    Vwn2,   // ID 29
    Vwn3,   // ID 30
    Vwn4,   // ID 31
    Vwn5,   // ID 7
    VwnRpa, // ID 8
}

impl VwnVariant {
    pub fn id(&self) -> i32 {
        match self {
            VwnVariant::Vwn1 => 28,
            VwnVariant::Vwn2 => 29,
            VwnVariant::Vwn3 => 30,
            VwnVariant::Vwn4 => 31,
            VwnVariant::Vwn5 => 7,
            VwnVariant::VwnRpa => 8,
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct VwnParams {
    a: f64,
    x0: f64,
    b: f64,
    c: f64,
}

// VWN5 (ID 7) parameters
const VWN5_PARA: VwnParams = VwnParams { a: 0.0310907, x0: -0.10498, b: 3.72744, c: 12.9352 };
const VWN5_FERRO: VwnParams = VwnParams { a: 0.01554535, x0: -0.32500, b: 7.06042, c: 18.0578 };
const VWN5_ALPHA: VwnParams = VwnParams { a: -1.0 / (6.0 * std::f64::consts::PI * std::f64::consts::PI), x0: -0.0047584, b: 1.13107, c: 13.0045 };

// VWN-RPA (ID 8) parameters
const VWN_RPA_PARA: VwnParams = VwnParams { a: 0.0310907, x0: -0.409286, b: 13.0720, c: 42.7198 };
const VWN_RPA_FERRO: VwnParams = VwnParams { a: 0.01554535, x0: -0.743294, b: 20.1231, c: 101.578 };
const VWN_RPA_ALPHA: VwnParams = VwnParams { a: -1.0 / (6.0 * std::f64::consts::PI * std::f64::consts::PI), x0: -0.228344, b: 1.06835, c: 11.4813 };

#[inline(always)]
fn vwn_kernel(x: f64, p: &VwnParams) -> f64 {
    let q = (4.0 * p.c - p.b * p.b).sqrt();
    let xx = x * x + p.b * x + p.c;
    let xx0 = p.x0 * p.x0 + p.b * p.x0 + p.c;

    let atan1 = (q / (2.0 * x + p.b)).atan();
    let term1 = (x * x / xx).ln() + (2.0 * p.b / q) * atan1;

    let term2 = ((x - p.x0) * (x - p.x0) / xx).ln()
        + (2.0 * (p.b + 2.0 * p.x0) / q) * atan1;

    p.a * (term1 - (p.b * p.x0 / xx0) * term2)
}

#[derive(Debug, Clone)]
pub struct VwnCorrelation {
    spin: Spin,
    variant: VwnVariant,
}

impl VwnCorrelation {
    /// Creates VWN5 functional (ID 7)
    pub fn new(spin: Spin) -> Self {
        Self { spin, variant: VwnVariant::Vwn5 }
    }

    /// Creates VWN-RPA functional (ID 8)
    pub fn new_rpa(spin: Spin) -> Self {
        Self { spin, variant: VwnVariant::VwnRpa }
    }

    /// Creates VWN1 functional (ID 28)
    pub fn new_vwn1(spin: Spin) -> Self {
        Self { spin, variant: VwnVariant::Vwn1 }
    }

    /// Creates VWN2 functional (ID 29)
    pub fn new_vwn2(spin: Spin) -> Self {
        Self { spin, variant: VwnVariant::Vwn2 }
    }

    /// Creates VWN3 functional (ID 30)
    pub fn new_vwn3(spin: Spin) -> Self {
        Self { spin, variant: VwnVariant::Vwn3 }
    }

    /// Creates VWN4 functional (ID 31)
    pub fn new_vwn4(spin: Spin) -> Self {
        Self { spin, variant: VwnVariant::Vwn4 }
    }
}

impl Functional for VwnCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("VWN functional info must exist")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for VwnCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / (8.0 / (9.0 * fz_denom));

        match self.spin {
            Spin::Unpolarized => {
                let p_para = if self.variant == VwnVariant::VwnRpa {
                    &VWN_RPA_PARA
                } else {
                    &VWN5_PARA
                };
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let x = rs(d).sqrt();
                        zk[i] = vwn_kernel(x, p_para);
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
                        let x = rs(rtot).sqrt();
                        let zeta = ((ra - rb) / rtot).clamp(-1.0, 1.0);
                        let f_zeta = ((1.0 + zeta).powf(4.0 / 3.0) + (1.0 - zeta).powf(4.0 / 3.0) - 2.0) / fz_denom;
                        let zeta4 = zeta.powi(4);

                        let ec0 = vwn_kernel(x, &VWN5_PARA);
                        let ec1 = vwn_kernel(x, &VWN5_FERRO);
                        let dmc = ec1 - ec0;

                        zk[i] = match self.variant {
                            VwnVariant::Vwn1 => {
                                ec0 * (1.0 - f_zeta) + ec1 * f_zeta
                            }
                            VwnVariant::Vwn2 => {
                                let rpa0 = vwn_kernel(x, &VWN_RPA_PARA);
                                let rpa1 = vwn_kernel(x, &VWN_RPA_FERRO);
                                let drpa = rpa1 - rpa0;
                                let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                                ec0 + ac_rpa * c0 * f_zeta * (1.0 - zeta4) - drpa * f_zeta * (1.0 - zeta4) + dmc * f_zeta
                            }
                            VwnVariant::Vwn3 => {
                                let rpa0 = vwn_kernel(x, &VWN_RPA_PARA);
                                let rpa1 = vwn_kernel(x, &VWN_RPA_FERRO);
                                let drpa = rpa1 - rpa0;
                                let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                                ec0 + (dmc / drpa) * ac_rpa * c0 * f_zeta * (1.0 - zeta4) + dmc * f_zeta * zeta4
                            }
                            VwnVariant::Vwn4 => {
                                let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                                ec0 + ac_rpa * c0 * f_zeta * (1.0 - zeta4) + dmc * f_zeta * zeta4
                            }
                            VwnVariant::Vwn5 => {
                                let ac_mc = vwn_kernel(x, &VWN5_ALPHA);
                                ec0 + ac_mc * c0 * f_zeta * (1.0 - zeta4) + dmc * f_zeta * zeta4
                            }
                            VwnVariant::VwnRpa => {
                                let rpa0 = vwn_kernel(x, &VWN_RPA_PARA);
                                let rpa1 = vwn_kernel(x, &VWN_RPA_FERRO);
                                let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                                rpa0 + ac_rpa * c0 * f_zeta * (1.0 - zeta4) + (rpa1 - rpa0) * f_zeta * zeta4
                            }
                        };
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
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
    ) {
        if let Some(ref mut z) = zk {
            self.eval_exc(np, rho, z);
        }

        let h = 1.0e-6;
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d <= MIN_DENSITY {
                        if let Some(ref mut v) = vrho { v[i] = 0.0; }
                        continue;
                    }
                    if let Some(ref mut v) = vrho {
                        let mut zp = [0.0];
                        let mut zm = [0.0];
                        self.eval_exc(1, &[d + h], &mut zp);
                        self.eval_exc(1, &[d - h], &mut zm);
                        v[i] = ((d + h) * zp[0] - (d - h) * zm[0]) / (2.0 * h);
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut v) = vrho {
                            v[2 * i] = 0.0;
                            v[2 * i + 1] = 0.0;
                        }
                        continue;
                    }

                    if let Some(ref mut v) = vrho {
                        let mut zp = [0.0];
                        let mut zm = [0.0];

                        // Differentiate w.r.t ra
                        self.eval_exc(1, &[ra + h, rb], &mut zp);
                        self.eval_exc(1, &[ra - h, rb], &mut zm);
                        v[2 * i] = ((rtot + h) * zp[0] - (rtot - h) * zm[0]) / (2.0 * h);

                        // Differentiate w.r.t rb
                        self.eval_exc(1, &[ra, rb + h], &mut zp);
                        self.eval_exc(1, &[ra, rb - h], &mut zm);
                        v[2 * i + 1] = ((rtot + h) * zp[0] - (rtot - h) * zm[0]) / (2.0 * h);
                    }
                }
            }
        }
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {
        unimplemented!("VWN fxc not yet implemented");
    }
}
