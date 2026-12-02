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

use crate::autodiff::{Dual, Dual2, DualVec};
use crate::catalog_generated::lookup_info_by_id;
use crate::common::f_zeta_dv;
use crate::constants::{MIN_DENSITY, RS_FACTOR};
use crate::lda::{eval_lda_from_rho_zeta, f_zeta_dual, rs_3d_dual};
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
fn vwn_kernel(x: Dual, p: &VwnParams) -> Dual {
    let q = (4.0 * p.c - p.b * p.b).sqrt();
    let xx = x * x + x * p.b + p.c;
    let xx0 = p.x0 * p.x0 + p.b * p.x0 + p.c;

    let atan1 = (Dual::constant(q) / (x * 2.0 + p.b)).atan();
    let term1 = (x * x / xx).ln() + atan1 * (2.0 * p.b / q);

    let dx0 = x - p.x0;
    let term2 = (dx0 * dx0 / xx).ln() + atan1 * (2.0 * (p.b + 2.0 * p.x0) / q);

    (term1 - term2 * (p.b * p.x0 / xx0)) * p.a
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

#[inline(always)]
fn vwn_kernel_dv<const N: usize>(x: DualVec<N>, p: &VwnParams) -> DualVec<N> {
    let q = (4.0 * p.c - p.b * p.b).sqrt();
    let xx = x * x + x * p.b + p.c;
    let xx0 = p.x0 * p.x0 + p.b * p.x0 + p.c;

    let atan1 = (DualVec::constant(q) / (x * 2.0 + p.b)).atan();
    let term1 = (x * x / xx).ln() + atan1 * (2.0 * p.b / q);

    let dx0 = x - p.x0;
    let term2 = (dx0 * dx0 / xx).ln() + atan1 * (2.0 * (p.b + 2.0 * p.x0) / q);

    (term1 - term2 * (p.b * p.x0 / xx0)) * p.a
}

/// Evaluates VWN5 correlation energy per particle as a `DualVec<N>` function of `(rs, zeta)`.
#[inline(always)]
pub(crate) fn vwn5_dv<const N: usize>(rs: DualVec<N>, zeta: DualVec<N>) -> DualVec<N> {
    let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
    let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
    let x = rs.sqrt();
    let ec0 = vwn_kernel_dv(x, &VWN5_PARA);
    if zeta.val == 0.0 && zeta.der.iter().all(|&d| d == 0.0) {
        return ec0;
    }
    let ec1 = vwn_kernel_dv(x, &VWN5_FERRO);
    let ac = vwn_kernel_dv(x, &VWN5_ALPHA);
    let fz = f_zeta_dv(zeta);
    let z4 = zeta.powi(4);
    ec0 + ac * c0 * fz * (DualVec::constant(1.0) - z4) + (ec1 - ec0) * fz * z4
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
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
    ) {
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
        let variant = self.variant;

        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let x = rs_3d_dual(rtot).sqrt();
            if self.spin == Spin::Unpolarized {
                let p_para = if variant == VwnVariant::VwnRpa {
                    &VWN_RPA_PARA
                } else {
                    &VWN5_PARA
                };
                return vwn_kernel(x, p_para);
            }

            let f_zeta = f_zeta_dual(zeta);
            let zeta4 = zeta.powi(4);
            let omz4 = Dual::constant(1.0) - zeta4;
            let ec0 = vwn_kernel(x, &VWN5_PARA);
            let ec1 = vwn_kernel(x, &VWN5_FERRO);
            let dmc = ec1 - ec0;

            match variant {
                VwnVariant::Vwn1 => ec0 * (Dual::constant(1.0) - f_zeta) + ec1 * f_zeta,
                VwnVariant::Vwn2 => {
                    let rpa0 = vwn_kernel(x, &VWN_RPA_PARA);
                    let rpa1 = vwn_kernel(x, &VWN_RPA_FERRO);
                    let drpa = rpa1 - rpa0;
                    let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                    ec0 + ac_rpa * c0 * f_zeta * omz4 - drpa * f_zeta * omz4 + dmc * f_zeta
                }
                VwnVariant::Vwn3 => {
                    let rpa0 = vwn_kernel(x, &VWN_RPA_PARA);
                    let rpa1 = vwn_kernel(x, &VWN_RPA_FERRO);
                    let drpa = rpa1 - rpa0;
                    let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                    ec0 + (dmc / drpa) * ac_rpa * c0 * f_zeta * omz4 + dmc * f_zeta * zeta4
                }
                VwnVariant::Vwn4 => {
                    let ac_rpa = vwn_kernel(x, &VWN_RPA_ALPHA);
                    ec0 + ac_rpa * c0 * f_zeta * omz4 + dmc * f_zeta * zeta4
                }
                VwnVariant::Vwn5 => {
                    let ac_mc = vwn_kernel(x, &VWN5_ALPHA);
                    ec0 + ac_mc * c0 * f_zeta * omz4 + dmc * f_zeta * zeta4
                }
                VwnVariant::VwnRpa => {
                    let rpa0 = vwn_kernel(x, &VWN_RPA_PARA);
                    let rpa1 = vwn_kernel(x, &VWN_RPA_FERRO);
                    rpa0 * (Dual::constant(1.0) - f_zeta) + rpa1 * f_zeta
                }
            }
        });
    }

    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]) {
        #[inline(always)]
        fn vwn_kernel_d2<const N: usize>(x: Dual2<N>, p: &VwnParams) -> Dual2<N> {
            let q = (4.0 * p.c - p.b * p.b).sqrt();
            let xx = x * x + x * p.b + p.c;
            let xx0 = p.x0 * p.x0 + p.b * p.x0 + p.c;
            let atan1 = (Dual2::constant(q) / (x * 2.0 + p.b)).atan();
            let term1 = (x * x / xx).ln() + atan1 * (2.0 * p.b / q);
            let dx0 = x - p.x0;
            let term2 = (dx0 * dx0 / xx).ln() + atan1 * (2.0 * (p.b + 2.0 * p.x0) / q);
            (term1 - term2 * (p.b * p.x0 / xx0)) * p.a
        }

        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / (8.0 / (9.0 * fz_denom));
        let variant = self.variant;

        match self.spin {
            Spin::Unpolarized => {
                let p_para = if variant == VwnVariant::VwnRpa {
                    &VWN_RPA_PARA
                } else {
                    &VWN5_PARA
                };
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        v2rho2[i] = 0.0;
                        continue;
                    }
                    let rv = Dual2::<1>::var(r, 0);
                    let x = (Dual2::constant(RS_FACTOR) / rv.cbrt()).sqrt();
                    let e = rv * vwn_kernel_d2(x, p_para);
                    v2rho2[i] = e.hes[0][0];
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        v2rho2[3 * i..3 * i + 3].fill(0.0);
                        continue;
                    }
                    let rav = Dual2::<2>::var(ra, 0);
                    let rbv = Dual2::<2>::var(rb, 1);
                    let rv = rav + rbv;
                    let x = (Dual2::constant(RS_FACTOR) / rv.cbrt()).sqrt();
                    let zeta = (rav - rbv) / rv;
                    let opz = if 1.0 + zeta.val <= 1e-15 {
                        Dual2::constant(0.0)
                    } else {
                        (Dual2::constant(1.0) + zeta).powf(4.0 / 3.0)
                    };
                    let omz = if 1.0 - zeta.val <= 1e-15 {
                        Dual2::constant(0.0)
                    } else {
                        (Dual2::constant(1.0) - zeta).powf(4.0 / 3.0)
                    };
                    let f_zeta = (opz + omz - 2.0) / fz_denom;
                    let zeta4 = zeta.powi(4);
                    let omz4 = Dual2::constant(1.0) - zeta4;
                    let ec0 = vwn_kernel_d2(x, &VWN5_PARA);
                    let ec1 = vwn_kernel_d2(x, &VWN5_FERRO);
                    let dmc = ec1 - ec0;

                    let eps = match variant {
                        VwnVariant::Vwn1 => ec0 * (Dual2::constant(1.0) - f_zeta) + ec1 * f_zeta,
                        VwnVariant::Vwn2 => {
                            let rpa0 = vwn_kernel_d2(x, &VWN_RPA_PARA);
                            let rpa1 = vwn_kernel_d2(x, &VWN_RPA_FERRO);
                            let drpa = rpa1 - rpa0;
                            let ac_rpa = vwn_kernel_d2(x, &VWN_RPA_ALPHA);
                            ec0 + ac_rpa * c0 * f_zeta * omz4 - drpa * f_zeta * omz4 + dmc * f_zeta
                        }
                        VwnVariant::Vwn3 => {
                            let rpa0 = vwn_kernel_d2(x, &VWN_RPA_PARA);
                            let rpa1 = vwn_kernel_d2(x, &VWN_RPA_FERRO);
                            let drpa = rpa1 - rpa0;
                            let ac_rpa = vwn_kernel_d2(x, &VWN_RPA_ALPHA);
                            ec0 + (dmc / drpa) * ac_rpa * c0 * f_zeta * omz4 + dmc * f_zeta * zeta4
                        }
                        VwnVariant::Vwn4 => {
                            let ac_rpa = vwn_kernel_d2(x, &VWN_RPA_ALPHA);
                            ec0 + ac_rpa * c0 * f_zeta * omz4 + dmc * f_zeta * zeta4
                        }
                        VwnVariant::Vwn5 => {
                            let ac_mc = vwn_kernel_d2(x, &VWN5_ALPHA);
                            ec0 + ac_mc * c0 * f_zeta * omz4 + dmc * f_zeta * zeta4
                        }
                        VwnVariant::VwnRpa => {
                            let rpa0 = vwn_kernel_d2(x, &VWN_RPA_PARA);
                            let rpa1 = vwn_kernel_d2(x, &VWN_RPA_FERRO);
                            rpa0 * (Dual2::constant(1.0) - f_zeta) + rpa1 * f_zeta
                        }
                    };
                    let e = rv * eps;
                    v2rho2[3 * i] = e.hes[0][0];
                    v2rho2[3 * i + 1] = e.hes[0][1];
                    v2rho2[3 * i + 2] = e.hes[1][1];
                }
            }
        }
    }
}
