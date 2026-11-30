//! Vosko, Wilk & Nusair LDA correlation functionals (XC_LDA_C_VWN, ID = 7; XC_LDA_C_VWN_RPA, ID = 8)
//!
//! References:
//! - S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)

use crate::constants::{MIN_DENSITY, rs};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static VWN5_INFO: FunctionalInfo = FunctionalInfo {
    id: 7,
    codename: "XC_LDA_C_VWN",
    name: "Vosko, Wilk & Nusair (VWN5)",
    family: Family::Lda,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)"],
    doi: &["10.1139/p80-159"],
};

pub static VWN_RPA_INFO: FunctionalInfo = FunctionalInfo {
    id: 8,
    codename: "XC_LDA_C_VWN_RPA",
    name: "Vosko, Wilk & Nusair (VWN-RPA)",
    family: Family::Lda,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["S. H. Vosko, L. Wilk, and M. Nusair, Can. J. Phys. 58, 1200 (1980)"],
    doi: &["10.1139/p80-159"],
};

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
const VWN_RPA_FERRO: VwnParams = VwnParams { a: 0.01554535, x0: -0.743294, b: 20.1231, c: 101.438 };
const VWN_RPA_ALPHA: VwnParams = VwnParams { a: -1.0 / (6.0 * std::f64::consts::PI * std::f64::consts::PI), x0: -0.228344, b: 1.06835, c: 19.8392 };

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
    rpa: bool,
}

impl VwnCorrelation {
    /// Creates VWN5 functional (ID 7)
    pub fn new(spin: Spin) -> Self {
        Self { spin, rpa: false }
    }

    /// Creates VWN-RPA functional (ID 8)
    pub fn new_rpa(spin: Spin) -> Self {
        Self { spin, rpa: true }
    }
}

impl Functional for VwnCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        if self.rpa { &VWN_RPA_INFO } else { &VWN5_INFO }
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for VwnCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let (p_para, p_ferro, p_alpha) = if self.rpa {
            (&VWN_RPA_PARA, &VWN_RPA_FERRO, &VWN_RPA_ALPHA)
        } else {
            (&VWN5_PARA, &VWN5_FERRO, &VWN5_ALPHA)
        };

        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / (8.0 / (9.0 * fz_denom));

        match self.spin {
            Spin::Unpolarized => {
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

                        let ec0 = vwn_kernel(x, p_para);
                        let ec1 = vwn_kernel(x, p_ferro);
                        let ac = vwn_kernel(x, p_alpha);

                        let f_zeta = ((1.0 + zeta).powf(4.0 / 3.0) + (1.0 - zeta).powf(4.0 / 3.0) - 2.0) / fz_denom;
                        let zeta4 = zeta.powi(4);

                        zk[i] = ec0 + ac * c0 * f_zeta * (1.0 - zeta4) + (ec1 - ec0) * f_zeta * zeta4;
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
                        let ep = (d + h) * zp[0];
                        let em = (d - h) * zm[0];
                        v[i] = (ep - em) / (2.0 * h);
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut v) = vrho { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                        continue;
                    }
                    if let Some(ref mut v) = vrho {
                        let mut zap = [0.0];
                        let mut zam = [0.0];
                        self.eval_exc(1, &[ra + h, rb], &mut zap);
                        self.eval_exc(1, &[ra - h, rb], &mut zam);
                        let e_ap = (ra + h + rb) * zap[0];
                        let e_am = (ra - h + rb) * zam[0];
                        v[2 * i] = (e_ap - e_am) / (2.0 * h);

                        let mut zbp = [0.0];
                        let mut zbm = [0.0];
                        self.eval_exc(1, &[ra, rb + h], &mut zbp);
                        self.eval_exc(1, &[ra, rb - h], &mut zbm);
                        let e_bp = (ra + rb + h) * zbp[0];
                        let e_bm = (ra + rb - h) * zbm[0];
                        v[2 * i + 1] = (e_bp - e_bm) / (2.0 * h);
                    }
                }
            }
        }
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {
        unimplemented!("VWN fxc not yet implemented");
    }
}
