//! Perdew & Zunger 1981 LDA correlation functional (XC_LDA_C_PZ, ID = 9)
//!
//! References:
//! - J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981)

use crate::constants::{MIN_DENSITY, rs};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static PZ_INFO: FunctionalInfo = FunctionalInfo {
    id: 9,
    codename: "XC_LDA_C_PZ",
    name: "Perdew & Zunger (1981)",
    family: Family::Lda,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. P. Perdew and A. Zunger, Phys. Rev. B 23, 5048 (1981)"],
    doi: &["10.1103/PhysRevB.23.5048"],
};

#[inline(always)]
fn pz_kernel(r: f64, para: bool) -> f64 {
    if r >= 1.0 {
        let (gamma, beta1, beta2) = if para {
            (-0.1423, 1.0529, 0.3334)
        } else {
            (-0.0843, 1.3981, 0.2611)
        };
        let r12 = r.sqrt();
        gamma / (1.0 + beta1 * r12 + beta2 * r)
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

#[derive(Debug, Clone)]
pub struct PzCorrelation {
    spin: Spin,
}

impl PzCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }
}

impl Functional for PzCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &PZ_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for PzCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let r = rs(d);
                        zk[i] = pz_kernel(r, true);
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
                        let r = rs(rtot);
                        let zeta = ((ra - rb) / rtot).clamp(-1.0, 1.0);

                        let ec0 = pz_kernel(r, true);
                        let ec1 = pz_kernel(r, false);

                        let f_zeta = ((1.0 + zeta).powf(4.0 / 3.0) + (1.0 - zeta).powf(4.0 / 3.0) - 2.0) / fz_denom;
                        zk[i] = ec0 + f_zeta * (ec1 - ec0);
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
        unimplemented!("PZ81 fxc not yet implemented");
    }
}
