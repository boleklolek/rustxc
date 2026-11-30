//! Thomas-Fermi kinetic energy functional (XC_LDA_K_TF, ID = 50)
//!
//! References:
//! - L. H. Thomas, Proc. Cambridge Philos. Soc. 23, 542 (1927)
//! - E. Fermi, Rend. Accad. Naz. Lincei 6, 602 (1927)

use std::f64::consts::PI;

use crate::constants::MIN_DENSITY;
use crate::traits::{Functional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static TF_INFO: FunctionalInfo = FunctionalInfo {
    id: 50,
    codename: "XC_LDA_K_TF",
    name: "Thomas-Fermi kinetic energy",
    family: Family::Lda,
    kind: Kind::Kinetic,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "L. H. Thomas, Proc. Cambridge Philos. Soc. 23, 542 (1927)",
        "E. Fermi, Rend. Accad. Naz. Lincei 6, 602 (1927)",
    ],
    doi: &["10.1017/S0305004100011683"],
};

#[derive(Debug, Clone)]
pub struct ThomasFermiKinetic {
    spin: Spin,
}

impl ThomasFermiKinetic {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[inline(always)]
    fn cf(&self) -> f64 {
        0.3 * (3.0 * PI * PI).powf(2.0 / 3.0)
    }
}

impl Functional for ThomasFermiKinetic {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &TF_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for ThomasFermiKinetic {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let cf = self.cf();

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        zk[i] = cf * d.powf(2.0 / 3.0);
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                let factor = 2.0_f64.powf(2.0 / 3.0) * cf;
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let ta = if ra > MIN_DENSITY { ra.powf(5.0 / 3.0) } else { 0.0 };
                        let tb = if rb > MIN_DENSITY { rb.powf(5.0 / 3.0) } else { 0.0 };
                        zk[i] = 0.5 * factor * (ta + tb) / rtot;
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
        let cf = self.cf();

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let eps = cf * d.powf(2.0 / 3.0);
                        if let Some(ref mut z) = zk {
                            z[i] = eps;
                        }
                        if let Some(ref mut v) = vrho {
                            v[i] = (5.0 / 3.0) * eps;
                        }
                    } else {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut v) = vrho { v[i] = 0.0; }
                    }
                }
            }
            Spin::Polarized => {
                let factor = 2.0_f64.powf(2.0 / 3.0) * cf;
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let ta = if ra > MIN_DENSITY { ra.powf(5.0 / 3.0) } else { 0.0 };
                        let tb = if rb > MIN_DENSITY { rb.powf(5.0 / 3.0) } else { 0.0 };

                        if let Some(ref mut z) = zk {
                            z[i] = 0.5 * factor * (ta + tb) / rtot;
                        }
                        if let Some(ref mut v) = vrho {
                            let va = if ra > MIN_DENSITY {
                                (5.0 / 3.0) * cf * (2.0 * ra).powf(2.0 / 3.0)
                            } else {
                                0.0
                            };
                            let vb = if rb > MIN_DENSITY {
                                (5.0 / 3.0) * cf * (2.0 * rb).powf(2.0 / 3.0)
                            } else {
                                0.0
                            };
                            v[2 * i] = va;
                            v[2 * i + 1] = vb;
                        }
                    } else {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut v) = vrho { v[2 * i] = 0.0; v[2 * i + 1] = 0.0; }
                    }
                }
            }
        }
    }

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {
        unimplemented!("Thomas-Fermi fxc not yet implemented");
    }
}
