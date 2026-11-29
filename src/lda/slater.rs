//! Slater exchange functional (XC_LDA_X, ID = 1)
//!
//! References:
//! - P. A. M. Dirac, Proc. Cambridge Philos. Soc. 26, 376 (1930)
//! - J. C. Slater, Phys. Rev. 81, 385 (1951)

use crate::constants::{
    CX_SLATER, FOUR_NINTHS, FOUR_THIRDS, MIN_DENSITY, ONE_THIRD, TWO_CBRT,
};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static SLATER_INFO: FunctionalInfo = FunctionalInfo {
    id: 1,
    codename: "XC_LDA_X",
    name: "Slater exchange",
    family: Family::Lda,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: true,
        kxc: true,
        lxc: false,
    },
    references: &[
        "P. A. M. Dirac, Proc. Cambridge Philos. Soc. 26, 376 (1930)",
        "J. C. Slater, Phys. Rev. 81, 385 (1951)",
    ],
    doi: &["10.1017/S0305004100016108", "10.1103/PhysRev.81.385"],
};

#[derive(Debug, Clone)]
pub struct SlaterExchange {
    spin: Spin,
    alpha: f64,
}

impl SlaterExchange {
    /// Creates a new Slater exchange functional with standard $\alpha = 2/3$
    pub fn new(spin: Spin) -> Self {
        Self { spin, alpha: 2.0 / 3.0 }
    }

    /// Creates a Slater exchange with custom $\alpha$ (e.g. $X\alpha$ method where $\alpha \approx 0.7$)
    pub fn with_alpha(spin: Spin, alpha: f64) -> Self {
        Self { spin, alpha }
    }
}

impl Functional for SlaterExchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &SLATER_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for SlaterExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let cx = self.alpha * 1.5 * CX_SLATER;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        zk[i] = -cx * d.powf(ONE_THIRD);
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                let factor = TWO_CBRT * cx;
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let ea = if ra > MIN_DENSITY { ra.powf(FOUR_THIRDS) } else { 0.0 };
                        let eb = if rb > MIN_DENSITY { rb.powf(FOUR_THIRDS) } else { 0.0 };
                        zk[i] = -factor * (ea + eb) / rtot;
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
        let cx = self.alpha * 1.5 * CX_SLATER;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let cbrt_rho = d.powf(ONE_THIRD);
                        let eps = -cx * cbrt_rho;
                        if let Some(ref mut z) = zk {
                            z[i] = eps;
                        }
                        if let Some(ref mut v) = vrho {
                            v[i] = FOUR_THIRDS * eps;
                        }
                    } else {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut v) = vrho {
                            v[i] = 0.0;
                        }
                    }
                }
            }
            Spin::Polarized => {
                let factor = TWO_CBRT * cx;
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let cbrt_ra = if ra > MIN_DENSITY { ra.powf(ONE_THIRD) } else { 0.0 };
                        let cbrt_rb = if rb > MIN_DENSITY { rb.powf(ONE_THIRD) } else { 0.0 };

                        if let Some(ref mut z) = zk {
                            let ea = ra * cbrt_ra;
                            let eb = rb * cbrt_rb;
                            z[i] = -factor * (ea + eb) / rtot;
                        }

                        if let Some(ref mut v) = vrho {
                            let va = if ra > MIN_DENSITY {
                                -FOUR_THIRDS * cx * (2.0 * ra).powf(ONE_THIRD)
                            } else {
                                0.0
                            };
                            let vb = if rb > MIN_DENSITY {
                                -FOUR_THIRDS * cx * (2.0 * rb).powf(ONE_THIRD)
                            } else {
                                0.0
                            };
                            v[2 * i] = va;
                            v[2 * i + 1] = vb;
                        }
                    } else {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut v) = vrho {
                            v[2 * i] = 0.0;
                            v[2 * i + 1] = 0.0;
                        }
                    }
                }
            }
        }
    }

    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]) {
        let cx = self.alpha * 1.5 * CX_SLATER;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        v2rho2[i] = -FOUR_NINTHS * cx * d.powf(-2.0 / 3.0);
                    } else {
                        v2rho2[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];

                    let f_aa = if ra > MIN_DENSITY {
                        -FOUR_NINTHS * cx * 2.0 * (2.0 * ra).powf(-2.0 / 3.0)
                    } else {
                        0.0
                    };
                    let f_ab = 0.0;
                    let f_bb = if rb > MIN_DENSITY {
                        -FOUR_NINTHS * cx * 2.0 * (2.0 * rb).powf(-2.0 / 3.0)
                    } else {
                        0.0
                    };

                    v2rho2[3 * i] = f_aa;
                    v2rho2[3 * i + 1] = f_ab;
                    v2rho2[3 * i + 2] = f_bb;
                }
            }
        }
    }
}
