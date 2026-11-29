//! Perdew & Wang 1992 LDA correlation functional (XC_LDA_C_PW, ID = 12)
//!
//! References:
//! - J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)

use crate::constants::{MIN_DENSITY, rs};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static PW92_INFO: FunctionalInfo = FunctionalInfo {
    id: 12,
    codename: "XC_LDA_C_PW",
    name: "Perdew & Wang 1992 (LDA correlation)",
    family: Family::Lda,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)"],
    doi: &["10.1103/PhysRevB.45.13244"],
};

struct Pw92Params {
    a: f64,
    alpha1: f64,
    beta1: f64,
    beta2: f64,
    beta3: f64,
    beta4: f64,
}

const PARAMS_PARA: Pw92Params = Pw92Params {
    a: 0.0310907,
    alpha1: 0.21370,
    beta1: 7.5957,
    beta2: 3.5876,
    beta3: 1.6382,
    beta4: 0.49294,
};

const PARAMS_FERRO: Pw92Params = Pw92Params {
    a: 0.01554535,
    alpha1: 0.20548,
    beta1: 14.1189,
    beta2: 6.1977,
    beta3: 3.3662,
    beta4: 0.62517,
};

const PARAMS_ALPHA: Pw92Params = Pw92Params {
    a: 0.0168869,
    alpha1: 0.11125,
    beta1: 10.357,
    beta2: 3.6231,
    beta3: 0.88026,
    beta4: 0.49671,
};

#[inline(always)]
fn g_pw92(rs: f64, p: &Pw92Params) -> f64 {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs2 = rs * rs;
    let q0 = 2.0 * p.a * (p.beta1 * rs12 + p.beta2 * rs + p.beta3 * rs32 + p.beta4 * rs2);
    -2.0 * p.a * (1.0 + p.alpha1 * rs) * (1.0 + 1.0 / q0).ln()
}

#[inline(always)]
fn g_pw92_with_deriv(rs: f64, p: &Pw92Params) -> (f64, f64) {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs2 = rs * rs;

    let q0 = 2.0 * p.a * (p.beta1 * rs12 + p.beta2 * rs + p.beta3 * rs32 + p.beta4 * rs2);
    let q1 = 2.0 * p.a * (0.5 * p.beta1 / rs12 + p.beta2 + 1.5 * p.beta3 * rs12 + 2.0 * p.beta4 * rs);

    let val = -2.0 * p.a * (1.0 + p.alpha1 * rs) * (1.0 + 1.0 / q0).ln();
    let dval_drs = -2.0 * p.a * p.alpha1 * (1.0 + 1.0 / q0).ln()
        + 2.0 * p.a * (1.0 + p.alpha1 * rs) * q1 / (q0 * (q0 + 1.0));

    (val, dval_drs)
}

#[derive(Debug, Clone)]
pub struct Pw92Correlation {
    spin: Spin,
}

impl Pw92Correlation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }
}

impl Functional for Pw92Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &PW92_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for Pw92Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / (8.0 / (9.0 * fz_denom)); // 1 / f''(0)

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let r = rs(d);
                        zk[i] = g_pw92(r, &PARAMS_PARA);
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

                        let ec0 = g_pw92(r, &PARAMS_PARA);
                        let ec1 = g_pw92(r, &PARAMS_FERRO);
                        let ac = -g_pw92(r, &PARAMS_ALPHA);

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
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let fpp0 = 8.0 / (9.0 * fz_denom);
        let c0 = 1.0 / fpp0;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let r = rs(d);
                        let (ec, dec_drs) = g_pw92_with_deriv(r, &PARAMS_PARA);
                        if let Some(ref mut z) = zk {
                            z[i] = ec;
                        }
                        if let Some(ref mut v) = vrho {
                            v[i] = ec - (r / 3.0) * dec_drs;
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
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let r = rs(rtot);
                        let zeta = ((ra - rb) / rtot).clamp(-0.999999999999, 0.999999999999);

                        let (ec0, dec0_drs) = g_pw92_with_deriv(r, &PARAMS_PARA);
                        let (ec1, dec1_drs) = g_pw92_with_deriv(r, &PARAMS_FERRO);
                        let (g_a, dg_a_drs) = g_pw92_with_deriv(r, &PARAMS_ALPHA);
                        let ac = -g_a;
                        let dac_drs = -dg_a_drs;

                        let opz = (1.0 + zeta).max(0.0);
                        let omz = (1.0 - zeta).max(0.0);
                        let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
                        let df_dzeta = (4.0 / 3.0) * (opz.powf(1.0 / 3.0) - omz.powf(1.0 / 3.0)) / fz_denom;

                        let zeta4 = zeta.powi(4);
                        let dzeta4 = 4.0 * zeta.powi(3);

                        let ec = ec0 + ac * c0 * f_zeta * (1.0 - zeta4) + (ec1 - ec0) * f_zeta * zeta4;
                        let dec_drs = dec0_drs
                            + dac_drs * c0 * f_zeta * (1.0 - zeta4)
                            + (dec1_drs - dec0_drs) * f_zeta * zeta4;

                        let dec_dzeta = ac * c0 * (df_dzeta * (1.0 - zeta4) - f_zeta * dzeta4)
                            + (ec1 - ec0) * (df_dzeta * zeta4 + f_zeta * dzeta4);

                        if let Some(ref mut z) = zk {
                            z[i] = ec;
                        }

                        if let Some(ref mut v) = vrho {
                            let common = ec - (r / 3.0) * dec_drs;
                            v[2 * i] = common + (1.0 - zeta) * dec_dzeta;
                            v[2 * i + 1] = common - (1.0 + zeta) * dec_dzeta;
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

    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {
        unimplemented!("PW92 fxc (2nd derivatives) not yet implemented");
    }
}
