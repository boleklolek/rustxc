//! Perdew & Wang 1992 LDA correlation functionals
//!
//! Implements:
//! - `XC_LDA_C_PW` (ID = 12): Perdew & Wang 1992
//! - `XC_LDA_C_PW_MOD` (ID = 13): Perdew & Wang 1992 (Modified, used in PBE and M06)
//! - `XC_LDA_C_OB_PW` (ID = 14): Ortiz & Ballone 1994 (PW parametrization)
//! - `XC_LDA_C_PW_RPA` (ID = 25): Perdew & Wang 1992 (fit to RPA energy)
//! - `XC_LDA_C_UPW92` (ID = 683): Ruggeri, Rios, and Alavi unrestricted fit
//! - `XC_LDA_C_RPW92` (ID = 684): Ruggeri, Rios, and Alavi restricted fit
//!
//! References:
//! - J. P. Perdew and Y. Wang, Phys. Rev. B 45, 13244 (1992)
//! - G. Ortiz and P. Ballone, Phys. Rev. B 50, 1391 (1994)
//! - M. Ruggeri, P. López Ríos, and A. Alavi, Phys. Rev. B 98, 161105 (2018)

use crate::autodiff::Dual2;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{MIN_DENSITY, RS_FACTOR, rs};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pw92ComponentParams {
    pub pp: f64,
    pub a: f64,
    pub alpha1: f64,
    pub beta1: f64,
    pub beta2: f64,
    pub beta3: f64,
    pub beta4: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pw92VariantParams {
    pub para: Pw92ComponentParams,
    pub ferro: Pw92ComponentParams,
    pub alpha: Pw92ComponentParams,
    pub fz20: f64,
}

pub const PARAMS_PW: Pw92VariantParams = Pw92VariantParams {
    para: Pw92ComponentParams {
        pp: 1.0,
        a: 0.031091,
        alpha1: 0.21370,
        beta1: 7.5957,
        beta2: 3.5876,
        beta3: 1.6382,
        beta4: 0.49294,
    },
    ferro: Pw92ComponentParams {
        pp: 1.0,
        a: 0.015545,
        alpha1: 0.20548,
        beta1: 14.1189,
        beta2: 6.1977,
        beta3: 3.3662,
        beta4: 0.62517,
    },
    alpha: Pw92ComponentParams {
        pp: 1.0,
        a: 0.016887,
        alpha1: 0.11125,
        beta1: 10.357,
        beta2: 3.6231,
        beta3: 0.88026,
        beta4: 0.49671,
    },
    fz20: 1.709921,
};

pub const PARAMS_PW_MOD: Pw92VariantParams = Pw92VariantParams {
    para: Pw92ComponentParams {
        pp: 1.0,
        a: 0.0310907,
        alpha1: 0.21370,
        beta1: 7.5957,
        beta2: 3.5876,
        beta3: 1.6382,
        beta4: 0.49294,
    },
    ferro: Pw92ComponentParams {
        pp: 1.0,
        a: 0.01554535,
        alpha1: 0.20548,
        beta1: 14.1189,
        beta2: 6.1977,
        beta3: 3.3662,
        beta4: 0.62517,
    },
    alpha: Pw92ComponentParams {
        pp: 1.0,
        a: 0.0168869,
        alpha1: 0.11125,
        beta1: 10.357,
        beta2: 3.6231,
        beta3: 0.88026,
        beta4: 0.49671,
    },
    fz20: 1.709920934161365617563962776245,
};

pub const PARAMS_OB_PW: Pw92VariantParams = Pw92VariantParams {
    para: Pw92ComponentParams {
        pp: 1.0,
        a: 0.031091,
        alpha1: 0.026481,
        beta1: 7.5957,
        beta2: 3.5876,
        beta3: -0.46647,
        beta4: 0.13354,
    },
    ferro: Pw92ComponentParams {
        pp: 1.0,
        a: 0.015545,
        alpha1: 0.022465,
        beta1: 14.1189,
        beta2: 6.1977,
        beta3: -0.56043,
        beta4: 0.11313,
    },
    alpha: Pw92ComponentParams {
        pp: 1.0,
        a: 0.016887,
        alpha1: 0.11125,
        beta1: 10.357,
        beta2: 3.6231,
        beta3: 0.88026,
        beta4: 0.49671,
    },
    fz20: 1.709921,
};

pub const PARAMS_PW_RPA: Pw92VariantParams = Pw92VariantParams {
    para: Pw92ComponentParams {
        pp: 0.75,
        a: 0.031091,
        alpha1: 0.082477,
        beta1: 5.1486,
        beta2: 1.6483,
        beta3: 0.23647,
        beta4: 0.20614,
    },
    ferro: Pw92ComponentParams {
        pp: 0.75,
        a: 0.015545,
        alpha1: 0.035374,
        beta1: 6.4869,
        beta2: 1.3083,
        beta3: 0.15180,
        beta4: 0.082349,
    },
    alpha: Pw92ComponentParams {
        pp: 1.0,
        a: 0.016887,
        alpha1: 0.028829,
        beta1: 10.357,
        beta2: 3.6231,
        beta3: 0.47990,
        beta4: 0.12279,
    },
    fz20: 1.709921,
};

pub const PARAMS_UPW92: Pw92VariantParams = Pw92VariantParams {
    para: Pw92ComponentParams {
        pp: 1.0,
        a: 0.0310907,
        alpha1: 0.227012,
        beta1: 7.5957,
        beta2: 3.5876,
        beta3: 1.76522,
        beta4: 0.523918,
    },
    ferro: Pw92ComponentParams {
        pp: 1.0,
        a: 0.01554535,
        alpha1: 0.264193,
        beta1: 14.1189,
        beta2: 6.1977,
        beta3: 4.78287,
        beta4: 0.750424,
    },
    alpha: Pw92ComponentParams {
        pp: 1.0,
        a: 0.0168869,
        alpha1: 0.11125,
        beta1: 10.357,
        beta2: 3.6231,
        beta3: 0.88026,
        beta4: 0.49671,
    },
    fz20: 1.709920934161365617563962776245,
};

pub const PARAMS_RPW92: Pw92VariantParams = Pw92VariantParams {
    para: Pw92ComponentParams {
        pp: 1.0,
        a: 0.0310907,
        alpha1: 0.21370,
        beta1: 7.5957,
        beta2: 3.5876,
        beta3: 1.6382,
        beta4: 0.49294,
    },
    ferro: Pw92ComponentParams {
        pp: 1.0,
        a: 0.01554535,
        alpha1: 0.266529,
        beta1: 14.1189,
        beta2: 6.1977,
        beta3: 4.86059,
        beta4: 0.750188,
    },
    alpha: Pw92ComponentParams {
        pp: 1.0,
        a: 0.0168869,
        alpha1: 0.11125,
        beta1: 10.357,
        beta2: 3.6231,
        beta3: 0.88026,
        beta4: 0.49671,
    },
    fz20: 1.709920934161365617563962776245,
};

#[inline(always)]
pub fn g_pw92(rs: f64, p: &Pw92ComponentParams) -> f64 {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs_pp = if p.pp == 1.0 {
        rs * rs
    } else {
        rs.powf(p.pp + 1.0)
    };
    let q0 = 2.0 * p.a * (p.beta1 * rs12 + p.beta2 * rs + p.beta3 * rs32 + p.beta4 * rs_pp);
    -2.0 * p.a * (1.0 + p.alpha1 * rs) * (1.0 + 1.0 / q0).ln()
}

#[inline(always)]
pub fn g_pw92_with_deriv(rs: f64, p: &Pw92ComponentParams) -> (f64, f64) {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let (rs_pp, d_rs_pp) = if p.pp == 1.0 {
        (rs * rs, 2.0 * rs)
    } else {
        (rs.powf(p.pp + 1.0), (p.pp + 1.0) * rs.powf(p.pp))
    };

    let q0 = 2.0 * p.a * (p.beta1 * rs12 + p.beta2 * rs + p.beta3 * rs32 + p.beta4 * rs_pp);
    let q1 = 2.0 * p.a * (0.5 * p.beta1 / rs12 + p.beta2 + 1.5 * p.beta3 * rs12 + p.beta4 * d_rs_pp);

    let val = -2.0 * p.a * (1.0 + p.alpha1 * rs) * (1.0 + 1.0 / q0).ln();
    let dval_drs = -2.0 * p.a * p.alpha1 * (1.0 + 1.0 / q0).ln()
        + 2.0 * p.a * (1.0 + p.alpha1 * rs) * q1 / (q0 * (q0 + 1.0));

    (val, dval_drs)
}

#[derive(Debug, Clone)]
pub struct Pw92Correlation {
    spin: Spin,
    id: i32,
    params: Pw92VariantParams,
}

impl Pw92Correlation {
    /// Creates standard Perdew & Wang 1992 LDA correlation (XC_LDA_C_PW, ID = 12)
    pub fn new(spin: Spin) -> Self {
        Self::new_pw(spin)
    }

    /// Creates standard Perdew & Wang 1992 (XC_LDA_C_PW, ID = 12)
    pub fn new_pw(spin: Spin) -> Self {
        Self {
            spin,
            id: 12,
            params: PARAMS_PW,
        }
    }

    /// Creates modified Perdew & Wang 1992 (XC_LDA_C_PW_MOD, ID = 13)
    pub fn new_mod(spin: Spin) -> Self {
        Self {
            spin,
            id: 13,
            params: PARAMS_PW_MOD,
        }
    }

    /// Creates Ortiz & Ballone PW parametrization (XC_LDA_C_OB_PW, ID = 14)
    pub fn new_ob(spin: Spin) -> Self {
        Self {
            spin,
            id: 14,
            params: PARAMS_OB_PW,
        }
    }

    /// Creates Perdew & Wang RPA fit (XC_LDA_C_PW_RPA, ID = 25)
    pub fn new_rpa(spin: Spin) -> Self {
        Self {
            spin,
            id: 25,
            params: PARAMS_PW_RPA,
        }
    }

    /// Creates Ruggeri, Rios, and Alavi unrestricted fit (XC_LDA_C_UPW92, ID = 683)
    pub fn new_upw92(spin: Spin) -> Self {
        Self {
            spin,
            id: 683,
            params: PARAMS_UPW92,
        }
    }

    /// Creates Ruggeri, Rios, and Alavi restricted fit (XC_LDA_C_RPW92, ID = 684)
    pub fn new_rpw92(spin: Spin) -> Self {
        Self {
            spin,
            id: 684,
            params: PARAMS_RPW92,
        }
    }
}

impl Functional for Pw92Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).expect("Valid PW92 variant ID")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for Pw92Correlation {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / self.params.fz20;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let r = rs(d);
                        zk[i] = g_pw92(r, &self.params.para);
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

                        let ec0 = g_pw92(r, &self.params.para);
                        let ec1 = g_pw92(r, &self.params.ferro);
                        let ac = -g_pw92(r, &self.params.alpha);

                        let opz = (1.0 + zeta).max(0.0);
                        let omz = (1.0 - zeta).max(0.0);
                        let f_zeta = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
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
        let c0 = 1.0 / self.params.fz20;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let d = rho[i];
                    if d > MIN_DENSITY {
                        let r = rs(d);
                        let (ec, dec_drs) = g_pw92_with_deriv(r, &self.params.para);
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

                        let (ec0, dec0_drs) = g_pw92_with_deriv(r, &self.params.para);
                        let (ec1, dec1_drs) = g_pw92_with_deriv(r, &self.params.ferro);
                        let (g_a, dg_a_drs) = g_pw92_with_deriv(r, &self.params.alpha);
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

    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]) {
        #[inline(always)]
        fn g_pw92_d2<const N: usize>(rs: Dual2<N>, p: &Pw92ComponentParams) -> Dual2<N> {
            let rsh = rs.sqrt();
            let q0 = -2.0 * p.a * (1.0 + p.alpha1 * rs);
            let q1 = 2.0
                * p.a
                * rsh
                * (p.beta1 + rsh * (p.beta2 + rsh * (p.beta3 + p.beta4 * rs.powf(p.pp - 0.5))));
            q0 * (1.0 / q1).ln_1p()
        }

        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let c0 = 1.0 / self.params.fz20;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        v2rho2[i] = 0.0;
                        continue;
                    }
                    let rv = Dual2::<1>::var(r, 0);
                    let rs_d = Dual2::constant(RS_FACTOR) / rv.cbrt();
                    let e = rv * g_pw92_d2(rs_d, &self.params.para);
                    v2rho2[i] = e.hes[0][0];
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        v2rho2[3 * i] = 0.0;
                        v2rho2[3 * i + 1] = 0.0;
                        v2rho2[3 * i + 2] = 0.0;
                        continue;
                    }
                    let rav = Dual2::<2>::var(ra, 0);
                    let rbv = Dual2::<2>::var(rb, 1);
                    let rv = rav + rbv;
                    let rs_d = Dual2::constant(RS_FACTOR) / rv.cbrt();
                    let zeta = (rav - rbv) / rv;

                    let ec0 = g_pw92_d2(rs_d, &self.params.para);
                    let ec1 = g_pw92_d2(rs_d, &self.params.ferro);
                    let ac = -g_pw92_d2(rs_d, &self.params.alpha);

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
                    let fz = (opz + omz - 2.0) / fz_denom;
                    let z4 = zeta.powi(4);
                    let ec = ec0 + ac * c0 * fz * (1.0 - z4) + (ec1 - ec0) * fz * z4;
                    let e = rv * ec;

                    v2rho2[3 * i] = e.hes[0][0];
                    v2rho2[3 * i + 1] = e.hes[0][1];
                    v2rho2[3 * i + 2] = e.hes[1][1];
                }
            }
        }
    }
}
