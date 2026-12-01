//! Tao, Perdew, Staroverov & Scuseria (TPSS) and revised TPSS meta-GGA correlation
//! (`XC_MGGA_C_TPSS`, ID = 231; `XC_MGGA_C_REVTPSS`, ID = 241)
//!
//! References:
//! - J. Tao, J. P. Perdew, V. N. Staroverov, and G. E. Scuseria, Phys. Rev. Lett. 91, 146401 (2003)
//! - J. P. Perdew, A. Ruzsinszky, G. I. Csonka, L. A. Constantin, and J. Sun, Phys. Rev. Lett. 103, 026403 (2009)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::common::{eval_mgga_c_dualvec, g_pw92_dv, mphi_dv, pw92_mod_dv, rs_3d_dv};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const PBE_GAMMA: f64 = (1.0 - std::f64::consts::LN_2) / (PI * PI);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TpssCorrelationVariant {
    Tpss,
    RevTpss,
}

impl TpssCorrelationVariant {
    pub fn id(self) -> i32 {
        match self {
            TpssCorrelationVariant::Tpss => ids::XC_MGGA_C_TPSS,
            TpssCorrelationVariant::RevTpss => ids::XC_MGGA_C_REVTPSS,
        }
    }

    pub fn c0_coeffs(self) -> [f64; 4] {
        match self {
            TpssCorrelationVariant::Tpss => [0.53, 0.87, 0.50, 2.26],
            TpssCorrelationVariant::RevTpss => [0.59, 0.9269, 0.6225, 2.1540],
        }
    }
}

#[derive(Debug, Clone)]
pub struct TpssCorrelation {
    spin: Spin,
    variant: TpssCorrelationVariant,
    beta: f64,
    d: f64,
    c0_c: [f64; 4],
}

#[inline(always)]
fn gga_c_dv<const N: usize>(
    rho: DualVec<N>,
    zeta: DualVec<N>,
    sigma: DualVec<N>,
    ferro_only: bool,
    is_revtpss: bool,
    beta_a: f64,
) -> DualVec<N> {
    if rho.val <= MIN_DENSITY {
        return DualVec::constant(0.0);
    }
    let rs = rs_3d_dv(rho);
    let ec_lda = if ferro_only {
        g_pw92_dv(rs, &PARAMS_PW_MOD.ferro)
    } else if zeta.val == 0.0 && zeta.der.iter().all(|&d| d == 0.0) {
        g_pw92_dv(rs, &PARAMS_PW_MOD.para)
    } else {
        pw92_mod_dv(rs, zeta)
    };

    let phi = if ferro_only {
        DualVec::constant(0.5 * 2.0_f64.powf(2.0 / 3.0))
    } else if zeta.val == 0.0 && zeta.der.iter().all(|&d| d == 0.0) {
        DualVec::constant(1.0)
    } else {
        mphi_dv(zeta)
    };
    let phi3 = phi * phi * phi;

    let beta = if is_revtpss {
        beta_a * (1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs)
    } else {
        DualVec::constant(beta_a)
    };

    let kf = (rho * (3.0 * PI * PI)).cbrt();
    let ks = (kf * (4.0 / PI)).sqrt();
    let t2 = sigma / (2.0 * phi * ks * rho).powi(2);

    let a_denom = (-ec_lda / (phi3 * PBE_GAMMA)).expm1() * PBE_GAMMA;
    let a = beta / a_denom;
    let at2 = a * t2;
    let f1 = t2 * (1.0 + at2);
    let f2 = (beta / PBE_GAMMA) * f1 / (1.0 + a * f1);
    ec_lda + phi3 * PBE_GAMMA * f2.ln_1p()
}

impl TpssCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssCorrelationVariant::Tpss)
    }

    pub fn new_with_variant(spin: Spin, variant: TpssCorrelationVariant) -> Self {
        Self {
            spin,
            variant,
            beta: 0.06672455060314922,
            d: 2.8,
            c0_c: variant.c0_coeffs(),
        }
    }

    pub fn with_params(spin: Spin, beta: f64, d: f64, c0_c: [f64; 4]) -> Self {
        Self {
            spin,
            variant: TpssCorrelationVariant::Tpss,
            beta,
            d,
            c0_c,
        }
    }

    pub fn new_revtpss(spin: Spin) -> Self {
        Self::new_with_variant(spin, TpssCorrelationVariant::RevTpss)
    }

    #[inline(always)]
    fn is_revtpss(&self) -> bool {
        self.variant == TpssCorrelationVariant::RevTpss
    }

    #[inline(always)]
    fn eval_unpol_dv(&self, rho: DualVec<3>, sigma: DualVec<3>, tau: DualVec<3>) -> DualVec<3> {
        let is_rev = self.is_revtpss();
        let ec_gga = gga_c_dv(rho, DualVec::constant(0.0), sigma, false, is_rev, self.beta);
        if tau.val <= MIN_DENSITY {
            return rho * ec_gga;
        }
        let ec_ferro = gga_c_dv(
            0.5 * rho,
            DualVec::constant(1.0),
            0.25 * sigma,
            true,
            is_rev,
            self.beta,
        );
        let ratio = sigma / (8.0 * rho * tau);
        let aux = if ratio.val >= 1.0 {
            DualVec::constant(1.0)
        } else {
            ratio
        };
        let aux2 = aux * aux;
        let aux3 = aux2 * aux;

        let c0 = self.c0_c[0];
        let f_max = if ec_ferro.val > ec_gga.val { ec_ferro } else { ec_gga };
        let f0 = (1.0 + c0 * aux2) * ec_gga - (1.0 + c0) * aux2 * f_max;
        rho * f0 * (1.0 + self.d * f0 * aux3)
    }

    #[inline(always)]
    fn eval_pol_dv(
        &self,
        ra: DualVec<7>,
        rb: DualVec<7>,
        saa: DualVec<7>,
        sab: DualVec<7>,
        sbb: DualVec<7>,
        ta: DualVec<7>,
        tb: DualVec<7>,
    ) -> DualVec<7> {
        let rtot = ra + rb;
        let stot = saa + 2.0 * sab + sbb;
        let ttot = ta + tb;
        let zeta = (ra - rb) / rtot;
        let is_rev = self.is_revtpss();

        let fully_pol = 1.0 - zeta.val.abs() <= 1e-12;
        let ec_tot = gga_c_dv(rtot, zeta, stot, fully_pol, is_rev, self.beta);
        if ttot.val <= MIN_DENSITY {
            return rtot * ec_tot;
        }

        let cc = self.c0_c;
        let c0 = if fully_pol {
            DualVec::constant(cc[0] + cc[1] + cc[2] + cc[3])
        } else {
            let z2 = zeta * zeta;
            let z4 = z2 * z2;
            let z6 = z4 * z2;
            let c00 = cc[0] + cc[1] * z2 + cc[2] * z4 + cc[3] * z6;
            let xi2_num = rb * rb * saa - 2.0 * ra * rb * sab + ra * ra * sbb;
            let xi2_den = rtot.powf(14.0 / 3.0) * (3.0 * PI * PI).powf(2.0 / 3.0);
            let xi2 = xi2_num / xi2_den;
            let opz_m43 = (1.0 + zeta).powf(-4.0 / 3.0);
            let omz_m43 = (1.0 - zeta).powf(-4.0 / 3.0);
            let den = 1.0 + 0.5 * xi2 * (opz_m43 + omz_m43);
            c00 / den.powi(4)
        };

        let ratio = stot / (8.0 * rtot * ttot);
        let aux = if ratio.val >= 1.0 {
            DualVec::constant(1.0)
        } else {
            ratio
        };
        let aux2 = aux * aux;
        let aux3 = aux2 * aux;

        let par_s0 = if ra.val <= MIN_DENSITY {
            ec_tot * (ra / rtot)
        } else {
            let ec_s0 = gga_c_dv(ra, DualVec::constant(1.0), saa, true, is_rev, self.beta);
            let m0 = if ec_s0.val > ec_tot.val { ec_s0 } else { ec_tot };
            m0 * (ra / rtot)
        };
        let par_s1 = if rb.val <= MIN_DENSITY {
            ec_tot * (rb / rtot)
        } else {
            let ec_s1 = gga_c_dv(rb, DualVec::constant(1.0), sbb, true, is_rev, self.beta);
            let m1 = if ec_s1.val > ec_tot.val { ec_s1 } else { ec_tot };
            m1 * (rb / rtot)
        };

        let f0 = (1.0 + c0 * aux2) * ec_tot - (1.0 + c0) * aux2 * (par_s0 + par_s1);
        rtot * f0 * (1.0 + self.d * f0 * aux3)
    }
}

impl Functional for TpssCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.variant.id()).expect("TPSS correlation functional info")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for TpssCorrelation {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, lapl, tau, Some(zk), None, None, None, None);
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        if let Some(vl) = vlapl {
            vl.fill(0.0);
        }
        eval_mgga_c_dualvec(
            self.spin,
            np,
            rho,
            sigma,
            tau,
            zk,
            vrho,
            vsigma,
            vtau,
            |r, s, t| self.eval_unpol_dv(r, s, t),
            |ra, rb, saa, sab, sbb, ta, tb| self.eval_pol_dv(ra, rb, saa, sab, sbb, ta, tb),
        );
    }
}
