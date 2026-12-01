//! Becke 95 meta-GGA correlation functional (XC_MGGA_C_BC95, ID = 240)
//!
//! References:
//! - A. D. Becke, J. Chem. Phys. 104, 1040 (1996)

use crate::autodiff::DualVec;
use crate::constants::{K_FACTOR_C, MIN_DENSITY};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::{eval_mgga_c_dualvec, g_pw92_dv, pw92_mod_dv, rs_3d_dv};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static BC95_INFO: FunctionalInfo = FunctionalInfo {
    id: 240,
    codename: "XC_MGGA_C_BC95",
    name: "Becke correlation 95",
    family: Family::Mgga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["A. D. Becke, J. Chem. Phys. 104, 1040 (1996)"],
    doi: &["10.1063/1.470829"],
};

#[derive(Debug, Clone)]
pub struct Bc95Correlation {
    spin: Spin,
    css: f64,
    copp: f64,
}

impl Bc95Correlation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            css: 0.038,
            copp: 0.0031,
        }
    }

    pub fn with_params(spin: Spin, css: f64, copp: f64) -> Self {
        Self { spin, css, copp }
    }

    #[inline(always)]
    fn g_par<const N: usize>(&self, xs2: DualVec<N>, ts: DualVec<N>) -> DualVec<N> {
        let denom = 1.0 + self.css * xs2;
        (ts - xs2 * 0.125) / (K_FACTOR_C * denom * denom)
    }

    #[inline(always)]
    fn eval_unpol(&self, r: DualVec<3>, s: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
        let rs_tot = rs_3d_dv(r);
        let eps_unpol = g_pw92_dv(rs_tot, &PARAMS_PW_MOD.para);
        let rs_s = rs_tot * 2.0_f64.cbrt();
        let eps_pol = g_pw92_dv(rs_s, &PARAMS_PW_MOD.ferro);

        let na = 0.5 * r;
        let gaa = 0.25 * s;
        let ta = 0.5 * t;

        let na43 = na.powf(4.0 / 3.0);
        let na53 = na * na.powf(2.0 / 3.0);
        let xs2 = gaa / (na43 * na43);
        let ts = ta / na53;

        let g_par = self.g_par(xs2, ts);
        let g_perp = 1.0 / (1.0 + self.copp * (2.0 * xs2));

        let eps_ab = eps_unpol - eps_pol;
        r * (eps_pol * g_par + eps_ab * g_perp)
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn eval_pol(
        &self,
        ra: DualVec<7>,
        rb: DualVec<7>,
        saa: DualVec<7>,
        _sab: DualVec<7>,
        sbb: DualVec<7>,
        ta: DualVec<7>,
        tb: DualVec<7>,
    ) -> DualVec<7> {
        let rtot = ra + rb;
        let z = (ra - rb) / rtot;
        let rs_tot = rs_3d_dv(rtot);
        let e_tot_pw = pw92_mod_dv(rs_tot, z);

        let (eps_aa, g_par_a, xa2) = if ra.val > MIN_DENSITY {
            let rsa = rs_3d_dv(ra);
            let e_pol_a = g_pw92_dv(rsa, &PARAMS_PW_MOD.ferro);
            let ra43 = ra.powf(4.0 / 3.0);
            let ra53 = ra * ra.powf(2.0 / 3.0);
            let xs2 = saa / (ra43 * ra43);
            let ts = ta / ra53;
            ((ra / rtot) * e_pol_a, self.g_par(xs2, ts), xs2)
        } else {
            (
                DualVec::constant(0.0),
                DualVec::constant(0.0),
                DualVec::constant(0.0),
            )
        };

        let (eps_bb, g_par_b, xb2) = if rb.val > MIN_DENSITY {
            let rsb = rs_3d_dv(rb);
            let e_pol_b = g_pw92_dv(rsb, &PARAMS_PW_MOD.ferro);
            let rb43 = rb.powf(4.0 / 3.0);
            let rb53 = rb * rb.powf(2.0 / 3.0);
            let xs2 = sbb / (rb43 * rb43);
            let ts = tb / rb53;
            ((rb / rtot) * e_pol_b, self.g_par(xs2, ts), xs2)
        } else {
            (
                DualVec::constant(0.0),
                DualVec::constant(0.0),
                DualVec::constant(0.0),
            )
        };

        let eps_ab = e_tot_pw - eps_aa - eps_bb;
        let g_perp = 1.0 / (1.0 + self.copp * (xa2 + xb2));

        rtot * (eps_aa * g_par_a + eps_bb * g_par_b + eps_ab * g_perp)
    }
}

impl Functional for Bc95Correlation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &BC95_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for Bc95Correlation {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        self.eval_exc_vxc(np, rho, sigma, None, tau, Some(zk), None, None, None, None);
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
        _vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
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
            |r, s, t| self.eval_unpol(r, s, t),
            |ra, rb, saa, sab, sbb, ta, tb| self.eval_pol(ra, rb, saa, sab, sbb, ta, tb),
        );
    }
}
