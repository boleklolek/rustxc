//! Krieger, Chen, Iafrate, and Savin meta-GGA correlation functional (XC_MGGA_C_KCIS, ID = 562)
//!
//! References:
//! - J. B. Krieger, J. Chen, G. J. Iafrate, and A. Savin,
//!   Electron Correlations and Materials Properties, ed. by A. Gonis et al. (Plenum, NY, 1999) p. 463.
//! - S. Kurth, J. P. Perdew, and P. Blaha, Int. J. Quantum Chem. 75, 889 (1999).

use crate::autodiff::DualVec;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::MIN_DENSITY;
use crate::lda::pw92::PARAMS_PW;
use crate::mgga::common::{eval_mgga_c_dualvec, f_zeta_dv, g_pw92_dv, rs_3d_dv};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[inline(always)]
fn calc_kcis_eps_dv<const N: usize>(
    rs: DualVec<N>,
    x2: DualVec<N>,
) -> (DualVec<N>, DualVec<N>) {
    let par0_1 = 0.04953;
    let par0_2 = 1.07924;
    let par0_3 = 0.07928;
    let b3 = -2.504e-2;
    let b4 = 7.026e-3;
    let b5 = -1.268e-3;
    let b6 = 1.136e-4;
    let b7 = -3.841e-6;
    let par0_10 = 0.06483 * ((9.0 * std::f64::consts::PI) / 4.0).powf(2.0 / 3.0);

    let rs_sqrt = rs.sqrt();
    let rs2 = rs * rs;
    let rs3 = rs2 * rs;
    let eps_1 = (rs * rs_sqrt) * par0_1 / (rs_sqrt * (rs * par0_1 + rs_sqrt * par0_3 + par0_2) + 1.0);
    let eps_2 = rs3 * (b3 + rs * (b4 + rs * (b5 + rs * (b6 + rs * b7))));
    let inv_rs2 = DualVec::constant(1.0) / rs2;
    let gap_c = inv_rs2 * par0_10;

    let fpw0 = g_pw92_dv(rs, &PARAMS_PW.para);
    let denom = (gap_c * eps_1 - fpw0 * fpw0) * 2.0;
    let c2 = (fpw0 * eps_1 * 2.0 - gap_c * eps_2) / denom;
    let c3 = -(eps_1 * eps_1 * 2.0 - fpw0 * eps_2) / denom;
    let c1 = -gap_c * c3;

    let n_tot_23 = inv_rs2 * (3.0 / (4.0 * std::f64::consts::PI)).powf(2.0 / 3.0);
    let g = x2 * n_tot_23 * 0.125;

    let kt2 = x2 * (2.0_f64.powf(4.0 / 3.0) / 64.0) / rs;
    let beta = 0.066725;

    let fpw0_abs = if fpw0.val < 0.0 { -fpw0 } else { fpw0 };
    let gga0 = fpw0 / ((kt2 / fpw0_abs).ln_1p() * beta + 1.0);
    let eps0 = (c1 * g + gga0) / (c3 * (g * g) + c2 * g + 1.0);

    let fpw1 = g_pw92_dv(rs, &PARAMS_PW.ferro);
    let fpw1_abs = if fpw1.val < 0.0 { -fpw1 } else { fpw1 };
    let gga1 = fpw1 / ((kt2 * 2.0_f64.powf(-1.0 / 3.0) / fpw1_abs).ln_1p() * beta + 1.0);
    let eps1 = (c1 * g * 0.7 + gga1) / (c3 * (g * g) * 2.59 + c2 * g * 1.5 + 1.0);

    (eps0, eps1)
}

#[inline(always)]
fn eval_energy_unpol_dv(r: DualVec<3>, s: DualVec<3>, t: DualVec<3>) -> DualVec<3> {
    let rs = rs_3d_dv(r);
    let r43 = r.powf(4.0 / 3.0);
    let xt2 = s / (r43 * r43);
    let (eps0, _) = calc_kcis_eps_dv(rs, xt2);

    let cbrt2 = 2.0_f64.cbrt();
    let rsa = rs * cbrt2;
    let xsa2 = xt2 * (cbrt2 * cbrt2);
    let (_, eps1_a) = calc_kcis_eps_dv(rsa, xsa2);

    let tau_w_ratio = if t.val <= 1e-15 {
        DualVec::constant(0.0)
    } else {
        s / (r * t * 8.0)
    };
    r * (eps0 - tau_w_ratio * eps1_a)
}

#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn eval_energy_pol_dv(
    ra: DualVec<7>,
    rb: DualVec<7>,
    sa: DualVec<7>,
    sab: DualVec<7>,
    sb: DualVec<7>,
    ta: DualVec<7>,
    tb: DualVec<7>,
) -> DualVec<7> {
    let r_tot = ra + rb;
    let z = (ra - rb) / r_tot;
    let s_tot = sa + sab * 2.0 + sb;
    let rs = rs_3d_dv(r_tot);
    let r43 = r_tot.powf(4.0 / 3.0);
    let xt2 = s_tot / (r43 * r43);

    let (eps0, eps1) = calc_kcis_eps_dv(rs, xt2);
    let fz = if z.val.abs() >= 1.0 - 1e-12 {
        DualVec::constant(1.0)
    } else {
        f_zeta_dv(z)
    };
    let gap_f = eps0 + fz * (eps1 - eps0);

    let corr_a = if ra.val > MIN_DENSITY && ta.val > 1e-15 {
        let rsa = rs_3d_dv(ra);
        let ra43 = ra.powf(4.0 / 3.0);
        let xa2 = sa / (ra43 * ra43);
        let (_, eps1_a) = calc_kcis_eps_dv(rsa, xa2);
        let tau_w_a = sa / (ra * ta * 8.0);
        ra * tau_w_a * eps1_a
    } else {
        DualVec::constant(0.0)
    };

    let corr_b = if rb.val > MIN_DENSITY && tb.val > 1e-15 {
        let rsb = rs_3d_dv(rb);
        let rb43 = rb.powf(4.0 / 3.0);
        let xb2 = sb / (rb43 * rb43);
        let (_, eps1_b) = calc_kcis_eps_dv(rsb, xb2);
        let tau_w_b = sb / (rb * tb * 8.0);
        rb * tau_w_b * eps1_b
    } else {
        DualVec::constant(0.0)
    };

    r_tot * gap_f - corr_a - corr_b
}

#[derive(Debug, Clone)]
pub struct KcisCorrelation {
    spin: Spin,
}

impl KcisCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }
}

impl Functional for KcisCorrelation {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(562).expect("XC_MGGA_C_KCIS (562) must exist in catalog")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for KcisCorrelation {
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
            vl[..np * self.spin.channels()].fill(0.0);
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
            eval_energy_unpol_dv,
            eval_energy_pol_dv,
        );
    }
}
