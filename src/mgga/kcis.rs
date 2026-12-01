//! Krieger, Chen, Iafrate, and Savin meta-GGA correlation functional (XC_MGGA_C_KCIS, ID = 562)
//!
//! References:
//! - J. B. Krieger, J. Chen, G. J. Iafrate, and A. Savin,
//!   Electron Correlations and Materials Properties, ed. by A. Gonis et al. (Plenum, NY, 1999) p. 463.
//! - S. Kurth, J. P. Perdew, and P. Blaha, Int. J. Quantum Chem. 75, 889 (1999).

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::MIN_DENSITY;
use crate::lda::pw92::{PARAMS_PW, Pw92ComponentParams};
use crate::mgga::{enforce_fhc_pol, enforce_fhc_unpol};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[inline(always)]
fn g_pw92_dual(rs: Dual, p: &Pw92ComponentParams) -> Dual {
    let rs12 = rs.sqrt();
    let rs32 = rs * rs12;
    let rs_pp = rs * rs;
    let q0 = (rs12 * p.beta1 + rs * p.beta2 + rs32 * p.beta3 + rs_pp * p.beta4) * (2.0 * p.a);
    let term = (q0.recip() + 1.0).ln();
    (rs * p.alpha1 + 1.0) * term * (-2.0 * p.a)
}

#[inline(always)]
fn calc_kcis_eps(rs: Dual, x: Dual) -> (Dual, Dual) {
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
    let eps_1 = rs.powf(1.5) * par0_1 / (rs_sqrt * (rs * par0_1 + rs_sqrt * par0_3 + par0_2) + 1.0);
    let eps_2 = rs.powf(3.0) * b3 + rs.powf(4.0) * b4 + rs.powf(5.0) * b5 + rs.powf(6.0) * b6 + rs.powf(7.0) * b7;
    let gap_c = rs.powf(-2.0) * par0_10;

    let fpw0 = g_pw92_dual(rs, &PARAMS_PW.para);
    let denom = (gap_c * eps_1 - fpw0 * fpw0) * 2.0;
    let c2 = (fpw0 * eps_1 * 2.0 - gap_c * eps_2) / denom;
    let c3 = -(eps_1 * eps_1 * 2.0 - fpw0 * eps_2) / denom;
    let c1 = -gap_c * c3;

    let n_tot_23 = (3.0 / (4.0 * std::f64::consts::PI)).powf(2.0 / 3.0) * rs.powf(-2.0);
    let g = (x * x) * n_tot_23 * 0.125;

    let kt = x * (2.0f64.powf(2.0 / 3.0) * 0.125) / rs_sqrt;
    let beta = 0.066725;

    let fpw0_abs = if fpw0.val < 0.0 { -fpw0 } else { fpw0 };
    let gga0 = fpw0 / ((kt * kt / fpw0_abs).ln_1p() * beta + 1.0);
    let eps0 = (c1 * g + gga0) / (c3 * (g * g) + c2 * g + 1.0);

    let fpw1 = g_pw92_dual(rs, &PARAMS_PW.ferro);
    let fpw1_abs = if fpw1.val < 0.0 { -fpw1 } else { fpw1 };
    let gga1 = fpw1 / (((2.0f64.powf(-1.0 / 3.0)) * kt * kt / fpw1_abs).ln_1p() * beta + 1.0);
    let eps1 = (c1 * g * 0.7 + gga1) / (c3 * (g * g) * 2.59 + c2 * g * 1.5 + 1.0);

    (eps0, eps1)
}

#[inline(always)]
fn f_zeta_dual(z: Dual) -> Dual {
    if z.val.abs() >= 1.0 - 1e-12 {
        Dual::constant(1.0)
    } else {
        let opz = (z + 1.0).powf(4.0 / 3.0);
        let omz = (Dual::constant(1.0) - z).powf(4.0 / 3.0);
        let denom = 2.0f64.powf(4.0 / 3.0) - 2.0;
        (opz + omz - 2.0) / denom
    }
}

#[inline(always)]
fn eval_point_unpol(r: Dual, s: Dual, t: Dual) -> Dual {
    let pi = std::f64::consts::PI;
    let rs = (Dual::constant(3.0 / (4.0 * pi)) / r).cbrt();
    let xt = s.sqrt() / r.powf(4.0 / 3.0);
    let (eps0, _) = calc_kcis_eps(rs, xt);

    let cbrt2 = 2.0f64.cbrt();
    let rsa = rs * cbrt2;
    let xsa = xt * cbrt2;
    let (_, eps1_a) = calc_kcis_eps(rsa, xsa);

    let tau_w_ratio = if t.val <= 1e-15 {
        Dual::constant(0.0)
    } else {
        s / (r * t * 8.0)
    };
    eps0 - tau_w_ratio * eps1_a
}

#[inline(always)]
fn eval_point_pol(
    ra: Dual,
    rb: Dual,
    sa: Dual,
    sab: Dual,
    sb: Dual,
    ta: Dual,
    tb: Dual,
) -> Dual {
    let pi = std::f64::consts::PI;
    let r_tot = ra + rb;
    let z = (ra - rb) / r_tot;
    let s_tot = sa + sab * 2.0 + sb;
    let rs = (Dual::constant(3.0 / (4.0 * pi)) / r_tot).cbrt();
    let xt = s_tot.sqrt() / r_tot.powf(4.0 / 3.0);

    let (eps0, eps1) = calc_kcis_eps(rs, xt);
    let gap_f = eps0 + f_zeta_dual(z) * (eps1 - eps0);

    let corr_a = if ra.val > MIN_DENSITY && ta.val > 1e-15 {
        let rsa = (Dual::constant(3.0 / (4.0 * pi)) / ra).cbrt();
        let xa = sa.sqrt() / ra.powf(4.0 / 3.0);
        let (_, eps1_a) = calc_kcis_eps(rsa, xa);
        let tau_w_a = sa / (ra * ta * 8.0);
        (ra / r_tot) * tau_w_a * eps1_a
    } else {
        Dual::constant(0.0)
    };

    let corr_b = if rb.val > MIN_DENSITY && tb.val > 1e-15 {
        let rsb = (Dual::constant(3.0 / (4.0 * pi)) / rb).cbrt();
        let xb = sb.sqrt() / rb.powf(4.0 / 3.0);
        let (_, eps1_b) = calc_kcis_eps(rsb, xb);
        let tau_w_b = sb / (rb * tb * 8.0);
        (rb / r_tot) * tau_w_b * eps1_b
    } else {
        Dual::constant(0.0)
    };

    gap_f - corr_a - corr_b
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
        _lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let t = tau[i];
                    let s = enforce_fhc_unpol(r, sigma[i], t);
                    zk[i] = eval_point_unpol(Dual::constant(r), Dual::constant(s), Dual::constant(t)).val;
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
                    let (sa, sab, sb) = enforce_fhc_pol(
                        ra,
                        rb,
                        sigma[3 * i],
                        sigma[3 * i + 1],
                        sigma[3 * i + 2],
                        ta,
                        tb,
                    );
                    zk[i] = eval_point_pol(
                        Dual::constant(ra),
                        Dual::constant(rb),
                        Dual::constant(sa),
                        Dual::constant(sab),
                        Dual::constant(sb),
                        Dual::constant(ta),
                        Dual::constant(tb),
                    ).val;
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        _lapl: Option<&[f64]>,
        tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        _vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }
                    let t = tau[i];
                    let s = enforce_fhc_unpol(r, sigma[i], t);

                    let r_c = Dual::constant(r);
                    let s_c = Dual::constant(s);
                    let t_c = Dual::constant(t);

                    if let Some(ref mut z) = zk {
                        z[i] = eval_point_unpol(r_c, s_c, t_c).val;
                    }
                    if let Some(ref mut vr) = vrho {
                        let e_r = Dual::var(r) * eval_point_unpol(Dual::var(r), s_c, t_c);
                        vr[i] = e_r.der;
                    }
                    if let Some(ref mut vs) = vsigma {
                        let e_s = r_c * eval_point_unpol(r_c, Dual::var(s), t_c);
                        vs[i] = e_s.der;
                    }
                    if let Some(ref mut vt) = vtau {
                        let e_t = r_c * eval_point_unpol(r_c, s_c, Dual::var(t));
                        vt[i] = e_t.der;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        if let Some(ref mut vt) = vtau {
                            vt[2 * i] = 0.0;
                            vt[2 * i + 1] = 0.0;
                        }
                        continue;
                    }
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
                    let (sa, sab, sb) = enforce_fhc_pol(
                        ra,
                        rb,
                        sigma[3 * i],
                        sigma[3 * i + 1],
                        sigma[3 * i + 2],
                        ta,
                        tb,
                    );

                    let ra_c = Dual::constant(ra);
                    let rb_c = Dual::constant(rb);
                    let sa_c = Dual::constant(sa);
                    let sab_c = Dual::constant(sab);
                    let sb_c = Dual::constant(sb);
                    let ta_c = Dual::constant(ta);
                    let tb_c = Dual::constant(tb);

                    if let Some(ref mut z) = zk {
                        z[i] = eval_point_pol(ra_c, rb_c, sa_c, sab_c, sb_c, ta_c, tb_c).val;
                    }
                    if let Some(ref mut vr) = vrho {
                        let ra_v = Dual::var(ra);
                        let e_ra = (ra_v + rb_c) * eval_point_pol(ra_v, rb_c, sa_c, sab_c, sb_c, ta_c, tb_c);
                        vr[2 * i] = e_ra.der;

                        let rb_v = Dual::var(rb);
                        let e_rb = (ra_c + rb_v) * eval_point_pol(ra_c, rb_v, sa_c, sab_c, sb_c, ta_c, tb_c);
                        vr[2 * i + 1] = e_rb.der;
                    }
                    if let Some(ref mut vs) = vsigma {
                        let sa_v = Dual::var(sa);
                        let e_sa = (ra_c + rb_c) * eval_point_pol(ra_c, rb_c, sa_v, sab_c, sb_c, ta_c, tb_c);
                        vs[3 * i] = e_sa.der;

                        let sab_v = Dual::var(sab);
                        let e_sab = (ra_c + rb_c) * eval_point_pol(ra_c, rb_c, sa_c, sab_v, sb_c, ta_c, tb_c);
                        vs[3 * i + 1] = e_sab.der;

                        let sb_v = Dual::var(sb);
                        let e_sb = (ra_c + rb_c) * eval_point_pol(ra_c, rb_c, sa_c, sab_c, sb_v, ta_c, tb_c);
                        vs[3 * i + 2] = e_sb.der;
                    }
                    if let Some(ref mut vt) = vtau {
                        let ta_v = Dual::var(ta);
                        let e_ta = (ra_c + rb_c) * eval_point_pol(ra_c, rb_c, sa_c, sab_c, sb_c, ta_v, tb_c);
                        vt[2 * i] = e_ta.der;

                        let tb_v = Dual::var(tb);
                        let e_tb = (ra_c + rb_c) * eval_point_pol(ra_c, rb_c, sa_c, sab_c, sb_c, ta_c, tb_v);
                        vt[2 * i + 1] = e_tb.der;
                    }
                }
            }
        }
    }
}
