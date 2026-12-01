//! Colle-Salvetti meta-GGA correlation functional (XC_MGGA_C_CS, ID = 72)
//!
//! Reference:
//! - R. Colle and O. Salvetti, Theor. Chim. Acta 37, 329 (1975)
//! - C. Lee, W. Yang, and R. G. Parr, Phys. Rev. B 37, 785 (1988)

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

const CS_A: f64 = -0.04918;
const CS_B: f64 = 0.132;
const CS_C: f64 = 0.2533;
const CS_D: f64 = 0.349;

#[derive(Debug, Clone)]
pub struct CsCorrelation {
    spin: Spin,
}

impl CsCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eval_pol_dual(
        ra: Dual,
        rb: Dual,
        saa: Dual,
        sab: Dual,
        sbb: Dual,
        la: Dual,
        lb: Dual,
        ta: Dual,
        tb: Dual,
    ) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let rr = rtot.powf(-1.0 / 3.0);
        let omz2 = (ra * rb * 4.0) / (rtot * rtot);
        let stot = saa + sab * 2.0 + sbb;
        let ltot = la + lb;
        let r83 = rtot.powf(8.0 / 3.0);
        let r53 = rtot.powf(5.0 / 3.0);

        // cs_thf(z, u0, t0) = ((1+z)/2)^(8/3) * (t0 - u0/8) = (ra/rtot) * (ta - la/8) / rtot^(5/3)
        let thf_a = (ra / rtot) * (ta - la * 0.125) / r53;
        let thf_b = (rb / rtot) * (tb - lb * 0.125) / r53;
        // t_vw = (xt^2 - u_total) / 8 = (stot/r83 - ltot/r53) / 8
        let t_vw = (stot / r83 - ltot / r53) * 0.125;

        let inner = (thf_a + thf_b - t_vw) * (-rr * CS_C).exp() * (2.0 * CS_B) + 1.0;
        omz2 * CS_A / (rr * CS_D + 1.0) * inner
    }
}

impl Functional for CsCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_C_CS).expect("XC_MGGA_C_CS info exists")
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for CsCorrelation {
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
        lapl: Option<&[f64]>,
        tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        let need_v = vrho.is_some() || vsigma.is_some() || vlapl.is_some() || vtau.is_some();
        for i in 0..np {
            match self.spin {
                Spin::Unpolarized => {
                    let r = rho[i];
                    let t = tau[i];
                    let l = lapl.map_or(0.0, |v| v[i]);
                    if r <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = 0.0; }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[i] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i].min(8.0 * r * t);
                    let ev = |dr: f64, ds: f64, dl: f64, dt: f64| {
                        let rs = Dual::new(0.5 * r, 0.5 * dr);
                        let ss = Dual::new(0.25 * s, 0.25 * ds);
                        let ls = Dual::new(0.5 * l, 0.5 * dl);
                        let ts = Dual::new(0.5 * t, 0.5 * dt);
                        Self::eval_pol_dual(rs, rs, ss, ss, ss, ls, ls, ts, ts)
                    };
                    let e0 = ev(0.0, 0.0, 0.0, 0.0).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if need_v {
                        if let Some(vr) = vrho.as_deref_mut() { vr[i] = e0 + r * ev(1.0, 0.0, 0.0, 0.0).der; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[i] = r * ev(0.0, 1.0, 0.0, 0.0).der; }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[i] = r * ev(0.0, 0.0, 1.0, 0.0).der; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[i] = r * ev(0.0, 0.0, 0.0, 1.0).der; }
                    }
                }
                Spin::Polarized => {
                    let (ra, rb) = (rho[2 * i], rho[2 * i + 1]);
                    let (la, lb) = lapl.map_or((0.0, 0.0), |v| (v[2 * i], v[2 * i + 1]));
                    let (ta, tb) = (tau[2 * i], tau[2 * i + 1]);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(z) = zk.as_deref_mut() { z[i] = 0.0; }
                        if let Some(vr) = vrho.as_deref_mut() { vr[2 * i] = 0.0; vr[2 * i + 1] = 0.0; }
                        if let Some(vs) = vsigma.as_deref_mut() { vs[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(vl) = vlapl.as_deref_mut() { vl[2 * i] = 0.0; vl[2 * i + 1] = 0.0; }
                        if let Some(vt) = vtau.as_deref_mut() { vt[2 * i] = 0.0; vt[2 * i + 1] = 0.0; }
                        continue;
                    }
                    let saa = sigma[3 * i].min(8.0 * ra * ta);
                    let sbb = sigma[3 * i + 2].min(8.0 * rb * tb);
                    let s_ave = 0.5 * (saa + sbb);
                    let sab = sigma[3 * i + 1].clamp(-s_ave, s_ave);
                    let base = [ra, rb, saa, sab, sbb, la, lb, ta, tb];
                    let ev = |k: Option<usize>| {
                        let d = |j: usize| Dual::new(base[j], if Some(j) == k { 1.0 } else { 0.0 });
                        Self::eval_pol_dual(d(0), d(1), d(2), d(3), d(4), d(5), d(6), d(7), d(8))
                    };
                    let e0 = ev(None).val;
                    if let Some(z) = zk.as_deref_mut() { z[i] = e0; }
                    if need_v {
                        if let Some(vr) = vrho.as_deref_mut() {
                            vr[2 * i] = e0 + rtot * ev(Some(0)).der;
                            vr[2 * i + 1] = e0 + rtot * ev(Some(1)).der;
                        }
                        if let Some(vs) = vsigma.as_deref_mut() {
                            vs[3 * i] = rtot * ev(Some(2)).der;
                            vs[3 * i + 1] = rtot * ev(Some(3)).der;
                            vs[3 * i + 2] = rtot * ev(Some(4)).der;
                        }
                        if let Some(vl) = vlapl.as_deref_mut() {
                            vl[2 * i] = rtot * ev(Some(5)).der;
                            vl[2 * i + 1] = rtot * ev(Some(6)).der;
                        }
                        if let Some(vt) = vtau.as_deref_mut() {
                            vt[2 * i] = rtot * ev(Some(7)).der;
                            vt[2 * i + 1] = rtot * ev(Some(8)).der;
                        }
                    }
                }
            }
        }
    }
}
