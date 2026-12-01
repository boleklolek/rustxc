//! Deorbitalized SCAN correlation (XC_MGGA_C_SCANL, ID = 702)
//!
//! SCAN correlation whose iso-orbital indicator is taken from the PC07
//! kinetic-energy functional (Laplacian-level) instead of the orbital tau.
//! Follows `maple/mgga_exc/mgga_c_scanl.mpl` of LibXC 7.1.2:
//!
//!   alpha = [ sum_s sigma_ss/(8 rho_s) - sigma/(8 rho) + K sum_s a_s rho_s^{5/3} ]
//!           / ( K sum_s rho_s^{5/3} ),   a_s = pc07_alpha(p_s, q_s)
//!
//! References:
//! - D. Mejia-Rodriguez and S. B. Trickey, Phys. Rev. A 96, 052512 (2017)
//! - D. Mejia-Rodriguez and S. B. Trickey, Phys. Rev. B 98, 115161 (2018)

use crate::autodiff::DualVec;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{K_FACTOR_C, MIN_DENSITY, X2S_SPIN_SQ};
use crate::lda::pw92::PARAMS_PW_MOD;
use crate::mgga::common::{g_pw92_dv, pw92_mod_dv, rs_3d_dv};
use crate::mgga::scan::ScanCorrelation;
use crate::traits::{Functional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// PC07 iso-orbital indicator `alpha(p, q)` (cancellation-free form of LibXC),
/// where `p = X2S_SPIN^2 * sigma_s / rho_s^(8/3)` and `q = X2S_SPIN^2 * lapl_s / rho_s^(5/3)`.
#[inline(always)]
pub(crate) fn pc07_alpha_dv<const N: usize>(
    p: DualVec<N>,
    q: DualVec<N>,
    a: f64,
    b: f64,
) -> DualVec<N> {
    let delta = q * q * (8.0 / 81.0) - p * q * (1.0 / 9.0) + p * p * (8.0 / 243.0);
    let fw = p * (5.0 / 3.0);
    let ge4 = p * (5.0 / 27.0) + q * (20.0 / 9.0) + delta + 1.0;
    let one_fw = fw + 1.0;
    let s = (delta * delta / (one_fw * one_fw) + 1.0).sqrt();
    let bb = q * (20.0 / 9.0) - p * (40.0 / 27.0) + 1.0;

    let num = delta * delta * (fw * 2.0 + 1.0) / (one_fw * one_fw)
        + delta * bb * 2.0
        + bb * bb
        + fw * (delta + bb) * 2.0;
    let z = num / (s * (ge4 + fw * s));

    let zlo = a / 40.0;
    let zhi = 39.0 * a / 40.0;
    let fab = if z.val <= zlo {
        DualVec::constant(0.0)
    } else if z.val >= zhi {
        DualVec::constant(1.0)
    } else {
        let e_hi = (DualVec::constant(-a) / (DualVec::constant(a) - z)).exp();
        let e_lo = (DualVec::constant(-a) / z).exp();
        (DualVec::constant(-a * b) / z).exp() * (e_hi + 1.0).powf(b) / (e_lo + e_hi).powf(b)
    };
    z * fab
}

#[derive(Debug, Clone)]
pub struct ScanlCorrelation {
    spin: Spin,
    pc07_a: f64,
    pc07_b: f64,
    scan: ScanCorrelation,
}

impl ScanlCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            pc07_a: 1.784720,
            pc07_b: 0.258304,
            scan: ScanCorrelation::new(spin),
        }
    }
}

impl Functional for ScanlCorrelation {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(ids::XC_MGGA_C_SCANL).expect("XC_MGGA_C_SCANL info exists")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for ScanlCorrelation {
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
        _tau: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
        mut vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    ) {
        if let Some(vt) = vtau {
            vt[..np * self.spin.channels()].fill(0.0);
        }

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut v) = vrho { v[i] = 0.0; }
                        if let Some(ref mut v) = vsigma { v[i] = 0.0; }
                        if let Some(ref mut v) = vlapl { v[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i].max(0.0);
                    let l = lapl.map_or(0.0, |v| v[i]);

                    let rv = DualVec::<3>::var(r, 0);
                    let sv = DualVec::<3>::var(s, 1);
                    let lv = DualVec::<3>::var(l, 2);

                    let rs_chan = rv * 0.5;
                    let r43 = rs_chan.powf(4.0 / 3.0);
                    let r53 = rs_chan * rs_chan.powf(2.0 / 3.0);
                    let p = (sv * 0.25) / (r43 * r43) * X2S_SPIN_SQ;
                    let q = (lv * 0.5) / r53 * X2S_SPIN_SQ;
                    let alpha = pc07_alpha_dv(p, q, self.pc07_a, self.pc07_b);

                    let ec_pw = g_pw92_dv(rs_3d_dv(rv), &PARAMS_PW_MOD.para);
                    let eps = self.scan.eval_point_alpha_dv(
                        rv,
                        DualVec::constant(0.0),
                        sv,
                        ec_pw,
                        alpha,
                    );
                    let e = rv * eps;

                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut v) = vrho { v[i] = e.der[0]; }
                    if let Some(ref mut v) = vsigma { v[i] = e.der[1]; }
                    if let Some(ref mut v) = vlapl { v[i] = e.der[2]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rt = ra + rb;
                    if rt <= MIN_DENSITY {
                        if let Some(ref mut z) = zk { z[i] = 0.0; }
                        if let Some(ref mut v) = vrho {
                            v[2 * i] = 0.0;
                            v[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut v) = vsigma {
                            v[3 * i] = 0.0;
                            v[3 * i + 1] = 0.0;
                            v[3 * i + 2] = 0.0;
                        }
                        if let Some(ref mut v) = vlapl {
                            v[2 * i] = 0.0;
                            v[2 * i + 1] = 0.0;
                        }
                        continue;
                    }
                    let saa = sigma[3 * i].max(0.0);
                    let sab = sigma[3 * i + 1];
                    let sbb = sigma[3 * i + 2].max(0.0);
                    let (la, lb) = lapl.map_or((0.0, 0.0), |v| (v[2 * i], v[2 * i + 1]));

                    let rav = DualVec::<7>::var(ra, 0);
                    let rbv = DualVec::<7>::var(rb, 1);
                    let saav = DualVec::<7>::var(saa, 2);
                    let sabv = DualVec::<7>::var(sab, 3);
                    let sbbv = DualVec::<7>::var(sbb, 4);
                    let lav = DualVec::<7>::var(la, 5);
                    let lbv = DualVec::<7>::var(lb, 6);

                    let rtot = rav + rbv;
                    let zeta = (rav - rbv) / rtot;
                    let stot = saav + sabv * 2.0 + sbbv;

                    let mut num = -stot / (rtot * 8.0);
                    let mut den = DualVec::constant(0.0);
                    for (r, s, l) in [(rav, saav, lav), (rbv, sbbv, lbv)] {
                        if r.val > MIN_DENSITY {
                            let r43 = r.powf(4.0 / 3.0);
                            let r53 = r * r.powf(2.0 / 3.0);
                            let p = (s / (r43 * r43)) * X2S_SPIN_SQ;
                            let q = (l / r53) * X2S_SPIN_SQ;
                            let a_s = pc07_alpha_dv(p, q, self.pc07_a, self.pc07_b);
                            num = num + s / (r * 8.0) + a_s * r53 * K_FACTOR_C;
                            den += r53 * K_FACTOR_C;
                        }
                    }
                    let alpha = num / den;
                    let ec_pw = pw92_mod_dv(rs_3d_dv(rtot), zeta);
                    let eps = self.scan.eval_point_alpha_dv(rtot, zeta, stot, ec_pw, alpha);
                    let e = rtot * eps;

                    if let Some(ref mut z) = zk { z[i] = eps.val; }
                    if let Some(ref mut v) = vrho {
                        v[2 * i] = e.der[0];
                        v[2 * i + 1] = e.der[1];
                    }
                    if let Some(ref mut v) = vsigma {
                        v[3 * i] = e.der[2];
                        v[3 * i + 1] = e.der[3];
                        v[3 * i + 2] = e.der[4];
                    }
                    if let Some(ref mut v) = vlapl {
                        v[2 * i] = e.der[5];
                        v[2 * i + 1] = e.der[6];
                    }
                }
            }
        }
    }
}
