//! Deorbitalized SCAN correlation (XC_MGGA_C_SCANL, ID = 702)
//!
//! SCAN correlation whose iso-orbital indicator is taken from the PC07
//! kinetic-energy functional (Laplacian-level) instead of the orbital tau.
//! Follows `maple/mgga_exc/mgga_c_scanl.mpl` of LibXC 7.1.2:
//!
//!   alpha = [ sum_s sigma_ss/(8 rho_s) - sigma/(8 rho) + K sum_s a_s rho_s^{5/3} ]
//!           / ( K sum_s rho_s^{5/3} ),   a_s = pc07_alpha(x_s, u_s)
//!
//! References:
//! - D. Mejia-Rodriguez and S. B. Trickey, Phys. Rev. A 96, 052512 (2017)
//! - D. Mejia-Rodriguez and S. B. Trickey, Phys. Rev. B 98, 115161 (2018)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::MIN_DENSITY;
use crate::lda::Pw92Correlation;
use crate::mgga::scan::ScanCorrelation;
use crate::traits::{Functional, LdaFunctional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// PC07 iso-orbital indicator `alpha(x, u)` (cancellation-free form of LibXC).
///
/// `x = |grad rho_s| / rho_s^{4/3}`, `u = lapl_s / rho_s^{5/3}`.
#[inline(always)]
pub fn pc07_alpha_dual(x: Dual, u: Dual, a: f64, b: f64) -> Dual {
    let x2s = 1.0 / (2.0 * (6.0 * PI * PI).powf(1.0 / 3.0));
    let p = x * x * (x2s * x2s);
    let q = u * (x2s * x2s);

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
        Dual::constant(0.0)
    } else if z.val >= zhi {
        Dual::constant(1.0)
    } else {
        let e_hi = (Dual::constant(-a) / (Dual::constant(a) - z)).exp();
        let e_lo = (Dual::constant(-a) / z).exp();
        (Dual::constant(-a * b) / z).exp() * (e_hi + 1.0).powf(b) / (e_lo + e_hi).powf(b)
    };
    z * fab
}

#[derive(Debug, Clone)]
pub struct ScanlCorrelation {
    spin: Spin,
    pc07_a: f64,
    pc07_b: f64,
    scan: ScanCorrelation,
    pw92: Pw92Correlation,
}

impl ScanlCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self {
            spin,
            pc07_a: 1.784720,
            pc07_b: 0.258304,
            scan: ScanCorrelation::new(spin),
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    /// Energy per particle from spin-resolved inputs (all as dual numbers).
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn eps_dual(
        &self,
        ra: Dual,
        rb: Dual,
        saa: Dual,
        sab: Dual,
        sbb: Dual,
        la: Dual,
        lb: Dual,
        ec_pw: Dual,
    ) -> Dual {
        let rtot = ra + rb;
        if rtot.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }
        let zeta = (ra - rb) / rtot;
        let stot = saa + sab * 2.0 + sbb;
        let k = 0.3 * (6.0 * PI * PI).powf(2.0 / 3.0);

        let mut num = -stot / (rtot * 8.0);
        let mut den = Dual::constant(0.0);
        for (r, s, l) in [(ra, saa, la), (rb, sbb, lb)] {
            if r.val > MIN_DENSITY {
                let r53 = r.powf(5.0 / 3.0);
                let x = s.sqrt() / r.powf(4.0 / 3.0);
                let u = l / r53;
                let a_s = pc07_alpha_dual(x, u, self.pc07_a, self.pc07_b);
                num = num + s / (r * 8.0) + a_s * r53 * k;
                den = den + r53 * k;
            }
        }
        let alpha = num / den;
        self.scan.eval_point_alpha_dual(rtot, zeta, stot, ec_pw, alpha)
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
        mut vtau: Option<&mut [f64]>,
    ) {
        const CHUNK: usize = 256;
        let nch = self.spin.channels();
        let mut ec_lda = [0.0; CHUNK];
        let mut vlda = [0.0; 2 * CHUNK];
        let need_v = vrho.is_some() || vsigma.is_some() || vlapl.is_some();

        let mut offset = 0;
        while offset < np {
            let len = (np - offset).min(CHUNK);
            let r_chunk = &rho[offset * nch..(offset + len) * nch];
            self.pw92.eval_exc_vxc(
                len,
                r_chunk,
                Some(&mut ec_lda[..len]),
                Some(&mut vlda[..len * nch]),
            );

            for i in 0..len {
                let gi = offset + i;
                if let Some(vt) = vtau.as_deref_mut() {
                    for s in 0..nch {
                        vt[nch * gi + s] = 0.0;
                    }
                }
                match self.spin {
                    Spin::Unpolarized => {
                        let r = rho[gi];
                        let s = sigma[gi];
                        let l = lapl.map_or(0.0, |v| v[gi]);
                        if r <= MIN_DENSITY {
                            if let Some(z) = zk.as_deref_mut() { z[gi] = 0.0; }
                            if let Some(v) = vrho.as_deref_mut() { v[gi] = 0.0; }
                            if let Some(v) = vsigma.as_deref_mut() { v[gi] = 0.0; }
                            if let Some(v) = vlapl.as_deref_mut() { v[gi] = 0.0; }
                            continue;
                        }
                        let elda = ec_lda[i];
                        let ev = |dr: f64, ds: f64, dl: f64| {
                            let de_lda = dr * (vlda[i] - elda) / r;
                            self.eps_dual(
                                Dual::new(0.5 * r, 0.5 * dr),
                                Dual::new(0.5 * r, 0.5 * dr),
                                Dual::new(0.25 * s, 0.25 * ds),
                                Dual::new(0.25 * s, 0.25 * ds),
                                Dual::new(0.25 * s, 0.25 * ds),
                                Dual::new(0.5 * l, 0.5 * dl),
                                Dual::new(0.5 * l, 0.5 * dl),
                                Dual::new(elda, de_lda),
                            )
                        };
                        let e0 = ev(0.0, 0.0, 0.0).val;
                        if let Some(z) = zk.as_deref_mut() { z[gi] = e0; }
                        if need_v {
                            if let Some(v) = vrho.as_deref_mut() { v[gi] = e0 + r * ev(1.0, 0.0, 0.0).der; }
                            if let Some(v) = vsigma.as_deref_mut() { v[gi] = r * ev(0.0, 1.0, 0.0).der; }
                            if let Some(v) = vlapl.as_deref_mut() { v[gi] = r * ev(0.0, 0.0, 1.0).der; }
                        }
                    }
                    Spin::Polarized => {
                        let (ra, rb) = (rho[2 * gi], rho[2 * gi + 1]);
                        let (saa, sab, sbb) = (sigma[3 * gi], sigma[3 * gi + 1], sigma[3 * gi + 2]);
                        let (la, lb) = lapl.map_or((0.0, 0.0), |v| (v[2 * gi], v[2 * gi + 1]));
                        let rt = ra + rb;
                        if rt <= MIN_DENSITY {
                            if let Some(z) = zk.as_deref_mut() { z[gi] = 0.0; }
                            if let Some(v) = vrho.as_deref_mut() { v[2 * gi] = 0.0; v[2 * gi + 1] = 0.0; }
                            if let Some(v) = vsigma.as_deref_mut() { v[3 * gi..3 * gi + 3].fill(0.0); }
                            if let Some(v) = vlapl.as_deref_mut() { v[2 * gi] = 0.0; v[2 * gi + 1] = 0.0; }
                            continue;
                        }
                        let elda = ec_lda[i];
                        let base = [ra, rb, saa, sab, sbb, la, lb];
                        let ev = |k: Option<usize>| {
                            let d = |j: usize| Dual::new(base[j], if Some(j) == k { 1.0 } else { 0.0 });
                            let de_lda = match k {
                                Some(0) => (vlda[2 * i] - elda) / rt,
                                Some(1) => (vlda[2 * i + 1] - elda) / rt,
                                _ => 0.0,
                            };
                            self.eps_dual(d(0), d(1), d(2), d(3), d(4), d(5), d(6), Dual::new(elda, de_lda))
                        };
                        let e0 = ev(None).val;
                        if let Some(z) = zk.as_deref_mut() { z[gi] = e0; }
                        if need_v {
                            if let Some(v) = vrho.as_deref_mut() {
                                v[2 * gi] = e0 + rt * ev(Some(0)).der;
                                v[2 * gi + 1] = e0 + rt * ev(Some(1)).der;
                            }
                            if let Some(v) = vsigma.as_deref_mut() {
                                for j in 0..3 { v[3 * gi + j] = rt * ev(Some(2 + j)).der; }
                            }
                            if let Some(v) = vlapl.as_deref_mut() {
                                v[2 * gi] = rt * ev(Some(5)).der;
                                v[2 * gi + 1] = rt * ev(Some(6)).der;
                            }
                        }
                    }
                }
            }
            offset += len;
        }
    }
}
