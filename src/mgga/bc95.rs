//! Becke 95 meta-GGA correlation functional (XC_MGGA_C_BC95, ID = 240)
//!
//! References:
//! - A. D. Becke, J. Chem. Phys. 104, 1040 (1996)

use crate::constants::MIN_DENSITY;
use crate::lda::pw92::{g_pw92, PARAMS_PW_MOD};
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
    ck: f64,
}

impl Bc95Correlation {
    pub fn new(spin: Spin) -> Self {
        let ck = 0.3 * (6.0 * std::f64::consts::PI.powi(2)).powf(2.0 / 3.0);
        Self {
            spin,
            css: 0.038,
            copp: 0.0031,
            ck,
        }
    }

    pub fn with_params(spin: Spin, css: f64, copp: f64) -> Self {
        let ck = 0.3 * (6.0 * std::f64::consts::PI.powi(2)).powf(2.0 / 3.0);
        Self {
            spin,
            css,
            copp,
            ck,
        }
    }

    #[inline(always)]
    fn rs(rho: f64) -> f64 {
        (3.0 / (4.0 * std::f64::consts::PI * rho)).cbrt()
    }

    #[inline(always)]
    fn pw92_full(rs: f64, z: f64) -> f64 {
        let e0 = g_pw92(rs, &PARAMS_PW_MOD.para);
        let e1 = g_pw92(rs, &PARAMS_PW_MOD.ferro);
        let ac = -g_pw92(rs, &PARAMS_PW_MOD.alpha);

        let opz = (1.0 + z).max(0.0);
        let omz = (1.0 - z).max(0.0);
        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let fz = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
        let fpp0 = 4.0 / (9.0 * (2.0_f64.powf(1.0 / 3.0) - 1.0));
        let fz_over_fpp = fz / fpp0;
        let z4 = z.powi(4);

        e0 - ac * fz_over_fpp * (1.0 - z4) + (e1 - e0) * fz * z4
    }

    #[inline(always)]
    fn eval_point_unpol(&self, rho: f64, sigma: f64, tau: f64) -> f64 {
        if rho <= MIN_DENSITY {
            return 0.0;
        }

        let rs_val = Self::rs(rho);
        let eps_unpol = g_pw92(rs_val, &PARAMS_PW_MOD.para);
        let rs_s = rs_val * 2.0_f64.powf(1.0 / 3.0);
        let eps_pol = g_pw92(rs_s, &PARAMS_PW_MOD.ferro);

        let eps_aa = 0.5 * eps_pol;
        let eps_bb = 0.5 * eps_pol;
        let eps_ab = eps_unpol - eps_pol;

        let na = 0.5 * rho;
        let gaa = 0.25 * sigma;
        let ta = 0.5 * tau;

        let xs = gaa.sqrt() / na.powf(4.0 / 3.0);
        let ts = ta / na.powf(5.0 / 3.0);

        let g_par = (ts - xs * xs / 8.0) / (self.ck * (1.0 + self.css * xs * xs).powi(2));
        let g_perp = 1.0 / (1.0 + self.copp * (2.0 * xs * xs));

        eps_aa * g_par + eps_bb * g_par + eps_ab * g_perp
    }

    #[inline(always)]
    fn eval_point_pol(
        &self,
        ra: f64,
        rb: f64,
        sa: f64,
        sb: f64,
        ta: f64,
        tb: f64,
    ) -> f64 {
        let rtot = ra + rb;
        if rtot <= MIN_DENSITY {
            return 0.0;
        }

        let zeta = ((ra - rb) / rtot).clamp(-1.0, 1.0);
        let rs_tot = Self::rs(rtot);
        let e_tot_pw = Self::pw92_full(rs_tot, zeta);

        let (eps_aa, g_par_a) = if ra > MIN_DENSITY {
            let rsa = Self::rs(ra);
            let e_pol_a = g_pw92(rsa, &PARAMS_PW_MOD.ferro);
            let xa = sa.sqrt() / ra.powf(4.0 / 3.0);
            let ta_red = ta / ra.powf(5.0 / 3.0);
            let gp = (ta_red - xa * xa / 8.0) / (self.ck * (1.0 + self.css * xa * xa).powi(2));
            ((ra / rtot) * e_pol_a, gp)
        } else {
            (0.0, 0.0)
        };

        let (eps_bb, g_par_b) = if rb > MIN_DENSITY {
            let rsb = Self::rs(rb);
            let e_pol_b = g_pw92(rsb, &PARAMS_PW_MOD.ferro);
            let xb = sb.sqrt() / rb.powf(4.0 / 3.0);
            let tb_red = tb / rb.powf(5.0 / 3.0);
            let gp = (tb_red - xb * xb / 8.0) / (self.ck * (1.0 + self.css * xb * xb).powi(2));
            ((rb / rtot) * e_pol_b, gp)
        } else {
            (0.0, 0.0)
        };

        let eps_ab = e_tot_pw - eps_aa - eps_bb;

        let xa = if ra > MIN_DENSITY { sa.sqrt() / ra.powf(4.0 / 3.0) } else { 0.0 };
        let xb = if rb > MIN_DENSITY { sb.sqrt() / rb.powf(4.0 / 3.0) } else { 0.0 };
        let g_perp = 1.0 / (1.0 + self.copp * (xa * xa + xb * xb));

        eps_aa * g_par_a + eps_bb * g_par_b + eps_ab * g_perp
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
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    zk[i] = self.eval_point_unpol(rho[i], sigma[i], tau[i]);
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];
                    zk[i] = self.eval_point_pol(ra, rb, sa, sb, ta, tb);
                }
            }
        }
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
        _vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(ref mut z) = zk {
            self.eval_exc(np, rho, sigma, lapl, tau, z);
        }

        let h = 1.0e-7;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut vr) = vrho { vr[i] = 0.0; }
                        if let Some(ref mut vs) = vsigma { vs[i] = 0.0; }
                        if let Some(ref mut vt) = vtau { vt[i] = 0.0; }
                        continue;
                    }
                    let s = sigma[i];
                    let t = tau[i];

                    if let Some(ref mut vr) = vrho {
                        let fp = (r + h) * self.eval_point_unpol(r + h, s, t);
                        let fm = (r - h) * self.eval_point_unpol(r - h, s, t);
                        vr[i] = (fp - fm) / (2.0 * h);
                    }
                    if let Some(ref mut vs) = vsigma {
                        let hs = (s * h).max(1e-10);
                        let fp = r * self.eval_point_unpol(r, s + hs, t);
                        let fm = r * self.eval_point_unpol(r, (s - hs).max(0.0), t);
                        vs[i] = (fp - fm) / (2.0 * hs);
                    }
                    if let Some(ref mut vt) = vtau {
                        let ht = (t * h).max(1e-10);
                        let fp = r * self.eval_point_unpol(r, s, t + ht);
                        let fm = r * self.eval_point_unpol(r, s, (t - ht).max(0.0));
                        vt[i] = (fp - fm) / (2.0 * ht);
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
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
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let ta = tau[2 * i];
                    let tb = tau[2 * i + 1];

                    if let Some(ref mut vr) = vrho {
                        let fpa = (rtot + h) * self.eval_point_pol(ra + h, rb, sa, sb, ta, tb);
                        let fma = (rtot - h) * self.eval_point_pol((ra - h).max(0.0), rb, sa, sb, ta, tb);
                        vr[2 * i] = (fpa - fma) / (2.0 * h);

                        let fpb = (rtot + h) * self.eval_point_pol(ra, rb + h, sa, sb, ta, tb);
                        let fmb = (rtot - h) * self.eval_point_pol(ra, (rb - h).max(0.0), sa, sb, ta, tb);
                        vr[2 * i + 1] = (fpb - fmb) / (2.0 * h);
                    }
                    if let Some(ref mut vs) = vsigma {
                        let hsa = (sa * h).max(1e-10);
                        let fpa = rtot * self.eval_point_pol(ra, rb, sa + hsa, sb, ta, tb);
                        let fma = rtot * self.eval_point_pol(ra, rb, (sa - hsa).max(0.0), sb, ta, tb);
                        vs[3 * i] = (fpa - fma) / (2.0 * hsa);
                        vs[3 * i + 1] = 0.0;

                        let hsb = (sb * h).max(1e-10);
                        let fpb = rtot * self.eval_point_pol(ra, rb, sa, sb + hsb, ta, tb);
                        let fmb = rtot * self.eval_point_pol(ra, rb, sa, (sb - hsb).max(0.0), ta, tb);
                        vs[3 * i + 2] = (fpb - fmb) / (2.0 * hsb);
                    }
                    if let Some(ref mut vt) = vtau {
                        let hta = (ta * h).max(1e-10);
                        let fpa = rtot * self.eval_point_pol(ra, rb, sa, sb, ta + hta, tb);
                        let fma = rtot * self.eval_point_pol(ra, rb, sa, sb, (ta - hta).max(0.0), tb);
                        vt[2 * i] = (fpa - fma) / (2.0 * hta);

                        let htb = (tb * h).max(1e-10);
                        let fpb = rtot * self.eval_point_pol(ra, rb, sa, sb, ta, tb + htb);
                        let fmb = rtot * self.eval_point_pol(ra, rb, sa, sb, ta, (tb - htb).max(0.0));
                        vt[2 * i + 1] = (fpb - fmb) / (2.0 * htb);
                    }
                }
            }
        }
    }
}
