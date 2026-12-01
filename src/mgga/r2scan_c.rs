//! Regularized-Restored SCAN meta-GGA correlation functional (XC_MGGA_C_R2SCAN, ID = 498)
//!
//! References:
//! - J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)

use std::f64::consts::PI;

use crate::autodiff::DualVec;
use crate::constants::{BETA_PBE, GAMMA_PBE, K_FACTOR_C, MIN_DENSITY};
use crate::lda::pw92::{Pw92ComponentParams, PARAMS_PW_MOD};
use crate::mgga::{
    eval_mgga_c_dualvec, f_zeta_dv, f_zeta_k_dv, mphi_dv, opz_pow_dv, pw92_mod_dv, rs_3d_dv,
};
use crate::traits::{Functional, MggaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static R2SCAN_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 498,
    codename: "XC_MGGA_C_R2SCAN",
    name: "r2SCAN (regularized restored SCAN correlation)",
    family: Family::Mgga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &[
        "J. W. Furness, A. D. Kaplan, J. Ning, J. P. Perdew, and J. Sun, J. Phys. Chem. Lett. 11, 8208 (2020)",
    ],
    doi: &["10.1021/acs.jpclett.0c02405"],
};

/// Polynomial coefficients for rSCAN/r2SCAN correlation switching function $f_c(\alpha)$ on $[0, 2.5]$,
/// ordered from $\alpha^7$ down to $\alpha^0$ (matching LibXC `rscan_fc`).
const RSCAN_FC: [f64; 8] = [
    -0.051848879792,
    0.516884468372,
    -1.915710236206,
    3.061560252175,
    -1.535685604549,
    -0.4352,
    -0.64,
    1.0,
];

const C1C: f64 = 0.64;
const C2C: f64 = 1.5;
const DC: f64 = 0.7;
const DP2: f64 = 0.361;
const SCAN_B1C: f64 = 0.0285764;
const SCAN_B2C: f64 = 0.0889;
const SCAN_B3C: f64 = 0.125541;
const SCAN_CHI_INF: f64 = 0.12802585262625815;
const SCAN_G_CNST: f64 = 2.363;

#[derive(Debug, Clone)]
pub struct R2scanCorrelation {
    spin: Spin,
    eta: f64,
}

impl R2scanCorrelation {
    pub fn new(spin: Spin) -> Self {
        Self { spin, eta: 0.001 }
    }

    pub fn with_eta(spin: Spin, eta: f64) -> Self {
        Self { spin, eta }
    }

    #[inline(always)]
    fn f_alpha<const N: usize>(a: DualVec<N>) -> DualVec<N> {
        if a.val <= 0.0 {
            (-C1C * a / (1.0 - a)).exp()
        } else if a.val <= 2.5 {
            let mut res = DualVec::constant(RSCAN_FC[0]);
            for &coeff in &RSCAN_FC[1..] {
                res = res * a + coeff;
            }
            res
        } else {
            -DC * (C2C / (1.0 - a)).exp()
        }
    }

    /// Analytical derivative $\partial G(r_s; p) / \partial r_s$ as `DualVec<N>`.
    #[inline(always)]
    fn dg_pw92_drs<const N: usize>(rs: DualVec<N>, p: &Pw92ComponentParams) -> DualVec<N> {
        let rsh = rs.sqrt();
        let q0 = -2.0 * p.a * (1.0 + p.alpha1 * rs);
        let dq0 = -2.0 * p.a * p.alpha1;
        let q1 = 2.0 * p.a * rsh * (p.beta1 + rsh * (p.beta2 + rsh * (p.beta3 + p.beta4 * rsh)));
        let dq1 = p.a
            * (p.beta1 / rsh + 2.0 * p.beta2 + 3.0 * p.beta3 * rsh + 4.0 * p.beta4 * rs);
        dq0 * (1.0 / q1).ln_1p() - q0 * dq1 / (q1 * (q1 + 1.0))
    }

    /// Analytical derivative $\partial \varepsilon_c^{\text{PW92-mod}}(r_s, \zeta) / \partial r_s$.
    #[inline(always)]
    fn dpw92_drs<const N: usize>(rs: DualVec<N>, z: DualVec<N>) -> DualVec<N> {
        let de0 = Self::dg_pw92_drs(rs, &PARAMS_PW_MOD.para);
        let de1 = Self::dg_pw92_drs(rs, &PARAMS_PW_MOD.ferro);
        let dac = -Self::dg_pw92_drs(rs, &PARAMS_PW_MOD.alpha);
        let fz = f_zeta_dv(z);
        let fpp0 = 4.0 / (9.0 * (2.0_f64.cbrt() - 1.0));
        let z4 = z.powi(4);
        de0 + dac * (fz / fpp0) * (1.0 - z4) + (de1 - de0) * fz * z4
    }

    #[inline(always)]
    fn eval_eps<const N: usize>(
        &self,
        rtot: DualVec<N>,
        z: DualVec<N>,
        stot: DualVec<N>,
        ttot: DualVec<N>,
    ) -> DualVec<N> {
        let rs = rs_3d_dv(rtot);
        let phi = mphi_dv(z);
        let phi3 = phi * phi * phi;
        let ds = f_zeta_k_dv(z);

        let r43 = rtot.powf(4.0 / 3.0);
        let r53 = rtot * rtot.powf(2.0 / 3.0);
        let xt2 = stot / (r43 * r43);

        // s^2 = |grad n|^2 / (4 * (3*pi^2)^(2/3) * n^(8/3))
        let s2 = xt2 / (4.0 * (3.0 * PI * PI).powf(2.0 / 3.0));
        // t^2 = |grad n|^2 / (4 * phi^2 * k_s^2 * n^2) with k_s^2 = 4 * k_F / pi
        let kf = (3.0 * PI * PI * rtot).cbrt();
        let ks2 = (4.0 / PI) * kf;
        let t2 = stot / (4.0 * phi * phi * ks2 * rtot * rtot);

        // Regularized iso-orbital indicator alpha_bar (Eq. S6 / mgga_alpha_total_reg_p)
        // t_total(z, ts0, ts1) = ttot / (rtot^(5/3)) * 2^(2/3)
        // tau_unif = 0.3 * (3*pi^2)^(2/3) * rtot^(5/3) * ds = K_FACTOR_C / 2^(2/3) * rtot^(5/3) * ds
        let cf_unpol = K_FACTOR_C / 2.0_f64.powf(2.0 / 3.0);
        let tau_w_red = xt2 * 0.125;
        let ttot_red = ttot / r53;
        let alpha = (ttot_red - tau_w_red) / (cf_unpol * ds + self.eta * tau_w_red);

        // LSDA0 and its rs derivative
        let rsh = rs.sqrt();
        let denom0 = 1.0 + SCAN_B2C * rsh + SCAN_B3C * rs;
        let eclda0 = -SCAN_B1C / denom0;
        let declda0_drs = SCAN_B1C * (0.5 * SCAN_B2C / rsh + SCAN_B3C) / (denom0 * denom0);

        let one_minus_z12 = 1.0 - z.powi(12);
        let gc = (1.0 - SCAN_G_CNST * (2.0_f64.cbrt() - 1.0) * f_zeta_dv(z)) * one_minus_z12;

        let elsda0 = eclda0 * gc;
        let delsda0 = declda0_drs * gc;

        // LSDA1 (PW92-mod) and its rs derivative
        let elsda1 = pw92_mod_dv(rs, z);
        let delsda1 = Self::dpw92_drs(rs, z);

        // ec0 (same as SCAN)
        let one_minus_g_inf = -(-0.25 * (4.0 * SCAN_CHI_INF * s2).ln_1p()).expm1();
        let h0 = SCAN_B1C * ((-eclda0 / SCAN_B1C).expm1() * one_minus_g_inf).ln_1p();
        let ec0 = (eclda0 + h0) * gc;

        // ec1 (r2SCAN gradient correction)
        let mbeta = BETA_PBE * (1.0 + 0.1 * rs) / (1.0 + 0.1778 * rs);
        let pbe_e = (-elsda1 / (GAMMA_PBE * phi3)).expm1();

        let mut dfc2 = 0.0;
        for i in 1..=7 {
            dfc2 += (i as f64) * RSCAN_FC[7 - i];
        }

        let dp2_4 = DP2.powi(4);
        let dy = (dfc2 / (27.0 * GAMMA_PBE * ds * phi3 * pbe_e))
            * (20.0 * rs * (delsda0 - delsda1) - 45.0 * self.eta * (elsda0 - elsda1))
            * s2
            * (-s2 * s2 / dp2_4).exp();

        let y = mbeta * t2 / (GAMMA_PBE * pbe_e);
        let one_minus_g = -(-0.25 * (4.0 * (y - dy)).ln_1p()).expm1();
        let fh = GAMMA_PBE * phi3 * (pbe_e * one_minus_g).ln_1p();
        let ec1 = elsda1 + fh;

        let fc = Self::f_alpha(alpha);
        ec1 + fc * (ec0 - ec1)
    }
}

impl Functional for R2scanCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        &R2SCAN_C_INFO
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl MggaFunctional for R2scanCorrelation {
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
            |r, s, t| r * self.eval_eps(r, DualVec::constant(0.0), s, t),
            |ra, rb, saa, sab, sbb, ta, tb| {
                let rtot = ra + rb;
                if rtot.val <= MIN_DENSITY {
                    return DualVec::constant(0.0);
                }
                let z = (ra - rb) / rtot;
                let stot = (saa + 2.0 * sab + sbb).max_val(0.0);
                let ttot = ta + tb;
                // Avoid unused import warning for opz_pow_dv if not directly called
                let _ = opz_pow_dv::<7>;
                rtot * self.eval_eps(rtot, z, stot, ttot)
            },
        );
    }
}
