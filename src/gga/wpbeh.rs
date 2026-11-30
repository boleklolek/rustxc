//! Heyd-Scuseria-Ernzerhof screened PBE exchange (XC_GGA_X_WPBEH, ID = 524)
//!
//! References:
//! - J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 118, 8207 (2003)
//! - J. Heyd, G. E. Scuseria, and M. Ernzerhof, J. Chem. Phys. 124, 219906 (2006)
//! - T. M. Henderson, A. F. Izmaylov, G. Scalmani, and G. E. Scuseria, J. Chem. Phys. 131, 044108 (2009)

use crate::autodiff::Dual;
use crate::catalog_generated::lookup_info_by_id;
use crate::constants::{CX_SLATER, MIN_DENSITY, MIN_GRADIENT};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{FunctionalInfo, Spin};

const WPBEH_A: f64 = 1.0161144;
const WPBEH_B: f64 = -0.37170836;
const WPBEH_C: f64 = -0.077215461;
const WPBEH_D: f64 = 0.57786348;

const WPBEH_HA1: f64 = 0.00979681;
const WPBEH_HA2: f64 = 0.0410834;
const WPBEH_HA3: f64 = 0.187440;
const WPBEH_HA4: f64 = 0.00120824;
const WPBEH_HA5: f64 = 0.0347188;

const EA1: f64 = -1.128223946706117;
const EA2: f64 = 1.452736265762971;
const EA3: f64 = -1.243162299390327;
const EA4: f64 = 0.971824836115601;
const EA5: f64 = -0.568861079687373;
const EA6: f64 = 0.246880514820192;
const EA7: f64 = -0.065032363850763;
const EA8: f64 = 0.008401793031216;

const SMAX: f64 = 8.572844;
const EG_SCUT: f64 = 0.08;

const EG_POLY_COEFFS: [f64; 23] = [
    -0.026284178769821632,
    0.0,
    -0.07117647841514575,
    0.0,
    0.08534541109878073,
    2.1050633419722418e-05,
    -0.16881652772227979,
    4.185983990231183e-05,
    0.3988695300255591,
    -5.72629178129545e-05,
    -1.2032277941410454,
    0.00011232762605935246,
    3.8343010118972525,
    -0.00021487826590421827,
    -12.665820456187898,
    0.0006818944157919669,
    43.20380117765145,
    -0.0022568986510706317,
    -151.10989934499702,
    0.007493813899469288,
    538.9655223652657,
    -0.02559574046413726,
    -1952.8489473872723,
];

#[derive(Debug, Clone)]
pub struct WpbehExchange {
    spin: Spin,
    omega: f64,
    e_param: f64,
    fc1: f64,
    fc2: f64,
}

impl WpbehExchange {
    pub fn new(spin: Spin) -> Self {
        Self::with_omega(spin, 0.0)
    }

    pub fn with_omega(spin: Spin, omega: f64) -> Self {
        let sqrt_pi = std::f64::consts::PI.sqrt();
        let sqrt_a = WPBEH_A.sqrt();
        let d_7_2 = WPBEH_D.powf(3.5);
        let e_param = (12.0 * sqrt_pi * (sqrt_a - 1.0) * d_7_2
            - (6.0 * WPBEH_C * WPBEH_D
                + 4.0 * WPBEH_B * WPBEH_D.powi(2)
                + 8.0 * WPBEH_A * WPBEH_D.powi(3)))
            / 15.0;
        let fc1 = 4.0 * WPBEH_A.powi(2) / (9.0 * WPBEH_C)
            + (WPBEH_B - WPBEH_A * WPBEH_D) / WPBEH_C;
        let fc2 = -4.0 / (3.0 * 36.0 * WPBEH_C);

        Self {
            spin,
            omega,
            e_param,
            fc1,
            fc2,
        }
    }

    pub fn omega(&self) -> f64 {
        self.omega
    }

    pub fn set_omega(&mut self, omega: f64) {
        self.omega = omega;
    }

    #[inline(always)]
    fn h_dual(&self, s: Dual) -> Dual {
        let s2 = s * s;
        let s4 = s2 * s2;
        let s5 = s4 * s;
        let s6 = s4 * s2;
        (s2 * WPBEH_HA1 + s4 * WPBEH_HA2)
            / (s4 * WPBEH_HA3 + s5 * WPBEH_HA4 + s6 * WPBEH_HA5 + 1.0)
    }

    #[inline(always)]
    fn f_dual(&self, s: Dual) -> Dual {
        self.h_dual(s) * self.fc1 + self.fc2
    }

    #[inline(always)]
    fn eg_poly_dual(&self, s: Dual) -> Dual {
        let mut acc = Dual::constant(EG_POLY_COEFFS[22]);
        for &c in EG_POLY_COEFFS[..22].iter().rev() {
            acc = acc * s + c;
        }
        acc
    }

    #[inline(always)]
    fn eg_dual(&self, s: Dual) -> Dual {
        if s.val > EG_SCUT {
            let pi = std::f64::consts::PI;
            let sqrt_pi = pi.sqrt();
            let sqrt_a = WPBEH_A.sqrt();
            let h_val = self.h_dual(s);
            let s2 = s * s;
            let a1 = s2 * h_val + WPBEH_D;
            let a2 = s2 * h_val * (9.0 / (4.0 * WPBEH_A));
            let f_val = self.f_dual(s);

            let ga_num = (s2 * f_val + 1.0) * a1 * (6.0 * WPBEH_C)
                + a1 * a1 * (4.0 * WPBEH_B)
                + a1.powf(3.0) * (8.0 * WPBEH_A)
                + 15.0 * self.e_param;
            let ga = (ga_num * sqrt_pi) / (a1.powf(3.5) * 16.0)
                - a2.sqrt().erfcx() * (0.75 * pi * sqrt_a);
            let gb = (s2 * (15.0 * sqrt_pi)) / (a1.powf(3.5) * 16.0);
            -(ga + 0.75 * pi) / gb
        } else {
            self.eg_poly_dual(s)
        }
    }

    #[inline(always)]
    fn term2345_dual(&self, w: Dual, s: Dual) -> Dual {
        let s2 = s * s;
        let h_val = self.h_dual(s);
        let a1 = s2 * h_val + WPBEH_D;
        let a3 = a1 + w * w;
        let eg = self.eg_dual(s);
        let f_val = self.f_dual(s);

        let t2 = (a1 * a1 * WPBEH_B
            + a1 * WPBEH_C
            + 2.0 * self.e_param
            + a1 * s2 * WPBEH_C * f_val
            + s2 * eg * 2.0)
            / (a1.powf(3.0) * 2.0);

        let a3_2_5 = a3.powf(2.5);
        let t3 = -w * (a3 * a3 * (4.0 * WPBEH_B)
            + a3 * (6.0 * WPBEH_C)
            + 15.0 * self.e_param
            + a3 * s2 * (6.0 * WPBEH_C) * f_val
            + s2 * eg * 15.0)
            / (a1 * a3_2_5 * 8.0);

        let t4 = -w.powf(3.0)
            * (a3 * WPBEH_C
                + 5.0 * self.e_param
                + a3 * s2 * WPBEH_C * f_val
                + s2 * eg * 5.0)
            / (a1 * a1 * a3_2_5 * 2.0);

        let t5 = -w.powf(5.0) * (s2 * eg + self.e_param) / (a1.powf(3.0) * a3_2_5);

        t2 + t3 + t4 + t5
    }

    #[inline(always)]
    fn term1_dual(&self, w: Dual, s: Dual) -> Dual {
        let eb1 = if w.val < 14.0 { 1.455915450052607 } else { 2.0 };
        let s2 = s * s;
        let h_val = self.h_dual(s);
        let raw_a4 = s2 * h_val + w * w * eb1;
        let a4 = if raw_a4.val < 1e-15 { Dual::constant(1e-15) } else { raw_a4 };
        let a5 = a4 * (9.0 / (4.0 * WPBEH_A));
        let a6 = a4 + WPBEH_D;

        if w.val > 14.0 {
            let diff = (a6 - a4) / a4;
            let log_term = diff.ln_1p();
            (-a5.exp_e1() + log_term) * (-0.5 * WPBEH_A)
        } else {
            let sqrt_a = WPBEH_A.sqrt();
            let np1 = -w * (1.5 * EA1 * sqrt_a)
                + w.powf(3.0) * (27.0 * EA3 / (8.0 * sqrt_a))
                - w.powf(5.0) * (243.0 * EA5 / (32.0 * WPBEH_A.powf(1.5)))
                + w.powf(7.0) * (2187.0 * EA7 / (128.0 * WPBEH_A.powf(2.5)));
            let np2 = Dual::constant(-WPBEH_A)
                + w * w * (9.0 * EA2 / 4.0)
                - w.powf(4.0) * (81.0 * EA4 / (16.0 * WPBEH_A))
                + w.powf(6.0) * (729.0 * EA6 / (64.0 * WPBEH_A.powi(2)))
                - w.powf(8.0) * (6561.0 * EA8 / (256.0 * WPBEH_A.powf(3.0)));

            let pi = std::f64::consts::PI;
            let sqrt_pi = pi.sqrt();
            let t1 = (np1 * (pi) * a5.sqrt().erfcx() - np2 * a5.exp_e1()) * 0.5;
            let t10 = ((a4 - a6) / a6).ln_1p() * (0.5 * WPBEH_A);

            let f2 = Dual::constant(0.5 * EA1 * sqrt_pi * WPBEH_A) / a6.sqrt();
            let f3 = Dual::constant(0.5 * EA2 * WPBEH_A) / a6;
            let f4 = (Dual::constant(-9.0 / 8.0) / a4.sqrt()
                + Dual::constant(0.25 * WPBEH_A) / a6.powf(1.5))
                * (EA3 * sqrt_pi);
            let f5 = (Dual::constant(-144.0) / a4 + Dual::constant(64.0 * WPBEH_A) / (a6 * a6))
                * (EA4 / 128.0);
            let f6 = ((a6.powf(2.5) * (a4 * 9.0 - 2.0 * WPBEH_A) * 3.0
                + a4.powf(1.5) * (4.0 * WPBEH_A * WPBEH_A))
                * (3.0 * sqrt_pi * EA5))
                / (a6.powf(2.5) * a4.powf(1.5) * (32.0 * WPBEH_A));
            let f7 = (Dual::constant(32.0 * WPBEH_A) / a6.powf(3.0)
                + (s2 * h_val * (81.0 / WPBEH_A) - 36.0) / (a4 * a4))
                * (EA6 / 32.0);
            let f8 = ((a4.powf(2.5) * (40.0 * WPBEH_A.powf(3.0))
                - a6.powf(3.5)
                    * (a4 * a4 * 27.0 - a4 * (6.0 * WPBEH_A) + 4.0 * WPBEH_A * WPBEH_A)
                    * 9.0)
                * (3.0 * sqrt_pi * EA7))
                / (a6.powf(3.5) * a4.powf(2.5) * (128.0 * WPBEH_A * WPBEH_A));
            let f9 = (a6.powf(4.0) * a4 * (324.0 * EA6 * eb1 * WPBEH_A)
                + (a4.powf(3.0) * (384.0 * WPBEH_A.powf(3.0))
                    + a6.powf(4.0)
                        * (a4 * a4 * -729.0 + a4 * (324.0 * WPBEH_A) - 288.0 * WPBEH_A * WPBEH_A))
                    * EA8)
                / (a6.powf(4.0) * a4.powf(3.0) * (128.0 * WPBEH_A * WPBEH_A));

            let t2t9 = f2 * w
                + f3 * w.powf(2.0)
                + f4 * w.powf(3.0)
                + f5 * w.powf(4.0)
                + f6 * w.powf(5.0)
                + f7 * w.powf(6.0)
                + f8 * w.powf(7.0)
                + f9 * w.powf(8.0);

            t1 + t2t9 + t10
        }
    }

    #[inline(always)]
    fn f_wpbeh0_dual(&self, w: Dual, s: Dual) -> Dual {
        (self.term1_dual(w, s) + self.term2345_dual(w, s)) * (-8.0 / 9.0)
    }

    /// Evaluates exchange energy density $e_{x,\sigma}(\rho_\sigma, \sigma_{\sigma\sigma})$ for a single spin channel
    #[inline(always)]
    fn eval_channel_dual(&self, rho_s: Dual, sigma_s: Dual) -> Dual {
        if rho_s.val <= MIN_DENSITY {
            return Dual::constant(0.0);
        }

        let pi = std::f64::consts::PI;
        let kf = (rho_s * (6.0 * pi * pi)).cbrt();
        let w = if self.omega == 0.0 {
            Dual::constant(0.0)
        } else {
            Dual::constant(self.omega) / kf
        };

        let grad = sigma_s.sqrt();
        let s_raw = grad / (kf * rho_s * 2.0);

        // s_scaling_2:
        let s_sc = if s_raw.val < 1.0 {
            s_raw
        } else if s_raw.val > 15.0 {
            Dual::constant(SMAX)
        } else {
            s_raw - (s_raw - SMAX).exp().ln_1p()
        };

        let s = if s_sc.val < 1e-15 { Dual::constant(1e-15) } else { s_sc };
        let fx = self.f_wpbeh0_dual(w, s);

        // Slater exchange for spin channel: e_s = - C_x * (2 rho_s)^(4/3) / 2 * F_x
        // = - C_x * 2^(1/3) * rho_s^(4/3) * F_x
        let two_cbrt = 2.0_f64.powf(1.0 / 3.0);
        let rho_4_3 = rho_s.powf(4.0 / 3.0);
        rho_4_3 * fx * (-CX_SLATER * two_cbrt)
    }

    #[inline(always)]
    fn eval_spin_channel(&self, rho_s: f64, sigma_s: f64) -> (f64, f64, f64) {
        if rho_s <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let e_val = self
            .eval_channel_dual(Dual::constant(rho_s), Dual::constant(sigma_s))
            .val;
        let de_drho = self
            .eval_channel_dual(Dual::var(rho_s), Dual::constant(sigma_s))
            .der;
        let de_dsigma = if sigma_s <= MIN_GRADIENT {
            0.0
        } else {
            self.eval_channel_dual(Dual::constant(rho_s), Dual::var(sigma_s))
                .der
        };

        (e_val, de_drho, de_dsigma)
    }
}

impl Functional for WpbehExchange {
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(524).expect("XC_GGA_X_WPBEH info must exist")
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for WpbehExchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        zk[i] = 0.0;
                        continue;
                    }
                    let s = sigma[i];
                    let (ea, _, _) = self.eval_spin_channel(0.5 * r, 0.25 * s);
                    zk[i] = (2.0 * ea) / r;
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
                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let (ea, _, _) = self.eval_spin_channel(ra, sa);
                    let (eb, _, _) = self.eval_spin_channel(rb, sb);
                    zk[i] = (ea + eb) / r_tot;
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    ) {
        let mut zk_out = zk;
        let mut vrho_out = vrho;
        let mut vsigma_out = vsigma;

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut z) = zk_out {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho_out {
                            vr[i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma_out {
                            vs[i] = 0.0;
                        }
                        continue;
                    }

                    let s = sigma[i];
                    let (ea, de_drho_a, de_dsigma_a) = self.eval_spin_channel(0.5 * r, 0.25 * s);

                    if let Some(ref mut z) = zk_out {
                        z[i] = (2.0 * ea) / r;
                    }
                    if let Some(ref mut vr) = vrho_out {
                        vr[i] = de_drho_a;
                    }
                    if let Some(ref mut vs) = vsigma_out {
                        vs[i] = 0.5 * de_dsigma_a;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let r_tot = ra + rb;
                    if r_tot <= MIN_DENSITY {
                        if let Some(ref mut z) = zk_out {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho_out {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma_out {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                        continue;
                    }

                    let sa = sigma[3 * i];
                    let sb = sigma[3 * i + 2];
                    let (ea, dea_drho, dea_dsigma) = self.eval_spin_channel(ra, sa);
                    let (eb, deb_drho, deb_dsigma) = self.eval_spin_channel(rb, sb);

                    if let Some(ref mut z) = zk_out {
                        z[i] = (ea + eb) / r_tot;
                    }
                    if let Some(ref mut vr) = vrho_out {
                        vr[2 * i] = dea_drho;
                        vr[2 * i + 1] = deb_drho;
                    }
                    if let Some(ref mut vs) = vsigma_out {
                        vs[3 * i] = dea_dsigma;
                        vs[3 * i + 1] = 0.0;
                        vs[3 * i + 2] = deb_dsigma;
                    }
                }
            }
        }
    }

    fn eval_fxc(
        &self,
        _np: usize,
        _rho: &[f64],
        _sigma: &[f64],
        _v2rho2: Option<&mut [f64]>,
        _v2rhosigma: Option<&mut [f64]>,
        _v2sigma2: Option<&mut [f64]>,
    ) {
    }
}
