//! Becke 88 GGA exchange functional (XC_GGA_X_B88, ID = 106)
//!
//! References:
//! - A. D. Becke, Phys. Rev. A 38, 3098 (1988)

use crate::autodiff::Dual2;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{
    CX_SLATER, FOUR_THIRDS, MIN_DENSITY, MIN_GRADIENT, ONE_THIRD, TWO_CBRT, X_FACTOR_C,
};
use crate::traits::{Functional, GgaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static B88_INFO: FunctionalInfo = FunctionalInfo {
    id: 106,
    codename: "XC_GGA_X_B88",
    name: "Becke 88 exchange",
    family: Family::Gga,
    kind: Kind::Exchange,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["A. D. Becke, Phys. Rev. A 38, 3098 (1988)"],
    doi: &["10.1103/PhysRevA.38.3098"],
};

#[derive(Debug, Clone)]
pub struct Becke88Exchange {
    id: i32,
    spin: Spin,
    beta: f64,
    gamma: f64,
}

impl Becke88Exchange {
    /// Standard Becke 88 functional ($\beta = 0.0042, \gamma = 6.0$)
    pub fn new(spin: Spin) -> Self {
        Self { id: ids::XC_GGA_X_B88, spin, beta: 0.0042, gamma: 6.0 }
    }

    pub fn with_beta(spin: Spin, beta: f64) -> Self {
        Self { id: ids::XC_GGA_X_B88, spin, beta, gamma: 6.0 }
    }

    pub fn with_id_params(id: i32, spin: Spin, beta: f64, gamma: f64) -> Self {
        Self { id, spin, beta, gamma }
    }

    /// Evaluates energy density and derivatives for a single spin channel:
    /// Returns `(e_x, vrho, vsigma)` where $e_x = \rho \epsilon_x$.
    #[inline(always)]
    fn eval_spin_channel(&self, rho: f64, sigma: f64) -> (f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0);
        }

        let rho_1_3 = rho.powf(ONE_THIRD);
        let rho_4_3 = rho * rho_1_3;

        // LDA part for single spin channel (factor 2^(1/3) * Cx):
        // e_lda = -Cx * 2^(1/3) * rho^(4/3)
        let cx_spin = CX_SLATER * TWO_CBRT;
        let e_lda = -cx_spin * rho_4_3;
        let vrho_lda = -FOUR_THIRDS * cx_spin * rho_1_3;

        if sigma <= MIN_GRADIENT {
            return (e_lda, vrho_lda, 0.0);
        }

        let s = sigma.sqrt();
        let x = s / rho_4_3;
        let asinh_x = x.asinh();

        // D(x) = 1 + gamma * beta * x * asinh(x)
        let d = 1.0 + self.gamma * self.beta * x * asinh_x;
        let d_sq = d * d;

        // D'(x) = gamma * beta * [ asinh(x) + x / sqrt(1 + x^2) ]
        let d_prime = self.gamma * self.beta * (asinh_x + x / (1.0 + x * x).sqrt());

        // g(x) = x^2 / D(x)
        let g = (x * x) / d;

        // g'(x) = (2*x*D - x^2 * D') / D^2
        let g_prime = (2.0 * x * d - x * x * d_prime) / d_sq;

        // Delta e = -beta * rho^(4/3) * g(x)
        let delta_e = -self.beta * rho_4_3 * g;
        let e_tot = e_lda + delta_e;

        // vsigma = d(Delta e)/d(sigma) = -beta / (2 * rho^(4/3)) * (g'(x) / x)
        let g_prime_over_x = (2.0 * d - x * d_prime) / d_sq;
        let vsigma = -self.beta / (2.0 * rho_4_3) * g_prime_over_x;

        // vrho = d(Delta e)/d(rho) = -4/3 * beta * rho^(1/3) * [ g(x) - x * g'(x) ]
        let delta_vrho = -FOUR_THIRDS * self.beta * rho_1_3 * (g - x * g_prime);
        let vrho = vrho_lda + delta_vrho;

        (e_tot, vrho, vsigma)
    }
}

impl Functional for Becke88Exchange {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).unwrap_or(&B88_INFO)
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for Becke88Exchange {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        let (e_spin, _, _) = self.eval_spin_channel(0.5 * r, 0.25 * sigma[i]);
                        zk[i] = 2.0 * e_spin / r;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let (ea, _, _) = self.eval_spin_channel(ra, sigma[3 * i]);
                        let (eb, _, _) = self.eval_spin_channel(rb, sigma[3 * i + 2]);
                        zk[i] = (ea + eb) / rtot;
                    } else {
                        zk[i] = 0.0;
                    }
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
        mut vsigma: Option<&mut [f64]>,
    ) {
        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r > MIN_DENSITY {
                        let (e_spin, vr_spin, vs_spin) = self.eval_spin_channel(0.5 * r, 0.25 * sigma[i]);

                        if let Some(ref mut z) = zk {
                            z[i] = 2.0 * e_spin / r;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[i] = vr_spin;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[i] = 0.5 * vs_spin;
                        }
                    } else {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[i] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[i] = 0.0;
                        }
                    }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    let rtot = ra + rb;

                    if rtot > MIN_DENSITY {
                        let (ea, vra, vsa) = self.eval_spin_channel(ra, sigma[3 * i]);
                        let (eb, vrb, vsb) = self.eval_spin_channel(rb, sigma[3 * i + 2]);

                        if let Some(ref mut z) = zk {
                            z[i] = (ea + eb) / rtot;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = vra;
                            vr[2 * i + 1] = vrb;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = vsa;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = vsb;
                        }
                    } else {
                        if let Some(ref mut z) = zk {
                            z[i] = 0.0;
                        }
                        if let Some(ref mut vr) = vrho {
                            vr[2 * i] = 0.0;
                            vr[2 * i + 1] = 0.0;
                        }
                        if let Some(ref mut vs) = vsigma {
                            vs[3 * i] = 0.0;
                            vs[3 * i + 1] = 0.0;
                            vs[3 * i + 2] = 0.0;
                        }
                    }
                }
            }
        }
    }

    fn eval_fxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        mut v2rho2: Option<&mut [f64]>,
        mut v2rhosigma: Option<&mut [f64]>,
        mut v2sigma2: Option<&mut [f64]>,
    ) {
        let eval_chan = |r_s: f64, s_s: f64| -> Dual2<2> {
            if r_s <= MIN_DENSITY {
                return Dual2::constant(0.0);
            }
            let r = Dual2::<2>::var(r_s, 0);
            let s = Dual2::<2>::var(s_s.max(0.0), 1);
            let r43 = r.powf(4.0 / 3.0);
            let e_lda = -X_FACTOR_C * r43;
            if s_s <= MIN_GRADIENT {
                return e_lda;
            }
            let x = s.sqrt() / r43;
            let d = 1.0 + (self.gamma * self.beta) * x * x.asinh();
            let g = (x * x) / d;
            e_lda - self.beta * r43 * g
        };

        match self.spin {
            Spin::Unpolarized => {
                for i in 0..np {
                    let r = rho[i];
                    if r <= MIN_DENSITY {
                        if let Some(ref mut v) = v2rho2 { v[i] = 0.0; }
                        if let Some(ref mut v) = v2rhosigma { v[i] = 0.0; }
                        if let Some(ref mut v) = v2sigma2 { v[i] = 0.0; }
                        continue;
                    }
                    let e = eval_chan(0.5 * r, 0.25 * sigma[i]);
                    if let Some(ref mut v) = v2rho2 { v[i] = 0.5 * e.hes[0][0]; }
                    if let Some(ref mut v) = v2rhosigma { v[i] = 0.25 * e.hes[0][1]; }
                    if let Some(ref mut v) = v2sigma2 { v[i] = 0.125 * e.hes[1][1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i];
                    let rb = rho[2 * i + 1];
                    if ra + rb <= MIN_DENSITY {
                        if let Some(ref mut v) = v2rho2 { v[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(ref mut v) = v2rhosigma { v[6 * i..6 * i + 6].fill(0.0); }
                        if let Some(ref mut v) = v2sigma2 { v[6 * i..6 * i + 6].fill(0.0); }
                        continue;
                    }
                    let ea = eval_chan(ra, sigma[3 * i]);
                    let eb = eval_chan(rb, sigma[3 * i + 2]);
                    if let Some(ref mut v) = v2rho2 {
                        v[3 * i] = ea.hes[0][0];
                        v[3 * i + 1] = 0.0;
                        v[3 * i + 2] = eb.hes[0][0];
                    }
                    if let Some(ref mut v) = v2rhosigma {
                        v[6 * i] = ea.hes[0][1];
                        v[6 * i + 1] = 0.0;
                        v[6 * i + 2] = 0.0;
                        v[6 * i + 3] = 0.0;
                        v[6 * i + 4] = 0.0;
                        v[6 * i + 5] = eb.hes[0][1];
                    }
                    if let Some(ref mut v) = v2sigma2 {
                        v[6 * i] = ea.hes[1][1];
                        v[6 * i + 1] = 0.0;
                        v[6 * i + 2] = 0.0;
                        v[6 * i + 3] = 0.0;
                        v[6 * i + 4] = 0.0;
                        v[6 * i + 5] = eb.hes[1][1];
                    }
                }
            }
        }
    }
}
