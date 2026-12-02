//! Perdew, Burke & Ernzerhof GGA correlation functional (XC_GGA_C_PBE, ID = 130)
//!
//! References:
//! - J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)

use std::f64::consts::PI;

use crate::autodiff::Dual2;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::constants::{MIN_DENSITY, MIN_GRADIENT, RS_FACTOR};
use crate::lda::pw92::{Pw92ComponentParams, PARAMS_PW_MOD};
use crate::lda::Pw92Correlation;
use crate::traits::{Functional, GgaFunctional, LdaFunctional};
use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};

pub static PBE_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 130,
    codename: "XC_GGA_C_PBE",
    name: "Perdew, Burke & Ernzerhof correlation",
    family: Family::Gga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. P. Perdew, K. Burke, and M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996)"],
    doi: &["10.1103/PhysRevLett.77.3865"],
};

pub static PBESOL_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 133,
    codename: "XC_GGA_C_PBE_SOL",
    name: "Perdew et al. 2008 (PBEsol correlation)",
    family: Family::Gga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["J. P. Perdew et al., Phys. Rev. Lett. 100, 136406 (2008)"],
    doi: &["10.1103/PhysRevLett.100.136406"],
};

pub static PBEINT_C_INFO: FunctionalInfo = FunctionalInfo {
    id: 62,
    codename: "XC_GGA_C_PBEINT",
    name: "PBE for hybrid interfaces",
    family: Family::Gga,
    kind: Kind::Correlation,
    flags: DerivativeFlags {
        exc: true,
        vxc: true,
        fxc: false,
        kxc: false,
        lxc: false,
    },
    references: &["E. Fabiano, L. A. Constantin, and F. Della Sala, Phys. Rev. B 82, 113104 (2010)"],
    doi: &["10.1103/PhysRevB.82.113104"],
};

#[derive(Debug, Clone)]
pub struct PbeCorrelation {
    id: i32,
    spin: Spin,
    beta: f64,
    gamma: f64,
    bb: f64,
    tscale: f64,
    pw92: Pw92Correlation,
}

impl PbeCorrelation {
    /// Standard PBE correlation parameters ($\beta = 0.06672455060314922, \gamma = (1-\ln 2)/\pi^2$)
    pub fn new(spin: Spin) -> Self {
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        Self {
            id: ids::XC_GGA_C_PBE,
            spin,
            beta: 0.06672455060314922,
            gamma,
            bb: 1.0,
            tscale: 1.0,
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    /// Custom parameters (e.g. PBEsol correlation with $\beta = 0.046$)
    pub fn with_params(spin: Spin, beta: f64) -> Self {
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        Self {
            id: ids::XC_GGA_C_PBE,
            spin,
            beta,
            gamma,
            bb: 1.0,
            tscale: 1.0,
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    /// Full PBE correlation variant with catalog ID and `(beta, gamma, bb, tscale)`.
    pub fn with_full_params(
        id: i32,
        spin: Spin,
        beta: f64,
        gamma: f64,
        bb: f64,
        tscale: f64,
    ) -> Self {
        Self {
            id,
            spin,
            beta,
            gamma,
            bb,
            tscale,
            pw92: Pw92Correlation::new_mod(spin),
        }
    }

    /// Creates PBEsol correlation ($\beta = 0.046$)
    pub fn new_pbesol(spin: Spin) -> Self {
        let gamma = (1.0 - 2.0_f64.ln()) / (PI * PI);
        Self::with_full_params(ids::XC_GGA_C_PBE_SOL, spin, 0.046, gamma, 1.0, 1.0)
    }

    /// Creates PBE_MOL correlation ($\beta = 0.08384$)
    pub fn new_pbe_mol(spin: Spin) -> Self {
        Self::with_params(spin, 0.08384)
    }

    /// Creates APBE correlation ($\beta = 3 \cdot 0.260 / \pi^2$)
    pub fn new_apbe(spin: Spin) -> Self {
        Self::with_params(spin, 3.0 * 0.260 / (PI * PI))
    }

    /// Creates PBEINT correlation ($\beta = 0.052$)
    pub fn new_pbeint(spin: Spin) -> Self {
        Self::with_params(spin, 0.052)
    }

    #[inline(always)]
    fn eval_point(&self, rho: f64, zeta: f64, sigma: f64, ec_lda: f64, vrho_lda_a: f64, vrho_lda_b: f64) -> (f64, f64, f64, f64) {
        if rho <= MIN_DENSITY {
            return (0.0, 0.0, 0.0, 0.0);
        }

        let z = zeta.clamp(-0.999999999999, 0.999999999999);
        let opz = (1.0 + z).max(0.0);
        let omz = (1.0 - z).max(0.0);

        let phi = 0.5 * (opz.powf(2.0 / 3.0) + omz.powf(2.0 / 3.0));
        let phi3 = phi * phi * phi;

        // dphi / dzeta
        let dphi_dz = (1.0 / 3.0) * (opz.powf(-1.0 / 3.0) - omz.powf(-1.0 / 3.0));

        // ks = sqrt(4 * k_F / pi) = sqrt(4 * (3*pi^2*rho)^(1/3) / pi)
        let kf = (3.0 * PI * PI * rho).cbrt();
        let ks2 = 4.0 * kf / PI;

        // t^2 = tscale^2 * sigma / (4 * phi^2 * ks^2 * rho^2)
        let ts2 = self.tscale * self.tscale;
        let denom_t2 = 4.0 * phi * phi * ks2 * rho * rho;
        let t2 = if sigma > MIN_GRADIENT {
            ts2 * sigma / denom_t2
        } else {
            0.0
        };

        // A = (beta / gamma) / [exp(-ec_lda / (gamma * phi^3)) - 1]
        let u = -ec_lda / (self.gamma * phi3);
        let exp_u_m1 = u.exp_m1();
        let a = if exp_u_m1.abs() > 1.0e-30 {
            (self.beta / self.gamma) / exp_u_m1
        } else {
            0.0
        };

        // G(t^2, A) = (1 + bb*A*t^2) / (1 + A*t^2 + bb*A^2 * t^4)
        let at2 = a * t2;
        let num_g = 1.0 + self.bb * at2;
        let den_g = 1.0 + at2 + self.bb * at2 * at2;
        let g = num_g / den_g;

        // w = (beta / gamma) * t^2 * G
        let w = (self.beta / self.gamma) * t2 * g;

        // H = gamma * phi^3 * ln(1 + w)
        let h = self.gamma * phi3 * w.ln_1p();
        let zk = ec_lda + h;

        // === Derivatives ===
        // dw / dt2 = (beta / gamma) * (1 + 2*bb*A*t^2) / den_g^2
        let dw_dt2 = (self.beta / self.gamma) * (1.0 + 2.0 * self.bb * at2) / (den_g * den_g);
        let dh_dw = self.gamma * phi3 / (1.0 + w);
        let dh_dt2 = dh_dw * dw_dt2;

        // dt2 / dsigma = tscale^2 / denom_t2
        let dt2_dsigma = ts2 / denom_t2;
        let vsigma = rho * dh_dt2 * dt2_dsigma;

        // dG / dA = t^2 * (bb - 1 - 2*bb*A*t^2 - bb^2*A^2*t^4) / den_g^2
        let dg_da = t2 * (self.bb - 1.0 - 2.0 * self.bb * at2 - self.bb * self.bb * at2 * at2) / (den_g * den_g);
        let dw_da = (self.beta / self.gamma) * t2 * dg_da;
        let dh_da = dh_dw * dw_da;

        // dA / d(ec_lda) = (A + gamma/beta * A^2) / (gamma * phi^3)
        let da_dec = a * (1.0 + (self.gamma / self.beta) * a) / (self.gamma * phi3);

        // dA / dphi = da_dec * (-3 * ec_lda / phi)
        let da_dphi = da_dec * (-3.0 * ec_lda / phi);

        // dt2 / drho = -7/3 * t2 / rho
        let dt2_drho = -(7.0 / 3.0) * t2 / rho;

        // dt2 / dphi = -2 * t2 / phi
        let dt2_dphi = -2.0 * t2 / phi;

        // dH / drho (through t2 and ec_lda)
        // d(ec_lda)/drho_a = (vrho_lda_a - ec_lda) / rho
        // d(ec_lda)/drho_b = (vrho_lda_b - ec_lda) / rho
        let dec_drho_a = (vrho_lda_a - ec_lda) / rho;
        let dec_drho_b = (vrho_lda_b - ec_lda) / rho;

        let dh_dt2_part = dh_dt2 * dt2_drho;
        let dh_dec_part = dh_da * da_dec;

        // dH / dzeta (through phi)
        let dh_dphi = 3.0 * self.gamma * phi * phi * (1.0 + w).ln() + dh_dt2 * dt2_dphi + dh_da * da_dphi;
        let dh_dzeta = dh_dphi * dphi_dz;

        // Chain rule for rho_a and rho_b:
        // d(rho*H)/drho_a = H + rho * [dH/drho * drho/drho_a + dH/dzeta * dzeta/drho_a]
        // dzeta/drho_a = (1 - zeta) / rho
        // dzeta/drho_b = (-1 - zeta) / rho
        let vrho_a = vrho_lda_a + h + rho * (dh_dt2_part + dh_dec_part * dec_drho_a) + (1.0 - z) * dh_dzeta;
        let vrho_b = vrho_lda_b + h + rho * (dh_dt2_part + dh_dec_part * dec_drho_b) - (1.0 + z) * dh_dzeta;

        (zk, vrho_a, vrho_b, vsigma)
    }
}

impl Functional for PbeCorrelation {
    #[inline(always)]
    fn info(&self) -> &FunctionalInfo {
        lookup_info_by_id(self.id).unwrap_or(&PBE_C_INFO)
    }

    #[inline(always)]
    fn spin(&self) -> Spin {
        self.spin
    }
}

impl GgaFunctional for PbeCorrelation {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        const CHUNK: usize = 256;
        let mut ec_lda = [0.0; CHUNK];
        let nch = self.spin.channels();

        let mut offset = 0;
        while offset < np {
            let len = (np - offset).min(CHUNK);
            let r_chunk = &rho[offset * nch..(offset + len) * nch];
            self.pw92.eval_exc(len, r_chunk, &mut ec_lda[..len]);

            match self.spin {
                Spin::Unpolarized => {
                    for (i, &elda) in ec_lda[..len].iter().enumerate() {
                        let gi = offset + i;
                        let (z, _, _, _) = self.eval_point(rho[gi], 0.0, sigma[gi], elda, 0.0, 0.0);
                        zk[gi] = z;
                    }
                }
                Spin::Polarized => {
                    for (i, &elda) in ec_lda[..len].iter().enumerate() {
                        let gi = offset + i;
                        let ra = rho[2 * gi];
                        let rb = rho[2 * gi + 1];
                        let rtot = ra + rb;
                        let zeta = (ra - rb) / rtot.max(MIN_DENSITY);
                        let stot = sigma[3 * gi] + 2.0 * sigma[3 * gi + 1] + sigma[3 * gi + 2];

                        let (z, _, _, _) = self.eval_point(rtot, zeta, stot, elda, 0.0, 0.0);
                        zk[gi] = z;
                    }
                }
            }
            offset += len;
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
        const CHUNK: usize = 256;
        let mut ec_lda = [0.0; CHUNK];
        let mut vrho_lda = [0.0; 2 * CHUNK];
        let nch = self.spin.channels();

        let mut offset = 0;
        while offset < np {
            let len = (np - offset).min(CHUNK);
            let r_chunk = &rho[offset * nch..(offset + len) * nch];
            self.pw92.eval_exc_vxc(
                len,
                r_chunk,
                Some(&mut ec_lda[..len]),
                Some(&mut vrho_lda[..len * nch]),
            );

            match self.spin {
                Spin::Unpolarized => {
                    for i in 0..len {
                        let gi = offset + i;
                        let (z, vr, _, vs) = self.eval_point(
                            rho[gi],
                            0.0,
                            sigma[gi],
                            ec_lda[i],
                            vrho_lda[i],
                            vrho_lda[i],
                        );

                        if let Some(ref mut z_out) = zk {
                            z_out[gi] = z;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[gi] = vr;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[gi] = vs;
                        }
                    }
                }
                Spin::Polarized => {
                    for i in 0..len {
                        let gi = offset + i;
                        let ra = rho[2 * gi];
                        let rb = rho[2 * gi + 1];
                        let rtot = ra + rb;
                        let zeta = (ra - rb) / rtot.max(MIN_DENSITY);
                        let stot = sigma[3 * gi] + 2.0 * sigma[3 * gi + 1] + sigma[3 * gi + 2];

                        let (z, vra, vrb, vs) = self.eval_point(
                            rtot,
                            zeta,
                            stot,
                            ec_lda[i],
                            vrho_lda[2 * i],
                            vrho_lda[2 * i + 1],
                        );

                        if let Some(ref mut z_out) = zk {
                            z_out[gi] = z;
                        }
                        if let Some(ref mut vr_out) = vrho {
                            vr_out[2 * gi] = vra;
                            vr_out[2 * gi + 1] = vrb;
                        }
                        if let Some(ref mut vs_out) = vsigma {
                            vs_out[3 * gi] = vs;
                            vs_out[3 * gi + 1] = 2.0 * vs;
                            vs_out[3 * gi + 2] = vs;
                        }
                    }
                }
            }
            offset += len;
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
        #[inline(always)]
        fn g_pw92_d2<const N: usize>(rs: Dual2<N>, p: &Pw92ComponentParams) -> Dual2<N> {
            let rsh = rs.sqrt();
            let q0 = -2.0 * p.a * (1.0 + p.alpha1 * rs);
            let q1 = 2.0 * p.a * rsh * (p.beta1 + rsh * (p.beta2 + rsh * (p.beta3 + p.beta4 * rsh)));
            q0 * (1.0 / q1).ln_1p()
        }

        let fz_denom = 2.0_f64.powf(4.0 / 3.0) - 2.0;
        let fpp0 = 4.0 / (9.0 * (2.0_f64.cbrt() - 1.0));
        let ts2 = self.tscale * self.tscale;

        let eval_eps_d2 = |rtot: Dual2<3>, zeta: Dual2<3>, stot: Dual2<3>, unpol: bool| -> Dual2<3> {
            let rs = Dual2::constant(RS_FACTOR) / rtot.cbrt();
            let ec_lda = if unpol {
                g_pw92_d2(rs, &PARAMS_PW_MOD.para)
            } else {
                let ec0 = g_pw92_d2(rs, &PARAMS_PW_MOD.para);
                let ec1 = g_pw92_d2(rs, &PARAMS_PW_MOD.ferro);
                let ac = -g_pw92_d2(rs, &PARAMS_PW_MOD.alpha);
                let opz = if 1.0 + zeta.val <= 1e-15 { Dual2::constant(0.0) } else { (1.0 + zeta).powf(4.0 / 3.0) };
                let omz = if 1.0 - zeta.val <= 1e-15 { Dual2::constant(0.0) } else { (1.0 - zeta).powf(4.0 / 3.0) };
                let fz = (opz + omz - 2.0) / fz_denom;
                let z4 = zeta.powi(4);
                ec0 + ac * (fz / fpp0) * (1.0 - z4) + (ec1 - ec0) * fz * z4
            };
            if stot.val <= MIN_GRADIENT {
                return ec_lda;
            }
            let phi = if unpol {
                Dual2::constant(1.0)
            } else {
                let opz = if 1.0 + zeta.val <= 1e-15 { Dual2::constant(0.0) } else { (1.0 + zeta).powf(2.0 / 3.0) };
                let omz = if 1.0 - zeta.val <= 1e-15 { Dual2::constant(0.0) } else { (1.0 - zeta).powf(2.0 / 3.0) };
                (opz + omz) * 0.5
            };
            let phi3 = phi * phi * phi;
            let kf = (rtot * (3.0 * PI * PI)).cbrt();
            let ks2 = kf * (4.0 / PI);
            let t2 = stot * ts2 / (4.0 * phi * phi * ks2 * rtot * rtot);
            let u = -ec_lda / (self.gamma * phi3);
            let exp_u_m1 = u.expm1();
            let a = if exp_u_m1.val.abs() > 1e-30 {
                (self.beta / self.gamma) / exp_u_m1
            } else {
                Dual2::constant(0.0)
            };
            let at2 = a * t2;
            let g = (1.0 + self.bb * at2) / (1.0 + at2 + self.bb * at2 * at2);
            let w = (self.beta / self.gamma) * t2 * g;
            ec_lda + self.gamma * phi3 * w.ln_1p()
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
                    let rv = Dual2::<3>::var(r, 0);
                    let sv = Dual2::<3>::var(sigma[i].max(0.0), 1);
                    let e = rv * eval_eps_d2(rv, Dual2::constant(0.0), sv, true);
                    if let Some(ref mut v) = v2rho2 { v[i] = e.hes[0][0]; }
                    if let Some(ref mut v) = v2rhosigma { v[i] = e.hes[0][1]; }
                    if let Some(ref mut v) = v2sigma2 { v[i] = e.hes[1][1]; }
                }
            }
            Spin::Polarized => {
                for i in 0..np {
                    let ra = rho[2 * i].max(0.0);
                    let rb = rho[2 * i + 1].max(0.0);
                    let rtot = ra + rb;
                    if rtot <= MIN_DENSITY {
                        if let Some(ref mut v) = v2rho2 { v[3 * i..3 * i + 3].fill(0.0); }
                        if let Some(ref mut v) = v2rhosigma { v[6 * i..6 * i + 6].fill(0.0); }
                        if let Some(ref mut v) = v2sigma2 { v[6 * i..6 * i + 6].fill(0.0); }
                        continue;
                    }
                    let stot = (sigma[3 * i] + 2.0 * sigma[3 * i + 1] + sigma[3 * i + 2]).max(0.0);
                    let rav = Dual2::<3>::var(ra, 0);
                    let rbv = Dual2::<3>::var(rb, 1);
                    let sv = Dual2::<3>::var(stot, 2);
                    let rv = rav + rbv;
                    let zeta = (rav - rbv) / rv;
                    let e = rv * eval_eps_d2(rv, zeta, sv, false);

                    if let Some(ref mut v) = v2rho2 {
                        v[3 * i] = e.hes[0][0];
                        v[3 * i + 1] = e.hes[0][1];
                        v[3 * i + 2] = e.hes[1][1];
                    }
                    if let Some(ref mut v) = v2rhosigma {
                        let a_s = e.hes[0][2];
                        let b_s = e.hes[1][2];
                        v[6 * i] = a_s;
                        v[6 * i + 1] = 2.0 * a_s;
                        v[6 * i + 2] = a_s;
                        v[6 * i + 3] = b_s;
                        v[6 * i + 4] = 2.0 * b_s;
                        v[6 * i + 5] = b_s;
                    }
                    if let Some(ref mut v) = v2sigma2 {
                        let ss = e.hes[2][2];
                        v[6 * i] = ss;
                        v[6 * i + 1] = 2.0 * ss;
                        v[6 * i + 2] = ss;
                        v[6 * i + 3] = 4.0 * ss;
                        v[6 * i + 4] = 2.0 * ss;
                        v[6 * i + 5] = ss;
                    }
                }
            }
        }
    }
}
