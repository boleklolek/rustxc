//! Finite-temperature LDA exchange-correlation functionals:
//! - XC_LDA_XC_KSDT (ID = 259)
//! - XC_LDA_XC_CORRKSDT (ID = 318)
//! - XC_LDA_XC_GDSMFB (ID = 577)
//!
//! References:
//! - V. V. Karasiev et al., Phys. Rev. Lett. 112, 076403 (2014) (KSDT)
//! - S. Groth et al., Phys. Rev. Lett. 119, 135001 (2017) (GDSMFB)
//! - V. V. Karasiev et al., Phys. Rev. B 99, 195134 (2019) (corrKSDT)

use std::f64::consts::PI;

use crate::autodiff::Dual;
use crate::catalog_generated::{ids, lookup_info_by_id};
use crate::lda::{eval_lda_from_rho_zeta, rs_3d_dual};
use crate::traits::{Functional, LdaFunctional};
use crate::types::{FunctionalInfo, Spin};

#[derive(Debug, Clone, Copy)]
struct KsdtParams {
    b: [[f64; 5]; 2],
    c: [[f64; 3]; 2],
    d: [[f64; 5]; 2],
    e: [[f64; 5]; 2],
}

const PAR_KSDT: KsdtParams = KsdtParams {
    b: [
        [0.2839970, 48.9321540, 0.3709190, 61.0953570, 0.871837422702767684673873513724],
        [0.3290010, 111.5983080, 0.5370530, 105.0866630, 1.59043859172700921775631406631],
    ],
    c: [
        [0.8700890, 0.1930770, 2.4146440],
        [0.8489300, 0.1679520, 0.0888200],
    ],
    d: [
        [0.5798240, 94.5374540, 97.8396030, 59.9399990, 24.3880370],
        [0.5513300, 180.2131590, 134.4862310, 103.8616950, 17.7507100],
    ],
    e: [
        [0.2120360, 16.7312490, 28.4857920, 34.0288760, 17.2355150],
        [0.1531240, 19.5439450, 43.4003370, 120.2551450, 15.6628360],
    ],
};

const PAR_CORRKSDT: KsdtParams = KsdtParams {
    b: [
        [0.342554, 9.141315, 0.448483, 18.553096, 1.05414999729322402165649834296],
        [0.3290010, 111.5983080, 0.5370530, 105.0866630, 1.59043859172700921775631406631],
    ],
    c: [
        [0.875130, -0.256320, 0.953988],
        [0.8489300, 0.1679520, 0.0888200],
    ],
    d: [
        [0.725917, 2.237347, 0.280748, 4.185911, 0.692183],
        [0.5513300, 180.2131590, 134.4862310, 103.8616950, 17.7507100],
    ],
    e: [
        [0.255415, 0.931933, 0.115398, 17.234117, 0.451437],
        [0.1531240, 19.5439450, 43.4003370, 120.2551450, 15.6628360],
    ],
};

const PAR_GDSMFB: KsdtParams = KsdtParams {
    b: [
        [0.34369020, 7.82159531356, 0.300483986662, 15.8443467125, 0.70628138352268528131],
        [0.84987704, 3.04033012073, 0.0775730131248, 7.57703592489, 0.22972614201992673860],
    ],
    c: [
        [0.87594420, -0.2301308435510, 1.0],
        [0.91126873, -0.0307957123308, 1.0],
    ],
    d: [
        [0.72700876, 2.38264734144, 0.302212372510, 4.39347718395, 0.729951339845],
        [1.48658718, 4.92684905511, 0.0849387225179, 8.3269821188, 0.218864952126],
    ],
    e: [
        [0.25388214, 0.815795138599, 0.0646844410481, 15.0984620477, 0.230761357474],
        [0.27454097, 0.400994856555, 2.88773194962, 6.33499237092, 24.823008753],
    ],
};

#[derive(Debug, Clone)]
pub struct KsdtXc {
    spin: Spin,
    id: i32,
    temp: f64,
    params: KsdtParams,
}

impl KsdtXc {
    pub fn new_ksdt(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_XC_KSDT, temp: 0.0, params: PAR_KSDT }
    }
    pub fn new_corrksdt(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_XC_CORRKSDT, temp: 0.0, params: PAR_CORRKSDT }
    }
    pub fn new_gdsmfb(spin: Spin) -> Self {
        Self { spin, id: ids::XC_LDA_XC_GDSMFB, temp: 0.0, params: PAR_GDSMFB }
    }

    #[inline(always)]
    fn fxc_dual(omega: f64, b: &[f64; 5], c: &[f64; 3], d: &[f64; 5], e: &[f64; 5], rs: Dual, t: Dual) -> Dual {
        let lambda = (4.0 / (9.0 * PI)).cbrt();
        let a0 = 1.0 / (PI * lambda);
        let rs12 = rs.sqrt();
        if t.val <= 1e-15 {
            // Exact T -> 0 limit: tanh(inf) = 1, exp(-c3/t) = 0
            let aa = Dual::constant(a0 * 0.750);
            let bb = Dual::constant(b[0]);
            let dd = Dual::constant(d[0]);
            let ee = Dual::constant(e[0]);
            let cc = Dual::constant(c[0] * e[0]);
            -(aa * omega + bb * rs12 + cc * rs) / (rs * (dd * rs12 + ee * rs + 1.0))
        } else {
            let t2 = t * t;
            let t3 = t2 * t;
            let t4 = t2 * t2;
            let aa = (Dual::constant(1.0) / t).tanh() * a0
                * (Dual::constant(0.750) + t2 * 3.043630 - t3 * 0.0922700 + t4 * 1.703500)
                / (Dual::constant(1.0) + t2 * 8.310510 + t4 * 5.11050);
            let eval_b = |arr: &[f64; 5]| -> Dual {
                (Dual::constant(1.0) / t.sqrt()).tanh()
                    * (Dual::constant(arr[0]) + t2 * arr[1] + t4 * arr[2])
                    / (Dual::constant(1.0) + t2 * arr[3] + t4 * arr[4])
            };
            let bb = eval_b(b);
            let dd = eval_b(d);
            let ee = (Dual::constant(1.0) / t).tanh()
                * (Dual::constant(e[0]) + t2 * e[1] + t4 * e[2])
                / (Dual::constant(1.0) + t2 * e[3] + t4 * e[4]);
            let cc = (Dual::constant(c[0]) + (-Dual::constant(c[2]) / t).exp() * c[1]) * ee;
            -(aa * omega + bb * rs12 + cc * rs) / (rs * (dd * rs12 + ee * rs + 1.0))
        }
    }
}

impl Functional for KsdtXc {
    fn info(&self) -> &FunctionalInfo { lookup_info_by_id(self.id).expect("KSDT info exists") }
    fn spin(&self) -> Spin { self.spin }
}

impl LdaFunctional for KsdtXc {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        self.eval_exc_vxc(np, rho, Some(zk), None);
    }
    fn eval_exc_vxc(&self, np: usize, rho: &[f64], zk: Option<&mut [f64]>, vrho: Option<&mut [f64]>) {
        let p = &self.params;
        let temp = self.temp;
        let t_pref = 2.0 * (4.0 / (9.0 * PI)).powf(2.0 / 3.0) * temp;
        eval_lda_from_rho_zeta(self.spin, np, rho, zk, vrho, |rtot, zeta| {
            let rs = rs_3d_dual(rtot);
            let t0 = rs * rs * t_pref;
            let f0 = Self::fxc_dual(1.0, &p.b[0], &p.c[0], &p.d[0], &p.e[0], rs, t0);
            if zeta.val == 0.0 && zeta.der == 0.0 {
                return f0;
            }
            let f1 = Self::fxc_dual(2.0_f64.cbrt(), &p.b[1], &p.c[1], &p.d[1], &p.e[1], rs, t0 / 2.0_f64.powf(2.0 / 3.0));
            let malpha = Dual::constant(2.0)
                - (Dual::constant(2.0 / 3.0) - rs * 0.0139261) / (rs * 0.183208 + 1.0)
                    * (-t0 * (Dual::constant(1.064009) + t0 * rs.sqrt() * 0.572565)).exp();
            let opz = if 1.0 + zeta.val <= 1e-15 { Dual::constant(0.0) } else { (zeta + 1.0).pow_dual(malpha) };
            let omz = if 1.0 - zeta.val <= 1e-15 { Dual::constant(0.0) } else { (Dual::constant(1.0) - zeta).pow_dual(malpha) };
            let denom = Dual::constant(2.0).pow_dual(malpha) - 2.0;
            let phi = (opz + omz - 2.0) / denom;
            f0 * (Dual::constant(1.0) - phi) + f1 * phi
        });
    }
    fn eval_fxc(&self, _np: usize, _rho: &[f64], _v2rho2: &mut [f64]) {}
}
