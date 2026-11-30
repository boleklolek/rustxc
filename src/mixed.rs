//! Generic Linear Combination / Hybrid Functional evaluator.
//!
//! LibXC constructs hybrid and mixture functionals by taking linear combinations
//! of auxiliary functionals. This module provides a unified evaluator in Pure Rust.

use crate::registry::FunctionalInstance;
use crate::traits::{Functional, GgaFunctional, LdaFunctional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

pub struct MixedFunctional {
    info: FunctionalInfo,
    spin: Spin,
    pub cam_omega: f64,
    pub cam_alpha: f64,
    pub cam_beta: f64,
    pub nlc_b: f64,
    pub nlc_c: f64,
    components: Vec<(f64, FunctionalInstance)>,
}

impl MixedFunctional {
    pub fn new(
        info: FunctionalInfo,
        spin: Spin,
        cam_omega: f64,
        cam_alpha: f64,
        cam_beta: f64,
        nlc_b: f64,
        nlc_c: f64,
        components: Vec<(f64, FunctionalInstance)>,
    ) -> Self {
        Self {
            info,
            spin,
            cam_omega,
            cam_alpha,
            cam_beta,
            nlc_b,
            nlc_c,
            components,
        }
    }
}

impl Functional for MixedFunctional {
    fn info(&self) -> &FunctionalInfo {
        &self.info
    }

    fn spin(&self) -> Spin {
        self.spin
    }
}

impl LdaFunctional for MixedFunctional {
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]) {
        zk.fill(0.0);
        let mut tmp_zk = vec![0.0; np];
        for (weight, comp) in &self.components {
            match comp {
                FunctionalInstance::Lda(lda) => {
                    lda.eval_exc(np, rho, &mut tmp_zk);
                    for i in 0..np {
                        zk[i] += weight * tmp_zk[i];
                    }
                }
                FunctionalInstance::Gga(gga) => {
                    let dummy_sigma = vec![0.0; self.spin.sigma_channels() * np];
                    gga.eval_exc(np, rho, &dummy_sigma, &mut tmp_zk);
                    for i in 0..np {
                        zk[i] += weight * tmp_zk[i];
                    }
                }
                FunctionalInstance::Mgga(mgga) => {
                    let dummy_sigma = vec![0.0; self.spin.sigma_channels() * np];
                    let dummy_tau = vec![0.0; self.spin.rho_channels() * np];
                    mgga.eval_exc(np, rho, &dummy_sigma, None, &dummy_tau, &mut tmp_zk);
                    for i in 0..np {
                        zk[i] += weight * tmp_zk[i];
                    }
                }
            }
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
    ) {
        if let Some(z) = zk.as_deref_mut() {
            z.fill(0.0);
        }
        if let Some(vr) = vrho.as_deref_mut() {
            vr.fill(0.0);
        }

        let n_rho = self.spin.rho_channels() * np;
        let mut tmp_zk = if zk.is_some() { Some(vec![0.0; np]) } else { None };
        let mut tmp_vrho = if vrho.is_some() { Some(vec![0.0; n_rho]) } else { None };

        for (weight, comp) in &self.components {
            match comp {
                FunctionalInstance::Lda(lda) => {
                    lda.eval_exc_vxc(
                        np,
                        rho,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                    );
                }
                FunctionalInstance::Gga(gga) => {
                    let dummy_sigma = vec![0.0; self.spin.sigma_channels() * np];
                    gga.eval_exc_vxc(
                        np,
                        rho,
                        &dummy_sigma,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                        None,
                    );
                }
                FunctionalInstance::Mgga(mgga) => {
                    let dummy_sigma = vec![0.0; self.spin.sigma_channels() * np];
                    let dummy_tau = vec![0.0; self.spin.rho_channels() * np];
                    mgga.eval_exc_vxc(
                        np,
                        rho,
                        &dummy_sigma,
                        None,
                        &dummy_tau,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                        None,
                        None,
                        None,
                    );
                }
            }

            if let (Some(dst), Some(src)) = (zk.as_deref_mut(), tmp_zk.as_ref()) {
                for i in 0..np {
                    dst[i] += weight * src[i];
                }
            }
            if let (Some(dst), Some(src)) = (vrho.as_deref_mut(), tmp_vrho.as_ref()) {
                for i in 0..n_rho {
                    dst[i] += weight * src[i];
                }
            }
        }
    }

    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]) {
        v2rho2.fill(0.0);
        let n_fxc = if self.spin == Spin::Polarized { 3 * np } else { np };
        let mut tmp = vec![0.0; n_fxc];
        for (weight, comp) in &self.components {
            if let FunctionalInstance::Lda(lda) = comp {
                lda.eval_fxc(np, rho, &mut tmp);
                for i in 0..n_fxc {
                    v2rho2[i] += weight * tmp[i];
                }
            }
        }
    }
}

impl GgaFunctional for MixedFunctional {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        zk.fill(0.0);
        let mut tmp_zk = vec![0.0; np];
        for (weight, comp) in &self.components {
            match comp {
                FunctionalInstance::Lda(lda) => {
                    lda.eval_exc(np, rho, &mut tmp_zk);
                }
                FunctionalInstance::Gga(gga) => {
                    gga.eval_exc(np, rho, sigma, &mut tmp_zk);
                }
                FunctionalInstance::Mgga(mgga) => {
                    let dummy_tau = vec![0.0; self.spin.rho_channels() * np];
                    mgga.eval_exc(np, rho, sigma, None, &dummy_tau, &mut tmp_zk);
                }
            }
            for i in 0..np {
                zk[i] += weight * tmp_zk[i];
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
        if let Some(z) = zk.as_deref_mut() {
            z.fill(0.0);
        }
        if let Some(vr) = vrho.as_deref_mut() {
            vr.fill(0.0);
        }
        if let Some(vs) = vsigma.as_deref_mut() {
            vs.fill(0.0);
        }

        let n_rho = self.spin.rho_channels() * np;
        let n_sigma = self.spin.sigma_channels() * np;

        let mut tmp_zk = if zk.is_some() { Some(vec![0.0; np]) } else { None };
        let mut tmp_vrho = if vrho.is_some() { Some(vec![0.0; n_rho]) } else { None };
        let mut tmp_vsigma = if vsigma.is_some() { Some(vec![0.0; n_sigma]) } else { None };

        for (weight, comp) in &self.components {
            match comp {
                FunctionalInstance::Lda(lda) => {
                    lda.eval_exc_vxc(
                        np,
                        rho,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                    );
                    if let Some(vs) = tmp_vsigma.as_deref_mut() {
                        vs.fill(0.0);
                    }
                }
                FunctionalInstance::Gga(gga) => {
                    gga.eval_exc_vxc(
                        np,
                        rho,
                        sigma,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                        tmp_vsigma.as_deref_mut(),
                    );
                }
                FunctionalInstance::Mgga(mgga) => {
                    let dummy_tau = vec![0.0; self.spin.rho_channels() * np];
                    mgga.eval_exc_vxc(
                        np,
                        rho,
                        sigma,
                        None,
                        &dummy_tau,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                        tmp_vsigma.as_deref_mut(),
                        None,
                        None,
                    );
                }
            }

            if let (Some(dst), Some(src)) = (zk.as_deref_mut(), tmp_zk.as_ref()) {
                for i in 0..np {
                    dst[i] += weight * src[i];
                }
            }
            if let (Some(dst), Some(src)) = (vrho.as_deref_mut(), tmp_vrho.as_ref()) {
                for i in 0..n_rho {
                    dst[i] += weight * src[i];
                }
            }
            if let (Some(dst), Some(src)) = (vsigma.as_deref_mut(), tmp_vsigma.as_ref()) {
                for i in 0..n_sigma {
                    dst[i] += weight * src[i];
                }
            }
        }
    }

    fn eval_fxc(
        &self,
        _np: usize,
        _rho: &[f64],
        _sigma: &[f64],
        mut v2rho2: Option<&mut [f64]>,
        mut v2rhosigma: Option<&mut [f64]>,
        mut v2sigma2: Option<&mut [f64]>,
    ) {
        if let Some(r) = v2rho2.as_deref_mut() {
            r.fill(0.0);
        }
        if let Some(rs) = v2rhosigma.as_deref_mut() {
            rs.fill(0.0);
        }
        if let Some(s) = v2sigma2.as_deref_mut() {
            s.fill(0.0);
        }
        // second derivatives for GGA components
    }
}

impl MggaFunctional for MixedFunctional {
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    ) {
        zk.fill(0.0);
        let mut tmp_zk = vec![0.0; np];
        for (weight, comp) in &self.components {
            match comp {
                FunctionalInstance::Lda(lda) => {
                    lda.eval_exc(np, rho, &mut tmp_zk);
                }
                FunctionalInstance::Gga(gga) => {
                    gga.eval_exc(np, rho, sigma, &mut tmp_zk);
                }
                FunctionalInstance::Mgga(mgga) => {
                    mgga.eval_exc(np, rho, sigma, lapl, tau, &mut tmp_zk);
                }
            }
            for i in 0..np {
                zk[i] += weight * tmp_zk[i];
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
        mut vlapl: Option<&mut [f64]>,
        mut vtau: Option<&mut [f64]>,
    ) {
        if let Some(z) = zk.as_deref_mut() {
            z.fill(0.0);
        }
        if let Some(vr) = vrho.as_deref_mut() {
            vr.fill(0.0);
        }
        if let Some(vs) = vsigma.as_deref_mut() {
            vs.fill(0.0);
        }
        if let Some(vl) = vlapl.as_deref_mut() {
            vl.fill(0.0);
        }
        if let Some(vt) = vtau.as_deref_mut() {
            vt.fill(0.0);
        }

        let n_rho = self.spin.rho_channels() * np;
        let n_sigma = self.spin.sigma_channels() * np;

        let mut tmp_zk = if zk.is_some() { Some(vec![0.0; np]) } else { None };
        let mut tmp_vrho = if vrho.is_some() { Some(vec![0.0; n_rho]) } else { None };
        let mut tmp_vsigma = if vsigma.is_some() { Some(vec![0.0; n_sigma]) } else { None };
        let mut tmp_vlapl = if vlapl.is_some() { Some(vec![0.0; n_rho]) } else { None };
        let mut tmp_vtau = if vtau.is_some() { Some(vec![0.0; n_rho]) } else { None };

        for (weight, comp) in &self.components {
            match comp {
                FunctionalInstance::Lda(lda) => {
                    lda.eval_exc_vxc(
                        np,
                        rho,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                    );
                    if let Some(vs) = tmp_vsigma.as_deref_mut() { vs.fill(0.0); }
                    if let Some(vl) = tmp_vlapl.as_deref_mut() { vl.fill(0.0); }
                    if let Some(vt) = tmp_vtau.as_deref_mut() { vt.fill(0.0); }
                }
                FunctionalInstance::Gga(gga) => {
                    gga.eval_exc_vxc(
                        np,
                        rho,
                        sigma,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                        tmp_vsigma.as_deref_mut(),
                    );
                    if let Some(vl) = tmp_vlapl.as_deref_mut() { vl.fill(0.0); }
                    if let Some(vt) = tmp_vtau.as_deref_mut() { vt.fill(0.0); }
                }
                FunctionalInstance::Mgga(mgga) => {
                    mgga.eval_exc_vxc(
                        np,
                        rho,
                        sigma,
                        lapl,
                        tau,
                        tmp_zk.as_deref_mut(),
                        tmp_vrho.as_deref_mut(),
                        tmp_vsigma.as_deref_mut(),
                        tmp_vlapl.as_deref_mut(),
                        tmp_vtau.as_deref_mut(),
                    );
                }
            }

            if let (Some(dst), Some(src)) = (zk.as_deref_mut(), tmp_zk.as_ref()) {
                for i in 0..np { dst[i] += weight * src[i]; }
            }
            if let (Some(dst), Some(src)) = (vrho.as_deref_mut(), tmp_vrho.as_ref()) {
                for i in 0..n_rho { dst[i] += weight * src[i]; }
            }
            if let (Some(dst), Some(src)) = (vsigma.as_deref_mut(), tmp_vsigma.as_ref()) {
                for i in 0..n_sigma { dst[i] += weight * src[i]; }
            }
            if let (Some(dst), Some(src)) = (vlapl.as_deref_mut(), tmp_vlapl.as_ref()) {
                for i in 0..n_rho { dst[i] += weight * src[i]; }
            }
            if let (Some(dst), Some(src)) = (vtau.as_deref_mut(), tmp_vtau.as_ref()) {
                for i in 0..n_rho { dst[i] += weight * src[i]; }
            }
        }
    }
}
