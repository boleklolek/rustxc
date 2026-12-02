//! Generic Linear Combination / Hybrid Functional evaluator.
//!
//! LibXC constructs hybrid and mixture functionals by taking linear combinations
//! of auxiliary functionals. This module provides a high-performance unified evaluator in Pure Rust,
//! featuring zero-allocation chunked evaluation in L1/L2 cache.

use crate::registry::FunctionalInstance;
use crate::traits::{Functional, GgaFunctional, LdaFunctional, MggaFunctional};
use crate::types::{FunctionalInfo, Spin};

/// Chunk size for zero-allocation scratchpad evaluation (20 KB total, fits in L1 cache)
const CHUNK_SIZE: usize = 256;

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
        zk[..np].fill(0.0);
        let channels = self.spin.channels();
        let mut buf_zk = [0.0; CHUNK_SIZE];
        let dummy_sigma = [0.0; 3 * CHUNK_SIZE];
        let dummy_tau = [0.0; 2 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];

            for (weight, comp) in &self.components {
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        lda.eval_exc(chunk_np, chunk_rho, &mut buf_zk[..chunk_np]);
                    }
                    FunctionalInstance::Gga(gga) => {
                        gga.eval_exc(
                            chunk_np,
                            chunk_rho,
                            &dummy_sigma[..chunk_np * self.spin.sigma_channels()],
                            &mut buf_zk[..chunk_np],
                        );
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        mgga.eval_exc(
                            chunk_np,
                            chunk_rho,
                            &dummy_sigma[..chunk_np * self.spin.sigma_channels()],
                            None,
                            &dummy_tau[..chunk_np * channels],
                            &mut buf_zk[..chunk_np],
                        );
                    }
                }
                for i in 0..chunk_np {
                    zk[offset + i] += weight * buf_zk[i];
                }
            }
            offset += chunk_np;
        }
    }

    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        mut zk: Option<&mut [f64]>,
        mut vrho: Option<&mut [f64]>,
    ) {
        if let Some(ref mut z) = zk {
            z[..np].fill(0.0);
        }
        let channels = self.spin.channels();
        if let Some(ref mut vr) = vrho {
            vr[..np * channels].fill(0.0);
        }

        let mut buf_zk = [0.0; CHUNK_SIZE];
        let mut buf_vrho = [0.0; 2 * CHUNK_SIZE];
        let dummy_sigma = [0.0; 3 * CHUNK_SIZE];
        let dummy_tau = [0.0; 2 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];

            for (weight, comp) in &self.components {
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        lda.eval_exc_vxc(chunk_np, chunk_rho, opt_z, opt_vr);
                    }
                    FunctionalInstance::Gga(gga) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        gga.eval_exc_vxc(
                            chunk_np,
                            chunk_rho,
                            &dummy_sigma[..chunk_np * self.spin.sigma_channels()],
                            opt_z,
                            opt_vr,
                            None,
                        );
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        mgga.eval_exc_vxc(
                            chunk_np,
                            chunk_rho,
                            &dummy_sigma[..chunk_np * self.spin.sigma_channels()],
                            None,
                            &dummy_tau[..chunk_np * channels],
                            opt_z,
                            opt_vr,
                            None,
                            None,
                            None,
                        );
                    }
                }

                if let Some(ref mut z) = zk {
                    for i in 0..chunk_np {
                        z[offset + i] += weight * buf_zk[i];
                    }
                }
                if let Some(ref mut vr) = vrho {
                    for i in 0..chunk_np * channels {
                        vr[offset * channels + i] += weight * buf_vrho[i];
                    }
                }
            }
            offset += chunk_np;
        }
    }

    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]) {
        v2rho2[..np * self.spin.v2rho2_channels()].fill(0.0);
        let n_channels = self.spin.v2rho2_channels();
        let mut buf_fxc = [0.0; 3 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * self.spin.channels()..(offset + chunk_np) * self.spin.channels()];

            for (weight, comp) in &self.components {
                if let FunctionalInstance::Lda(lda) = comp {
                    lda.eval_fxc(chunk_np, chunk_rho, &mut buf_fxc[..chunk_np * n_channels]);
                    for i in 0..chunk_np * n_channels {
                        v2rho2[offset * n_channels + i] += weight * buf_fxc[i];
                    }
                }
            }
            offset += chunk_np;
        }
    }
}

impl GgaFunctional for MixedFunctional {
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]) {
        zk[..np].fill(0.0);
        let channels = self.spin.channels();
        let s_channels = self.spin.sigma_channels();
        let mut buf_zk = [0.0; CHUNK_SIZE];
        let dummy_tau = [0.0; 2 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];
            let chunk_sigma = &sigma[offset * s_channels..(offset + chunk_np) * s_channels];

            for (weight, comp) in &self.components {
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        lda.eval_exc(chunk_np, chunk_rho, &mut buf_zk[..chunk_np]);
                    }
                    FunctionalInstance::Gga(gga) => {
                        gga.eval_exc(chunk_np, chunk_rho, chunk_sigma, &mut buf_zk[..chunk_np]);
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        mgga.eval_exc(
                            chunk_np,
                            chunk_rho,
                            chunk_sigma,
                            None,
                            &dummy_tau[..chunk_np * channels],
                            &mut buf_zk[..chunk_np],
                        );
                    }
                }
                for i in 0..chunk_np {
                    zk[offset + i] += weight * buf_zk[i];
                }
            }
            offset += chunk_np;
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
        if let Some(ref mut z) = zk {
            z[..np].fill(0.0);
        }
        let channels = self.spin.channels();
        let s_channels = self.spin.sigma_channels();
        if let Some(ref mut vr) = vrho {
            vr[..np * channels].fill(0.0);
        }
        if let Some(ref mut vs) = vsigma {
            vs[..np * s_channels].fill(0.0);
        }

        let mut buf_zk = [0.0; CHUNK_SIZE];
        let mut buf_vrho = [0.0; 2 * CHUNK_SIZE];
        let mut buf_vsigma = [0.0; 3 * CHUNK_SIZE];
        let dummy_tau = [0.0; 2 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];
            let chunk_sigma = &sigma[offset * s_channels..(offset + chunk_np) * s_channels];

            for (weight, comp) in &self.components {
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        lda.eval_exc_vxc(chunk_np, chunk_rho, opt_z, opt_vr);
                        buf_vsigma[..chunk_np * s_channels].fill(0.0);
                    }
                    FunctionalInstance::Gga(gga) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        let opt_vs = if vsigma.is_some() { Some(&mut buf_vsigma[..chunk_np * s_channels]) } else { None };
                        gga.eval_exc_vxc(chunk_np, chunk_rho, chunk_sigma, opt_z, opt_vr, opt_vs);
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        let opt_vs = if vsigma.is_some() { Some(&mut buf_vsigma[..chunk_np * s_channels]) } else { None };
                        mgga.eval_exc_vxc(
                            chunk_np,
                            chunk_rho,
                            chunk_sigma,
                            None,
                            &dummy_tau[..chunk_np * channels],
                            opt_z,
                            opt_vr,
                            opt_vs,
                            None,
                            None,
                        );
                    }
                }

                if let Some(ref mut z) = zk {
                    for i in 0..chunk_np {
                        z[offset + i] += weight * buf_zk[i];
                    }
                }
                if let Some(ref mut vr) = vrho {
                    for i in 0..chunk_np * channels {
                        vr[offset * channels + i] += weight * buf_vrho[i];
                    }
                }
                if let Some(ref mut vs) = vsigma {
                    for i in 0..chunk_np * s_channels {
                        vs[offset * s_channels + i] += weight * buf_vsigma[i];
                    }
                }
            }
            offset += chunk_np;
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
        let channels = self.spin.channels();
        let s_channels = self.spin.sigma_channels();
        let r2_ch = self.spin.v2rho2_channels();
        let rs_ch = match self.spin {
            Spin::Unpolarized => 1,
            Spin::Polarized => 6,
        };
        let s2_ch = match self.spin {
            Spin::Unpolarized => 1,
            Spin::Polarized => 6,
        };

        if let Some(ref mut r) = v2rho2 {
            r[..np * r2_ch].fill(0.0);
        }
        if let Some(ref mut rs) = v2rhosigma {
            rs[..np * rs_ch].fill(0.0);
        }
        if let Some(ref mut s) = v2sigma2 {
            s[..np * s2_ch].fill(0.0);
        }

        let mut buf_r2 = [0.0; 3 * CHUNK_SIZE];
        let mut buf_rs = [0.0; 6 * CHUNK_SIZE];
        let mut buf_s2 = [0.0; 6 * CHUNK_SIZE];
        let dummy_tau = [0.0; 2 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];
            let chunk_sigma = &sigma[offset * s_channels..(offset + chunk_np) * s_channels];

            for (weight, comp) in &self.components {
                let mut has_rs_s2 = false;
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        if v2rho2.is_some() {
                            lda.eval_fxc(chunk_np, chunk_rho, &mut buf_r2[..chunk_np * r2_ch]);
                        }
                    }
                    FunctionalInstance::Gga(gga) => {
                        has_rs_s2 = true;
                        let opt_r2 = if v2rho2.is_some() {
                            Some(&mut buf_r2[..chunk_np * r2_ch])
                        } else {
                            None
                        };
                        let opt_rs = if v2rhosigma.is_some() {
                            Some(&mut buf_rs[..chunk_np * rs_ch])
                        } else {
                            None
                        };
                        let opt_s2 = if v2sigma2.is_some() {
                            Some(&mut buf_s2[..chunk_np * s2_ch])
                        } else {
                            None
                        };
                        gga.eval_fxc(chunk_np, chunk_rho, chunk_sigma, opt_r2, opt_rs, opt_s2);
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        has_rs_s2 = true;
                        let opt_r2 = if v2rho2.is_some() {
                            Some(&mut buf_r2[..chunk_np * r2_ch])
                        } else {
                            None
                        };
                        let opt_rs = if v2rhosigma.is_some() {
                            Some(&mut buf_rs[..chunk_np * rs_ch])
                        } else {
                            None
                        };
                        let opt_s2 = if v2sigma2.is_some() {
                            Some(&mut buf_s2[..chunk_np * s2_ch])
                        } else {
                            None
                        };
                        mgga.eval_fxc(
                            chunk_np,
                            chunk_rho,
                            chunk_sigma,
                            None,
                            &dummy_tau[..chunk_np * channels],
                            crate::traits::MggaFxcOut {
                                v2rho2: opt_r2,
                                v2rhosigma: opt_rs,
                                v2sigma2: opt_s2,
                                ..Default::default()
                            },
                        );
                    }
                }

                if let Some(ref mut out) = v2rho2 {
                    for i in 0..chunk_np * r2_ch {
                        out[offset * r2_ch + i] += weight * buf_r2[i];
                    }
                }
                if has_rs_s2 {
                    if let Some(ref mut out) = v2rhosigma {
                        for i in 0..chunk_np * rs_ch {
                            out[offset * rs_ch + i] += weight * buf_rs[i];
                        }
                    }
                    if let Some(ref mut out) = v2sigma2 {
                        for i in 0..chunk_np * s2_ch {
                            out[offset * s2_ch + i] += weight * buf_s2[i];
                        }
                    }
                }
            }
            offset += chunk_np;
        }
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
        zk[..np].fill(0.0);
        let channels = self.spin.channels();
        let s_channels = self.spin.sigma_channels();
        let mut buf_zk = [0.0; CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];
            let chunk_sigma = &sigma[offset * s_channels..(offset + chunk_np) * s_channels];
            let chunk_lapl = lapl.map(|l| &l[offset * channels..(offset + chunk_np) * channels]);
            let chunk_tau = &tau[offset * channels..(offset + chunk_np) * channels];

            for (weight, comp) in &self.components {
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        lda.eval_exc(chunk_np, chunk_rho, &mut buf_zk[..chunk_np]);
                    }
                    FunctionalInstance::Gga(gga) => {
                        gga.eval_exc(chunk_np, chunk_rho, chunk_sigma, &mut buf_zk[..chunk_np]);
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        mgga.eval_exc(chunk_np, chunk_rho, chunk_sigma, chunk_lapl, chunk_tau, &mut buf_zk[..chunk_np]);
                    }
                }
                for i in 0..chunk_np {
                    zk[offset + i] += weight * buf_zk[i];
                }
            }
            offset += chunk_np;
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
        if let Some(ref mut z) = zk {
            z[..np].fill(0.0);
        }
        let channels = self.spin.channels();
        let s_channels = self.spin.sigma_channels();
        if let Some(ref mut vr) = vrho {
            vr[..np * channels].fill(0.0);
        }
        if let Some(ref mut vs) = vsigma {
            vs[..np * s_channels].fill(0.0);
        }
        if let Some(ref mut vl) = vlapl {
            vl[..np * channels].fill(0.0);
        }
        if let Some(ref mut vt) = vtau {
            vt[..np * channels].fill(0.0);
        }

        let mut buf_zk = [0.0; CHUNK_SIZE];
        let mut buf_vrho = [0.0; 2 * CHUNK_SIZE];
        let mut buf_vsigma = [0.0; 3 * CHUNK_SIZE];
        let mut buf_vlapl = [0.0; 2 * CHUNK_SIZE];
        let mut buf_vtau = [0.0; 2 * CHUNK_SIZE];

        let mut offset = 0;
        while offset < np {
            let chunk_np = (np - offset).min(CHUNK_SIZE);
            let chunk_rho = &rho[offset * channels..(offset + chunk_np) * channels];
            let chunk_sigma = &sigma[offset * s_channels..(offset + chunk_np) * s_channels];
            let chunk_lapl = lapl.map(|l| &l[offset * channels..(offset + chunk_np) * channels]);
            let chunk_tau = &tau[offset * channels..(offset + chunk_np) * channels];

            for (weight, comp) in &self.components {
                match comp {
                    FunctionalInstance::Lda(lda) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        lda.eval_exc_vxc(chunk_np, chunk_rho, opt_z, opt_vr);
                        buf_vsigma[..chunk_np * s_channels].fill(0.0);
                        buf_vlapl[..chunk_np * channels].fill(0.0);
                        buf_vtau[..chunk_np * channels].fill(0.0);
                    }
                    FunctionalInstance::Gga(gga) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        let opt_vs = if vsigma.is_some() { Some(&mut buf_vsigma[..chunk_np * s_channels]) } else { None };
                        gga.eval_exc_vxc(chunk_np, chunk_rho, chunk_sigma, opt_z, opt_vr, opt_vs);
                        buf_vlapl[..chunk_np * channels].fill(0.0);
                        buf_vtau[..chunk_np * channels].fill(0.0);
                    }
                    FunctionalInstance::Mgga(mgga) => {
                        let opt_z = if zk.is_some() { Some(&mut buf_zk[..chunk_np]) } else { None };
                        let opt_vr = if vrho.is_some() { Some(&mut buf_vrho[..chunk_np * channels]) } else { None };
                        let opt_vs = if vsigma.is_some() { Some(&mut buf_vsigma[..chunk_np * s_channels]) } else { None };
                        let opt_vl = if vlapl.is_some() { Some(&mut buf_vlapl[..chunk_np * channels]) } else { None };
                        let opt_vt = if vtau.is_some() { Some(&mut buf_vtau[..chunk_np * channels]) } else { None };
                        mgga.eval_exc_vxc(
                            chunk_np,
                            chunk_rho,
                            chunk_sigma,
                            chunk_lapl,
                            chunk_tau,
                            opt_z,
                            opt_vr,
                            opt_vs,
                            opt_vl,
                            opt_vt,
                        );
                    }
                }

                if let Some(ref mut z) = zk {
                    for i in 0..chunk_np {
                        z[offset + i] += weight * buf_zk[i];
                    }
                }
                if let Some(ref mut vr) = vrho {
                    for i in 0..chunk_np * channels {
                        vr[offset * channels + i] += weight * buf_vrho[i];
                    }
                }
                if let Some(ref mut vs) = vsigma {
                    for i in 0..chunk_np * s_channels {
                        vs[offset * s_channels + i] += weight * buf_vsigma[i];
                    }
                }
                if let Some(ref mut vl) = vlapl {
                    for i in 0..chunk_np * channels {
                        vl[offset * channels + i] += weight * buf_vlapl[i];
                    }
                }
                if let Some(ref mut vt) = vtau {
                    for i in 0..chunk_np * channels {
                        vt[offset * channels + i] += weight * buf_vtau[i];
                    }
                }
            }
            offset += chunk_np;
        }
    }
}
