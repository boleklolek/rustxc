//! Parallel grid evaluation routines using Rayon.
//!
//! Provides high-throughput, 100% safe parallel evaluation across DFT density grids,
//! optimized for L1/L2 cache lines with zero heap allocations in the parallel hot loop.

#[cfg(feature = "parallel")]
use rayon::prelude::*;

#[cfg(feature = "parallel")]
use crate::traits::{GgaFunctional, LdaFunctional, MggaFunctional};

/// Chunk size for parallel grid batching (optimized for L1/L2 cache locality)
pub const DEFAULT_CHUNK_SIZE: usize = 4096;

/// Parallel evaluation of LDA functional (energy and/or potential)
#[cfg(feature = "parallel")]
pub fn par_eval_lda_exc_vxc<F: LdaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    zk: Option<&mut [f64]>,
    vrho: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let channels = spin.channels();

    assert!(rho.len() >= np * channels, "rho slice too small");
    if let Some(ref z) = zk {
        assert!(z.len() >= np, "zk slice too small");
    }
    if let Some(ref v) = vrho {
        assert!(v.len() >= np * channels, "vrho slice too small");
    }

    if np < DEFAULT_CHUNK_SIZE {
        func.eval_exc_vxc(np, rho, zk, vrho);
        return;
    }

    let rho_slice = &rho[..np * channels];

    match (zk, vrho) {
        (Some(z), Some(v)) => {
            z[..np]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE)
                .zip(v[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .for_each(|((zc, vc), rc)| {
                    let chunk_np = zc.len();
                    func.eval_exc_vxc(chunk_np, rc, Some(zc), Some(vc));
                });
        }
        (Some(z), None) => {
            z[..np]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE)
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .for_each(|(zc, rc)| {
                    let chunk_np = zc.len();
                    func.eval_exc_vxc(chunk_np, rc, Some(zc), None);
                });
        }
        (None, Some(v)) => {
            v[..np * channels]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE * channels)
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .for_each(|(vc, rc)| {
                    let chunk_np = rc.len() / channels;
                    func.eval_exc_vxc(chunk_np, rc, None, Some(vc));
                });
        }
        (None, None) => {}
    }
}

/// Parallel evaluation of GGA functional
#[cfg(feature = "parallel")]
pub fn par_eval_gga_exc_vxc<F: GgaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
    mut vsigma: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let channels = spin.channels();
    let sigma_channels = spin.sigma_channels();

    assert!(rho.len() >= np * channels, "rho slice too small");
    assert!(sigma.len() >= np * sigma_channels, "sigma slice too small");
    if let Some(ref z) = zk {
        assert!(z.len() >= np, "zk slice too small");
    }
    if let Some(ref vr) = vrho {
        assert!(vr.len() >= np * channels, "vrho slice too small");
    }
    if let Some(ref vs) = vsigma {
        assert!(vs.len() >= np * sigma_channels, "vsigma slice too small");
    }

    if np < DEFAULT_CHUNK_SIZE {
        func.eval_exc_vxc(np, rho, sigma, zk, vrho, vsigma);
        return;
    }

    let rho_slice = &rho[..np * channels];
    let sigma_slice = &sigma[..np * sigma_channels];

    match (zk.as_deref_mut(), vrho.as_deref_mut(), vsigma.as_deref_mut()) {
        (Some(z), Some(vr), Some(vs)) => {
            z[..np]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE)
                .zip(vr[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
                .zip(vs[..np * sigma_channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * sigma_channels))
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .zip(sigma_slice.par_chunks(DEFAULT_CHUNK_SIZE * sigma_channels))
                .for_each(|((((zc, vrc), vsc), rc), sc)| {
                    let chunk_np = zc.len();
                    func.eval_exc_vxc(chunk_np, rc, sc, Some(zc), Some(vrc), Some(vsc));
                });
        }
        (None, Some(vr), Some(vs)) => {
            vr[..np * channels]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE * channels)
                .zip(vs[..np * sigma_channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * sigma_channels))
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .zip(sigma_slice.par_chunks(DEFAULT_CHUNK_SIZE * sigma_channels))
                .for_each(|(((vrc, vsc), rc), sc)| {
                    let chunk_np = rc.len() / channels;
                    func.eval_exc_vxc(chunk_np, rc, sc, None, Some(vrc), Some(vsc));
                });
        }
        (Some(z), None, None) => {
            z[..np]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE)
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .zip(sigma_slice.par_chunks(DEFAULT_CHUNK_SIZE * sigma_channels))
                .for_each(|((zc, rc), sc)| {
                    let chunk_np = zc.len();
                    func.eval_exc_vxc(chunk_np, rc, sc, Some(zc), None, None);
                });
        }
        (Some(z), Some(vr), None) => {
            z[..np]
                .par_chunks_mut(DEFAULT_CHUNK_SIZE)
                .zip(vr[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
                .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
                .zip(sigma_slice.par_chunks(DEFAULT_CHUNK_SIZE * sigma_channels))
                .for_each(|(((zc, vrc), rc), sc)| {
                    let chunk_np = zc.len();
                    func.eval_exc_vxc(chunk_np, rc, sc, Some(zc), Some(vrc), None);
                });
        }
        _ => {
            // Fallback for any other partial option combination
            func.eval_exc_vxc(np, rho, sigma, zk, vrho, vsigma);
        }
    }
}

/// Parallel evaluation of meta-GGA functional
#[cfg(feature = "parallel")]
pub fn par_eval_mgga_exc_vxc<F: MggaFunctional + ?Sized>(
    func: &F,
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
    let spin = func.spin();
    let channels = spin.channels();
    let sigma_channels = spin.sigma_channels();

    assert!(rho.len() >= np * channels, "rho slice too small");
    assert!(sigma.len() >= np * sigma_channels, "sigma slice too small");
    assert!(tau.len() >= np * channels, "tau slice too small");

    if np < DEFAULT_CHUNK_SIZE {
        func.eval_exc_vxc(np, rho, sigma, lapl, tau, zk, vrho, vsigma, vlapl, vtau);
        return;
    }

    let rho_slice = &rho[..np * channels];
    let sigma_slice = &sigma[..np * sigma_channels];
    let tau_slice = &tau[..np * channels];

    // Parallel path with Laplacian input and/or output
    if let (Some(l_in), Some(z), Some(vr), Some(vs), Some(vl), Some(vt)) = (
        lapl,
        zk.as_deref_mut(),
        vrho.as_deref_mut(),
        vsigma.as_deref_mut(),
        vlapl.as_deref_mut(),
        vtau.as_deref_mut(),
    ) {
        let lapl_slice = &l_in[..np * channels];
        z[..np]
            .par_chunks_mut(DEFAULT_CHUNK_SIZE)
            .zip(vr[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
            .zip(vs[..np * sigma_channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * sigma_channels))
            .zip(vl[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
            .zip(vt[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
            .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
            .zip(sigma_slice.par_chunks(DEFAULT_CHUNK_SIZE * sigma_channels))
            .zip(lapl_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
            .zip(tau_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
            .for_each(|((((((((zc, vrc), vsc), vlc), vtc), rc), sc), lc), tc)| {
                let chunk_np = zc.len();
                func.eval_exc_vxc(
                    chunk_np,
                    rc,
                    sc,
                    Some(lc),
                    tc,
                    Some(zc),
                    Some(vrc),
                    Some(vsc),
                    Some(vlc),
                    Some(vtc),
                );
            });
        return;
    }

    // Standard case without Laplacian: zk + vrho + vsigma + vtau
    if lapl.is_none()
        && vlapl.is_none()
        && let (Some(z), Some(vr), Some(vs), Some(vt)) = (
            zk.as_deref_mut(),
            vrho.as_deref_mut(),
            vsigma.as_deref_mut(),
            vtau.as_deref_mut(),
        )
    {
        z[..np]
            .par_chunks_mut(DEFAULT_CHUNK_SIZE)
            .zip(vr[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
            .zip(vs[..np * sigma_channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * sigma_channels))
            .zip(vt[..np * channels].par_chunks_mut(DEFAULT_CHUNK_SIZE * channels))
            .zip(rho_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
            .zip(sigma_slice.par_chunks(DEFAULT_CHUNK_SIZE * sigma_channels))
            .zip(tau_slice.par_chunks(DEFAULT_CHUNK_SIZE * channels))
            .for_each(|((((((zc, vrc), vsc), vtc), rc), sc), tc)| {
                let chunk_np = zc.len();
                func.eval_exc_vxc(
                    chunk_np,
                    rc,
                    sc,
                    None,
                    tc,
                    Some(zc),
                    Some(vrc),
                    Some(vsc),
                    None,
                    Some(vtc),
                );
            });
        return;
    }

    func.eval_exc_vxc(np, rho, sigma, lapl, tau, zk, vrho, vsigma, vlapl, vtau);
}

/// Parallel evaluation of LDA 2nd derivatives (`v2rho2`).
#[cfg(feature = "parallel")]
pub fn par_eval_lda_fxc<F: LdaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    v2rho2: &mut [f64],
) {
    let ch = func.spin().channels();
    let r2_ch = func.spin().v2rho2_channels();
    assert!(rho.len() >= np * ch, "rho slice too small");
    assert!(v2rho2.len() >= np * r2_ch, "v2rho2 slice too small");
    if np < DEFAULT_CHUNK_SIZE {
        func.eval_fxc(np, rho, v2rho2);
        return;
    }
    v2rho2[..np * r2_ch]
        .par_chunks_mut(DEFAULT_CHUNK_SIZE * r2_ch)
        .zip(rho[..np * ch].par_chunks(DEFAULT_CHUNK_SIZE * ch))
        .for_each(|(out_c, rho_c)| {
            func.eval_fxc(rho_c.len() / ch, rho_c, out_c);
        });
}

/// Parallel evaluation of GGA 2nd derivatives (`v2rho2`, `v2rhosigma`, `v2sigma2`).
#[cfg(feature = "parallel")]
pub fn par_eval_gga_fxc<F: GgaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    mut v2rho2: Option<&mut [f64]>,
    mut v2rhosigma: Option<&mut [f64]>,
    mut v2sigma2: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let ch = spin.channels();
    let sch = spin.sigma_channels();
    let r2_ch = spin.v2rho2_channels();
    let rs_ch = if spin == crate::types::Spin::Polarized { 6 } else { 1 };
    assert!(rho.len() >= np * ch, "rho slice too small");
    assert!(sigma.len() >= np * sch, "sigma slice too small");
    if np < DEFAULT_CHUNK_SIZE {
        func.eval_fxc(np, rho, sigma, v2rho2, v2rhosigma, v2sigma2);
        return;
    }
    if let (Some(r2), Some(rs), Some(s2)) = (
        v2rho2.as_deref_mut(),
        v2rhosigma.as_deref_mut(),
        v2sigma2.as_deref_mut(),
    ) {
        r2[..np * r2_ch]
            .par_chunks_mut(DEFAULT_CHUNK_SIZE * r2_ch)
            .zip(rs[..np * rs_ch].par_chunks_mut(DEFAULT_CHUNK_SIZE * rs_ch))
            .zip(s2[..np * rs_ch].par_chunks_mut(DEFAULT_CHUNK_SIZE * rs_ch))
            .zip(rho[..np * ch].par_chunks(DEFAULT_CHUNK_SIZE * ch))
            .zip(sigma[..np * sch].par_chunks(DEFAULT_CHUNK_SIZE * sch))
            .for_each(|((((r2c, rsc), s2c), rc), sc)| {
                let chunk_np = rc.len() / ch;
                func.eval_fxc(chunk_np, rc, sc, Some(r2c), Some(rsc), Some(s2c));
            });
        return;
    }
    func.eval_fxc(np, rho, sigma, v2rho2, v2rhosigma, v2sigma2);
}

/// Parallel evaluation of Meta-GGA 2nd derivatives (standard `rho/sigma/tau` outputs without Laplacian).
#[cfg(feature = "parallel")]
pub fn par_eval_mgga_fxc<F: MggaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    sigma: &[f64],
    lapl: Option<&[f64]>,
    tau: &[f64],
    mut out: crate::traits::MggaFxcOut<'_>,
) {
    let spin = func.spin();
    let ch = spin.channels();
    let sch = spin.sigma_channels();
    let c3 = spin.v2rho2_channels();
    let c4 = if spin == crate::types::Spin::Polarized { 4 } else { 1 };
    let c6 = if spin == crate::types::Spin::Polarized { 6 } else { 1 };
    if np < DEFAULT_CHUNK_SIZE || lapl.is_some() {
        func.eval_fxc(np, rho, sigma, lapl, tau, out);
        return;
    }
    if let (Some(r2), Some(rs), Some(rt), Some(s2), Some(st), Some(t2)) = (
        out.v2rho2.as_deref_mut(),
        out.v2rhosigma.as_deref_mut(),
        out.v2rhotau.as_deref_mut(),
        out.v2sigma2.as_deref_mut(),
        out.v2sigmatau.as_deref_mut(),
        out.v2tau2.as_deref_mut(),
    ) {
        r2[..np * c3]
            .par_chunks_mut(DEFAULT_CHUNK_SIZE * c3)
            .zip(rs[..np * c6].par_chunks_mut(DEFAULT_CHUNK_SIZE * c6))
            .zip(rt[..np * c4].par_chunks_mut(DEFAULT_CHUNK_SIZE * c4))
            .zip(s2[..np * c6].par_chunks_mut(DEFAULT_CHUNK_SIZE * c6))
            .zip(st[..np * c6].par_chunks_mut(DEFAULT_CHUNK_SIZE * c6))
            .zip(t2[..np * c3].par_chunks_mut(DEFAULT_CHUNK_SIZE * c3))
            .zip(rho[..np * ch].par_chunks(DEFAULT_CHUNK_SIZE * ch))
            .zip(sigma[..np * sch].par_chunks(DEFAULT_CHUNK_SIZE * sch))
            .zip(tau[..np * ch].par_chunks(DEFAULT_CHUNK_SIZE * ch))
            .for_each(|((((((((r2c, rsc), rtc), s2c), stc), t2c), rc), sc), tc)| {
                let chunk_np = rc.len() / ch;
                func.eval_fxc(
                    chunk_np,
                    rc,
                    sc,
                    None,
                    tc,
                    crate::traits::MggaFxcOut {
                        v2rho2: Some(r2c),
                        v2rhosigma: Some(rsc),
                        v2rhotau: Some(rtc),
                        v2sigma2: Some(s2c),
                        v2sigmatau: Some(stc),
                        v2tau2: Some(t2c),
                        ..Default::default()
                    },
                );
            });
        return;
    }
    func.eval_fxc(np, rho, sigma, lapl, tau, out);
}
