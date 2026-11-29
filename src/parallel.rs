//! Parallel grid evaluation routines using Rayon

#[cfg(feature = "parallel")]
use rayon::prelude::*;

use crate::traits::{GgaFunctional, LdaFunctional};

/// Chunk size for parallel grid batching (optimized for L1/L2 cache locality)
pub const DEFAULT_CHUNK_SIZE: usize = 4096;

#[cfg(feature = "parallel")]
pub fn par_eval_lda_exc_vxc<F: LdaFunctional + ?Sized>(
    func: &F,
    np: usize,
    rho: &[f64],
    mut zk: Option<&mut [f64]>,
    mut vrho: Option<&mut [f64]>,
) {
    let spin = func.spin();
    let channels = spin.channels();

    assert!(rho.len() >= np * channels);
    if let Some(ref z) = zk {
        assert!(z.len() >= np);
    }
    if let Some(ref v) = vrho {
        assert!(v.len() >= np * channels);
    }

    if np < DEFAULT_CHUNK_SIZE {
        func.eval_exc_vxc(np, rho, zk, vrho);
        return;
    }

    let (zk_slices, vrho_slices): (Option<Vec<&mut [f64]>>, Option<Vec<&mut [f64]>>) = match (&mut zk, &mut vrho) {
        (Some(z), Some(v)) => {
            let z_chunks: Vec<&mut [f64]> = z[..np].chunks_mut(DEFAULT_CHUNK_SIZE).collect();
            let v_chunks: Vec<&mut [f64]> = v[..np * channels].chunks_mut(DEFAULT_CHUNK_SIZE * channels).collect();
            (Some(z_chunks), Some(v_chunks))
        }
        (Some(z), None) => {
            let z_chunks: Vec<&mut [f64]> = z[..np].chunks_mut(DEFAULT_CHUNK_SIZE).collect();
            (Some(z_chunks), None)
        }
        (None, Some(v)) => {
            let v_chunks: Vec<&mut [f64]> = v[..np * channels].chunks_mut(DEFAULT_CHUNK_SIZE * channels).collect();
            (None, Some(v_chunks))
        }
        (None, None) => return,
    };

    let rho_chunks: Vec<&[f64]> = rho[..np * channels].chunks(DEFAULT_CHUNK_SIZE * channels).collect();
    let num_chunks = rho_chunks.len();

    (0..num_chunks).into_par_iter().for_each(|idx| {
        let chunk_rho = rho_chunks[idx];
        let chunk_np = chunk_rho.len() / channels;

        unsafe {
            let z_ptr = zk_slices.as_ref().map(|s| {
                let slice = &s[idx];
                std::slice::from_raw_parts_mut(slice.as_ptr() as *mut f64, slice.len())
            });
            let v_ptr = vrho_slices.as_ref().map(|s| {
                let slice = &s[idx];
                std::slice::from_raw_parts_mut(slice.as_ptr() as *mut f64, slice.len())
            });

            func.eval_exc_vxc(chunk_np, chunk_rho, z_ptr, v_ptr);
        }
    });
}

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

    assert!(rho.len() >= np * channels);
    assert!(sigma.len() >= np * sigma_channels);

    if np < DEFAULT_CHUNK_SIZE {
        func.eval_exc_vxc(np, rho, sigma, zk, vrho, vsigma);
        return;
    }

    let zk_slices: Option<Vec<&mut [f64]>> = zk.as_mut().map(|z| z[..np].chunks_mut(DEFAULT_CHUNK_SIZE).collect());
    let vrho_slices: Option<Vec<&mut [f64]>> = vrho.as_mut().map(|v| v[..np * channels].chunks_mut(DEFAULT_CHUNK_SIZE * channels).collect());
    let vsigma_slices: Option<Vec<&mut [f64]>> = vsigma.as_mut().map(|s| s[..np * sigma_channels].chunks_mut(DEFAULT_CHUNK_SIZE * sigma_channels).collect());

    let rho_chunks: Vec<&[f64]> = rho[..np * channels].chunks(DEFAULT_CHUNK_SIZE * channels).collect();
    let sigma_chunks: Vec<&[f64]> = sigma[..np * sigma_channels].chunks(DEFAULT_CHUNK_SIZE * sigma_channels).collect();
    let num_chunks = rho_chunks.len();

    (0..num_chunks).into_par_iter().for_each(|idx| {
        let chunk_rho = rho_chunks[idx];
        let chunk_sigma = sigma_chunks[idx];
        let chunk_np = chunk_rho.len() / channels;

        unsafe {
            let z_ptr = zk_slices.as_ref().map(|s| {
                let slice = &s[idx];
                std::slice::from_raw_parts_mut(slice.as_ptr() as *mut f64, slice.len())
            });
            let vr_ptr = vrho_slices.as_ref().map(|s| {
                let slice = &s[idx];
                std::slice::from_raw_parts_mut(slice.as_ptr() as *mut f64, slice.len())
            });
            let vs_ptr = vsigma_slices.as_ref().map(|s| {
                let slice = &s[idx];
                std::slice::from_raw_parts_mut(slice.as_ptr() as *mut f64, slice.len())
            });

            func.eval_exc_vxc(chunk_np, chunk_rho, chunk_sigma, z_ptr, vr_ptr, vs_ptr);
        }
    });
}
