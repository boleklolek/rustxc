//! Throughput benchmark across LDA, GGA, Hybrid-GGA, and meta-GGA functionals
//! (1-thread vs Rayon parallel on a 250,000-point DFT grid).

use std::hint::black_box;
use std::time::Instant;

use rustxc::parallel::{par_eval_gga_exc_vxc, par_eval_lda_exc_vxc, par_eval_mgga_exc_vxc};
use rustxc::prelude::*;

fn main() {
    let default_np = if cfg!(debug_assertions) { 2_000 } else { 250_000 };
    let np: usize = std::env::var("RUSTXC_BENCH_NP")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(default_np);
    let iters: usize = if cfg!(debug_assertions) { 1 } else { 5 };

    let mut rho = Vec::with_capacity(np);
    let mut sigma = Vec::with_capacity(np);
    let mut tau = Vec::with_capacity(np);
    for i in 0..np {
        let r = 0.005 + (i as f64) * 1e-5;
        let s = 0.001 + (i as f64) * 2e-6;
        let t = s / (8.0 * r) + 0.3 * (3.0 * std::f64::consts::PI * std::f64::consts::PI).powf(2.0 / 3.0) * r.powf(5.0 / 3.0) * 1.2;
        rho.push(r);
        sigma.push(s);
        tau.push(t);
    }

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];
    let mut vsigma = vec![0.0; np];
    let mut vtau = vec![0.0; np];

    println!("=== rustxc DFT Throughput Benchmark ({} points, {} iters) ===", np, iters);
    println!("{:<22} {:>14} {:>14} {:>9}", "Functional", "1-Thread", "Rayon", "Speedup");
    println!("{}", "-".repeat(63));

    let bench_ids = [
        ("LDA_X (Slater)", ids::XC_LDA_X),
        ("LDA_C_PW (PW92)", ids::XC_LDA_C_PW),
        ("GGA_X_PBE", ids::XC_GGA_X_PBE),
        ("GGA_C_PBE", ids::XC_GGA_C_PBE),
        ("HYB_GGA_XC_B3LYP", ids::XC_HYB_GGA_XC_B3LYP),
        ("MGGA_X_R2SCAN", ids::XC_MGGA_X_R2SCAN),
        ("MGGA_C_R2SCAN", ids::XC_MGGA_C_R2SCAN),
        ("HYB_MGGA_XC_WB97M_V", ids::XC_HYB_MGGA_XC_WB97M_V),
    ];

    for (label, id) in bench_ids {
        let inst = create_functional(id, Spin::Unpolarized).expect("functional exists");
        match inst {
            FunctionalInstance::Lda(f) => {
                // Warmup
                f.eval_exc_vxc(np, &rho, Some(&mut zk), Some(&mut vrho));
                let t0 = Instant::now();
                for _ in 0..iters {
                    f.eval_exc_vxc(np, &rho, Some(&mut zk), Some(&mut vrho));
                    black_box(&zk);
                }
                let seq = t0.elapsed().as_secs_f64() / iters as f64;

                let t1 = Instant::now();
                for _ in 0..iters {
                    par_eval_lda_exc_vxc(f.as_ref(), np, &rho, Some(&mut zk), Some(&mut vrho));
                    black_box(&zk);
                }
                let par = t1.elapsed().as_secs_f64() / iters as f64;
                println!(
                    "{:<22} {:>10.2} Mp/s {:>10.2} Mp/s {:>8.2}x",
                    label,
                    (np as f64) / seq / 1e6,
                    (np as f64) / par / 1e6,
                    seq / par
                );
            }
            FunctionalInstance::Gga(f) => {
                f.eval_exc_vxc(np, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
                let t0 = Instant::now();
                for _ in 0..iters {
                    f.eval_exc_vxc(np, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
                    black_box(&zk);
                }
                let seq = t0.elapsed().as_secs_f64() / iters as f64;

                let t1 = Instant::now();
                for _ in 0..iters {
                    par_eval_gga_exc_vxc(
                        f.as_ref(),
                        np,
                        &rho,
                        &sigma,
                        Some(&mut zk),
                        Some(&mut vrho),
                        Some(&mut vsigma),
                    );
                    black_box(&zk);
                }
                let par = t1.elapsed().as_secs_f64() / iters as f64;
                println!(
                    "{:<22} {:>10.2} Mp/s {:>10.2} Mp/s {:>8.2}x",
                    label,
                    (np as f64) / seq / 1e6,
                    (np as f64) / par / 1e6,
                    seq / par
                );
            }
            FunctionalInstance::Mgga(f) => {
                f.eval_exc_vxc(
                    np,
                    &rho,
                    &sigma,
                    None,
                    &tau,
                    Some(&mut zk),
                    Some(&mut vrho),
                    Some(&mut vsigma),
                    None,
                    Some(&mut vtau),
                );
                let t0 = Instant::now();
                for _ in 0..iters {
                    f.eval_exc_vxc(
                        np,
                        &rho,
                        &sigma,
                        None,
                        &tau,
                        Some(&mut zk),
                        Some(&mut vrho),
                        Some(&mut vsigma),
                        None,
                        Some(&mut vtau),
                    );
                    black_box(&zk);
                }
                let seq = t0.elapsed().as_secs_f64() / iters as f64;

                let t1 = Instant::now();
                for _ in 0..iters {
                    par_eval_mgga_exc_vxc(
                        f.as_ref(),
                        np,
                        &rho,
                        &sigma,
                        None,
                        &tau,
                        Some(&mut zk),
                        Some(&mut vrho),
                        Some(&mut vsigma),
                        None,
                        Some(&mut vtau),
                    );
                    black_box(&zk);
                }
                let par = t1.elapsed().as_secs_f64() / iters as f64;
                println!(
                    "{:<22} {:>10.2} Mp/s {:>10.2} Mp/s {:>8.2}x",
                    label,
                    (np as f64) / seq / 1e6,
                    (np as f64) / par / 1e6,
                    seq / par
                );
            }
        }
    }
}
