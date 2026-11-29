use std::time::Instant;
use rustxc::parallel::par_eval_gga_exc_vxc;
use rustxc::prelude::*;

fn main() {
    println!("=== rustxc: LibXC in Pure Rust ===");

    // 1. Instantiation by ID
    let info = get_info(ids::XC_GGA_X_PBE).unwrap();
    println!("Loaded functional: {} [{}]", info.name, info.codename);
    println!("References: {:?}", info.references);

    // 2. Evaluation on a synthetic DFT grid
    let np = 1_000_000;
    println!("\nGenerating test grid with {} points...", np);

    let mut rho = Vec::with_capacity(np);
    let mut sigma = Vec::with_capacity(np);
    for i in 0..np {
        let r = 0.001 + (i as f64) * 0.000005;
        let s = 0.0001 + (i as f64) * 0.000002;
        rho.push(r);
        sigma.push(s);
    }

    let pbe = PbeExchange::new(Spin::Unpolarized);

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];
    let mut vsigma = vec![0.0; np];

    // Single-threaded baseline
    let start = Instant::now();
    pbe.eval_exc_vxc(
        np,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );
    let duration_seq = start.elapsed();
    println!(
        "Sequential evaluation (1 thread): {:?} ({:.2} Mpoints/s)",
        duration_seq,
        (np as f64) / duration_seq.as_secs_f64() / 1e6
    );

    // Parallel evaluation with Rayon
    let start = Instant::now();
    par_eval_gga_exc_vxc(
        &pbe,
        np,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );
    let duration_par = start.elapsed();
    println!(
        "Parallel Rayon evaluation:        {:?} ({:.2} Mpoints/s) -> Speedup: {:.2}x",
        duration_par,
        (np as f64) / duration_par.as_secs_f64() / 1e6,
        duration_seq.as_secs_f64() / duration_par.as_secs_f64()
    );

    println!("\nFirst 3 points sample:");
    for i in 0..3 {
        println!(
            "  pt {}: rho = {:.4}, sigma = {:.4} => zk = {:.6} Ha, vrho = {:.6} Ha, vsigma = {:.6}",
            i, rho[i], sigma[i], zk[i], vrho[i], vsigma[i]
        );
    }
}
