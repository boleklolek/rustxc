//! Verifies 100% coverage of all LibXC 7.1.2 GGA and HybGga functionals.

use rustxc::catalog_generated::ALL_FUNCTIONALS;
use rustxc::registry::{create_functional, FunctionalInstance};
use rustxc::types::{Family, Spin};

#[test]
fn test_all_gga_functionals_instantiate_and_evaluate() {
    let gga_entries: Vec<_> = ALL_FUNCTIONALS
        .iter()
        .filter(|f| matches!(f.family, Family::Gga | Family::HybGga))
        .collect();

    assert!(
        gga_entries.len() >= 378,
        "Expected at least 378 GGA/HybGga catalog entries, found {}",
        gga_entries.len()
    );

    let rho_u = [0.25, 0.03, 1.7];
    let sigma_u = [0.08, 0.002, 0.9];
    let rho_p = [0.3, 0.1, 0.02, 0.01];
    let sigma_p = [0.05, 0.02, 0.04, 0.001, 0.0002, 0.0007];

    for entry in &gga_entries {
        for spin in [Spin::Unpolarized, Spin::Polarized] {
            let inst = create_functional(entry.id, spin).unwrap_or_else(|| {
                panic!(
                    "GGA functional {} ({}) failed to instantiate for {:?}",
                    entry.id, entry.codename, spin
                )
            });

            match inst {
                FunctionalInstance::Lda(f) => match spin {
                    Spin::Unpolarized => {
                        let mut zk = [0.0_f64; 3];
                        let mut vrho = [0.0_f64; 3];
                        f.eval_exc_vxc(3, &rho_u, Some(&mut zk), Some(&mut vrho));
                        for i in 0..3 {
                            assert!(zk[i].is_finite() && vrho[i].is_finite());
                        }
                    }
                    Spin::Polarized => {
                        let mut zk = [0.0_f64; 2];
                        let mut vrho = [0.0_f64; 4];
                        f.eval_exc_vxc(2, &rho_p, Some(&mut zk), Some(&mut vrho));
                        for i in 0..2 {
                            assert!(zk[i].is_finite() && vrho[2 * i].is_finite() && vrho[2 * i + 1].is_finite());
                        }
                    }
                },
                FunctionalInstance::Gga(f) => match spin {
                    Spin::Unpolarized => {
                        let mut zk = [0.0_f64; 3];
                        let mut vrho = [0.0_f64; 3];
                        let mut vsigma = [0.0_f64; 3];
                        f.eval_exc_vxc(3, &rho_u, &sigma_u, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
                        for i in 0..3 {
                            assert!(
                                zk[i].is_finite() && vrho[i].is_finite() && vsigma[i].is_finite(),
                                "Non-finite output for {} ({}) unpolarized at {}: zk={}, vrho={}, vsigma={}",
                                entry.id, entry.codename, i, zk[i], vrho[i], vsigma[i]
                            );
                        }
                    }
                    Spin::Polarized => {
                        let mut zk = [0.0_f64; 2];
                        let mut vrho = [0.0_f64; 4];
                        let mut vsigma = [0.0_f64; 6];
                        f.eval_exc_vxc(2, &rho_p, &sigma_p, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
                        for i in 0..2 {
                            assert!(
                                zk[i].is_finite()
                                    && vrho[2 * i].is_finite()
                                    && vrho[2 * i + 1].is_finite()
                                    && vsigma[3 * i].is_finite()
                                    && vsigma[3 * i + 1].is_finite()
                                    && vsigma[3 * i + 2].is_finite(),
                                "Non-finite output for {} ({}) polarized at {}",
                                entry.id, entry.codename, i
                            );
                        }
                    }
                },
                _ => panic!("Unexpected MGGA instance for {} ({})", entry.id, entry.codename),
            }
        }
    }
}
