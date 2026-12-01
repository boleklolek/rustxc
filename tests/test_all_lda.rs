//! Verifies 100% coverage of all LibXC 7.1.2 LDA and HybLda functionals.

use rustxc::catalog_generated::ALL_FUNCTIONALS;
use rustxc::registry::{create_functional, FunctionalInstance};
use rustxc::types::{Family, Spin};

#[test]
fn test_all_lda_functionals_instantiate_and_evaluate() {
    let lda_entries: Vec<_> = ALL_FUNCTIONALS
        .iter()
        .filter(|f| matches!(f.family, Family::Lda | Family::HybLda))
        .collect();

    assert_eq!(
        lda_entries.len(),
        82,
        "Expected all 82 LibXC 7.1.2 LDA/HybLda catalog entries"
    );

    let rho_u = [0.25, 0.03, 1.7];
    let rho_p = [0.3, 0.1, 0.02, 0.01];

    for entry in &lda_entries {
        for spin in [Spin::Unpolarized, Spin::Polarized] {
            let inst = create_functional(entry.id, spin).unwrap_or_else(|| {
                panic!(
                    "LDA functional {} ({}) failed to instantiate for {:?}",
                    entry.id, entry.codename, spin
                )
            });

            let f = match inst {
                FunctionalInstance::Lda(f) => f,
                _ => panic!("Expected LDA instance for {} ({})", entry.id, entry.codename),
            };

            match spin {
                Spin::Unpolarized => {
                    let mut zk = [0.0_f64; 3];
                    let mut vrho = [0.0_f64; 3];
                    f.eval_exc_vxc(3, &rho_u, Some(&mut zk), Some(&mut vrho));
                    for i in 0..3 {
                        assert!(
                            zk[i].is_finite() && vrho[i].is_finite(),
                            "Non-finite output for {} ({}) unpolarized at {}: zk={}, vrho={}",
                            entry.id, entry.codename, i, zk[i], vrho[i]
                        );
                    }
                }
                Spin::Polarized => {
                    let mut zk = [0.0_f64; 2];
                    let mut vrho = [0.0_f64; 4];
                    f.eval_exc_vxc(2, &rho_p, Some(&mut zk), Some(&mut vrho));
                    for i in 0..2 {
                        assert!(
                            zk[i].is_finite()
                                && vrho[2 * i].is_finite()
                                && vrho[2 * i + 1].is_finite(),
                            "Non-finite output for {} ({}) polarized at {}: zk={}, vrho=({}, {})",
                            entry.id, entry.codename, i, zk[i], vrho[2 * i], vrho[2 * i + 1]
                        );
                    }
                }
            }
        }
    }
}
