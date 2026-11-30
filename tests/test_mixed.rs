use approx::assert_relative_eq;
use rustxc::registry::{create_functional, ids, FunctionalInstance};
use rustxc::types::Spin;

#[test]
fn test_mixed_pbe_full_xc() {
    // ID 65: XC_GGA_XC_OPBE_D = 1.0 * XC_GGA_X_PBE + 1.0 * XC_GGA_C_PBE
    let func = create_functional(ids::XC_GGA_XC_OPBE_D, Spin::Unpolarized)
        .expect("XC_GGA_XC_OPBE_D should be instantiable as mixed functional");

    let gga = match func {
        FunctionalInstance::Gga(g) => g,
        _ => panic!("Expected GGA functional"),
    };

    assert_eq!(gga.info().id, 65);

    let rho = [0.1_f64, 0.2_f64];
    let sigma = [0.01_f64, 0.04_f64];

    let mut zk = [0.0_f64; 2];
    let mut vrho = [0.0_f64; 2];
    let mut vsigma = [0.0_f64; 2];

    gga.eval_exc_vxc(
        2,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    // Separately compute PBE_X and PBE_C
    let pbe_x = match create_functional(ids::XC_GGA_X_PBE, Spin::Unpolarized).unwrap() {
        FunctionalInstance::Gga(g) => g,
        _ => unreachable!(),
    };
    let pbe_c = match create_functional(ids::XC_GGA_C_PBE, Spin::Unpolarized).unwrap() {
        FunctionalInstance::Gga(g) => g,
        _ => unreachable!(),
    };

    let mut zk_x = [0.0_f64; 2];
    let mut vrho_x = [0.0_f64; 2];
    let mut vsigma_x = [0.0_f64; 2];
    pbe_x.eval_exc_vxc(2, &rho, &sigma, Some(&mut zk_x), Some(&mut vrho_x), Some(&mut vsigma_x));

    let mut zk_c = [0.0_f64; 2];
    let mut vrho_c = [0.0_f64; 2];
    let mut vsigma_c = [0.0_f64; 2];
    pbe_c.eval_exc_vxc(2, &rho, &sigma, Some(&mut zk_c), Some(&mut vrho_c), Some(&mut vsigma_c));

    for i in 0..2 {
        assert_relative_eq!(zk[i], zk_x[i] + zk_c[i], epsilon = 1e-12);
        assert_relative_eq!(vrho[i], vrho_x[i] + vrho_c[i], epsilon = 1e-12);
        assert_relative_eq!(vsigma[i], vsigma_x[i] + vsigma_c[i], epsilon = 1e-12);
    }
}

#[test]
fn test_mixed_tpss_full_xc() {
    // ID 64: XC_MGGA_XC_OTPSS_D = 1.0 * XC_MGGA_X_TPSS + 1.0 * XC_MGGA_C_TPSS
    let func = create_functional(ids::XC_MGGA_XC_OTPSS_D, Spin::Unpolarized)
        .expect("XC_MGGA_XC_OTPSS_D should be instantiable as mixed functional");

    let mgga = match func {
        FunctionalInstance::Mgga(m) => m,
        _ => panic!("Expected MGGA functional"),
    };

    assert_eq!(mgga.info().id, 64);

    let rho = [0.1_f64, 0.2_f64];
    let sigma = [0.01_f64, 0.04_f64];
    let lapl = [0.0_f64, 0.0_f64];
    let tau = [0.15_f64, 0.35_f64];

    let mut zk = [0.0_f64; 2];
    let mut vrho = [0.0_f64; 2];
    let mut vsigma = [0.0_f64; 2];
    let mut vlapl = [0.0_f64; 2];
    let mut vtau = [0.0_f64; 2];

    mgga.eval_exc_vxc(
        2,
        &rho,
        &sigma,
        Some(&lapl),
        &tau,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
        Some(&mut vlapl),
        Some(&mut vtau),
    );

    for i in 0..2 {
        assert!(zk[i].is_finite());
        assert!(zk[i] < 0.0);
        assert!(vrho[i].is_finite());
        assert!(vsigma[i].is_finite());
        assert!(vtau[i].is_finite());
    }
}

#[test]
fn test_mixed_newly_unlocked_hybrids() {
    let hybrid_ids = [
        ids::XC_HYB_GGA_XC_B3PW91,
        ids::XC_HYB_GGA_XC_B3P86,
        ids::XC_HYB_GGA_XC_O3LYP,
        ids::XC_HYB_GGA_XC_MPW1K,
        ids::XC_HYB_GGA_XC_MPW1PW,
        ids::XC_HYB_GGA_XC_MPW3LYP,
        ids::XC_HYB_GGA_XC_MPW3PW,
    ];

    let rho = [0.15_f64, 0.45_f64];
    let sigma = [0.03_f64, 0.12_f64];

    for &id in &hybrid_ids {
        let func = create_functional(id, Spin::Unpolarized)
            .unwrap_or_else(|| panic!("Hybrid ID {} should be instantiable", id));

        let gga = match func {
            FunctionalInstance::Gga(g) => g,
            _ => panic!("Expected GGA functional for ID {}", id),
        };

        assert_eq!(gga.info().id, id);

        let mut zk = [0.0_f64; 2];
        let mut vrho = [0.0_f64; 2];
        let mut vsigma = [0.0_f64; 2];

        gga.eval_exc_vxc(
            2,
            &rho,
            &sigma,
            Some(&mut zk),
            Some(&mut vrho),
            Some(&mut vsigma),
        );

        for i in 0..2 {
            assert!(zk[i].is_finite(), "zk finite for ID {}", id);
            assert!(zk[i] < 0.0, "zk negative for ID {}", id);
            assert!(vrho[i].is_finite(), "vrho finite for ID {}", id);
            assert!(vsigma[i].is_finite(), "vsigma finite for ID {}", id);
        }
    }
}
