use rustxc::prelude::*;

#[test]
fn test_tpss_correlation_basic() {
    let tpss_c = TpssCorrelation::new(Spin::Unpolarized);
    assert!(tpss_c.info().codename.contains("TPSS") || tpss_c.info().name.contains("Tao"));

    let rho = [0.1_f64, 0.2_f64];
    let sigma = [0.01_f64, 0.04_f64];
    let lapl = [0.0_f64, 0.0_f64];
    let tau = [0.15_f64, 0.35_f64];

    let mut zk = [0.0_f64; 2];
    let mut vrho = [0.0_f64; 2];
    let mut vsigma = [0.0_f64; 2];
    let mut vlapl = [0.0_f64; 2];
    let mut vtau = [0.0_f64; 2];

    tpss_c.eval_exc_vxc(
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
        assert!(zk[i] < 0.0, "Correlation energy density must be negative");
        assert!(vrho[i].is_finite());
        assert!(vsigma[i].is_finite());
        assert!(vtau[i].is_finite());
    }
}

#[test]
fn test_cam_b3lyp_hybrid_basic() {
    let FunctionalInstance::Gga(cam) =
        create_functional(ids::XC_HYB_GGA_XC_CAM_B3LYP, Spin::Unpolarized)
            .expect("CAM-B3LYP functional")
    else {
        panic!("expected GGA instance for CAM-B3LYP");
    };
    assert!(cam.info().name.contains("CAM"));

    let rho = [0.2_f64, 0.5_f64];
    let sigma = [0.05_f64, 0.2_f64];

    let mut zk = [0.0_f64; 2];
    let mut vrho = [0.0_f64; 2];
    let mut vsigma = [0.0_f64; 2];

    cam.eval_exc_vxc(
        2,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    for i in 0..2 {
        assert!(zk[i].is_finite());
        assert!(zk[i] < 0.0, "XC energy density should be negative");
        assert!(vrho[i].is_finite());
        assert!(vsigma[i].is_finite());
    }
}

#[test]
fn test_vv10_correlation_basic() {
    let FunctionalInstance::Gga(vv10) =
        create_functional(ids::XC_GGA_XC_VV10, Spin::Unpolarized).expect("VV10 functional")
    else {
        panic!("expected GGA instance for VV10");
    };
    assert!(vv10.info().codename.contains("VV10"));

    let rho = [0.15_f64, 0.3_f64];
    let sigma = [0.02_f64, 0.08_f64];

    let mut zk = [0.0_f64; 2];
    let mut vrho = [0.0_f64; 2];
    let mut vsigma = [0.0_f64; 2];

    vv10.eval_exc_vxc(
        2,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    for i in 0..2 {
        assert!(zk[i].is_finite());
        assert!(vrho[i].is_finite());
        assert!(vsigma[i].is_finite());
    }
}
