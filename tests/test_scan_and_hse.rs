use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_scan_exchange_and_correlation() {
    let scan_x = ScanExchange::new(Spin::Unpolarized);
    let scan_c = ScanCorrelation::new(Spin::Unpolarized);

    let rho = [0.25];
    let sigma = [0.08];
    let tau = [0.15];

    let mut zx = [0.0];
    let mut vrx = [0.0];
    let mut vsx = [0.0];
    let mut vtx = [0.0];

    scan_x.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        None,
        &tau,
        Some(&mut zx),
        Some(&mut vrx),
        Some(&mut vsx),
        None,
        Some(&mut vtx),
    );

    assert!(zx[0] < 0.0);
    assert!(vrx[0] < 0.0);

    let mut zc = [0.0];
    let mut vrc = [0.0];
    let mut vsc = [0.0];
    let mut vtc = [0.0];

    scan_c.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        None,
        &tau,
        Some(&mut zc),
        Some(&mut vrc),
        Some(&mut vsc),
        None,
        Some(&mut vtc),
    );

    assert!(zc[0] < 0.0);
    assert!(vrc[0] < 0.0);
}

#[test]
fn test_tpss_exchange() {
    let tpss_x = TpssExchange::new(Spin::Unpolarized);
    let rho = [0.2];
    let sigma = [0.05];
    let tau = [0.1];

    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];
    let mut vtau = [0.0];

    tpss_x.eval_exc_vxc(
        1,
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

    assert!(zk[0] < 0.0);
    assert!(vrho[0] < 0.0);
}

#[test]
fn test_hse06_hybrid() {
    let FunctionalInstance::Gga(hse) =
        create_functional(ids::XC_HYB_GGA_XC_HSE06, Spin::Unpolarized).expect("HSE06 functional")
    else {
        panic!("expected GGA instance for HSE06");
    };

    let rho = [0.15];
    let sigma = [0.03];

    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    hse.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    // Exact reference from LibXC 7.1.2:
    let ref_zk = -0.36326397410749245;
    let ref_vrho = -0.4692956016805019;
    let ref_vsigma = 0.0009510452993462676;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}
