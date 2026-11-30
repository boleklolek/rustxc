use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_pz81_correlation() {
    let pz = PzCorrelation::new(Spin::Unpolarized);
    let rho = [0.01, 0.2, 1.5];
    let mut zk = [0.0; 3];
    let mut vrho = [0.0; 3];

    pz.eval_exc_vxc(3, &rho, Some(&mut zk), Some(&mut vrho));

    for i in 0..3 {
        assert!(zk[i] < 0.0);
        assert!(vrho[i] < 0.0);
    }
}

#[test]
fn test_thomas_fermi_kinetic() {
    let tf = ThomasFermiKinetic::new(Spin::Unpolarized);
    let rho = [0.1, 0.5];
    let mut zk = [0.0, 0.0];
    let mut vrho = [0.0, 0.0];

    tf.eval_exc_vxc(2, &rho, Some(&mut zk), Some(&mut vrho));

    // Kinetic energy is positive
    assert!(zk[0] > 0.0);
    assert!(vrho[0] > 0.0);
    assert_relative_eq!(vrho[0], (5.0 / 3.0) * zk[0], epsilon = 1e-14);
}

#[test]
fn test_rpbe_exchange() {
    let rpbe = RpbeExchange::new(Spin::Unpolarized);
    let rho = [0.2];
    let sigma = [0.05];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    rpbe.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    assert!(zk[0] < 0.0);
    assert!(vrho[0] < 0.0);
    assert!(vsigma[0] < 0.0);
}

#[test]
fn test_r2scan_correlation() {
    let r2scan_c = R2scanCorrelation::new(Spin::Unpolarized);
    let rho = [0.2];
    let sigma = [0.04];
    let tau = [0.12];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];
    let mut vtau = [0.0];

    r2scan_c.eval_exc_vxc(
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
