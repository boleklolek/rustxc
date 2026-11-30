use approx::assert_relative_eq;
use rustxc::gga::SsbSwExchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_ssb_sw_unpolarized() {
    let func = SsbSwExchange::new(Spin::Unpolarized);
    let rho = [0.1];
    let sigma = [0.02];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    func.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    let ref_zk = -3.6331698227185560e-01;
    let ref_vrho = -4.6672460304421620e-01;
    let ref_vsigma = -3.3183824971733715e-02;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_ssb_sw_polarized() {
    let func = SsbSwExchange::new(Spin::Polarized);
    let rho = [0.06, 0.04];
    let sigma = [0.015, 0.005, 0.008];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    func.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    let ref_zk = -3.7986018644053238e-01;
    let ref_vrho = [-4.6391697229873186e-01, -3.8244456808801880e-01];
    let ref_vsigma = [-9.3677474979701345e-02, 0.0, -1.7663084991116912e-01];

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho[0], epsilon = 1e-12);
    assert_relative_eq!(vrho[1], ref_vrho[1], epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma[0], epsilon = 1e-12);
    assert_relative_eq!(vsigma[1], ref_vsigma[1], epsilon = 1e-12);
    assert_relative_eq!(vsigma[2], ref_vsigma[2], epsilon = 1e-12);
}
