use approx::assert_relative_eq;
use rustxc::gga::{CapExchange, NcapExchange};
use rustxc::registry::create_functional;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_cap_unpolarized() {
    let func = CapExchange::new(Spin::Unpolarized);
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

    let ref_zk = -0.35734117508841673;
    let ref_vrho = -0.441439020869692;
    let ref_vsigma = -0.06565477359036924;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_ncap_unpolarized() {
    let func = NcapExchange::new(Spin::Unpolarized);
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

    let ref_zk = -0.3606367191832881;
    let ref_vrho = -0.43557155743726633;
    let ref_vsigma = -0.08489512776334596;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_ncapr_unpolarized() {
    let func = NcapExchange::new_revised(Spin::Unpolarized);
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

    let ref_zk = -0.3609499287258793;
    let ref_vrho = -0.435069087070187;
    let ref_vsigma = -0.08662028355809749;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_cap_hybrids_and_mixed_unlocked() {
    // XC_HYB_GGA_XC_CAP0 has ID 477
    let cap0 = create_functional(477, Spin::Unpolarized);
    assert!(cap0.is_some(), "CAP0 (477) must be instantiable");

    // XC_GGA_XC_NCAP has ID 181
    let ncap_xc = create_functional(181, Spin::Unpolarized);
    assert!(ncap_xc.is_some(), "NCAP XC (181) must be instantiable");
}
