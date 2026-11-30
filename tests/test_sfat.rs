use approx::assert_relative_eq;
use rustxc::gga::SfatExchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_sfat_b88_unpolarized() {
    let func = SfatExchange::new_b88(Spin::Unpolarized);
    let rho = [0.15];
    let sigma = [0.03];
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

    // Reference from LibXC 7.1.2:
    let ref_zk = -0.24924466695865427;
    let ref_vrho = -0.35467931947656267;
    let ref_vsigma = -0.026216266188279356;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-10);
}

#[test]
fn test_sfat_pbe_unpolarized() {
    let func = SfatExchange::new_pbe(Spin::Unpolarized);
    let rho = [0.15];
    let sigma = [0.03];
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

    // Reference from LibXC 7.1.2:
    let ref_zk = -0.24848282917838527;
    let ref_vrho = -0.35468179127334865;
    let ref_vsigma = -0.023986295575399594;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-10);
}
