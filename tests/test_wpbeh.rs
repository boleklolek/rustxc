use approx::assert_relative_eq;
use rustxc::gga::WpbehExchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_wpbeh_unpolarized_nitrogen_omega_0() {
    let func = WpbehExchange::with_omega(Spin::Unpolarized, 0.0);
    let rho = [179.0866770249757];
    let sigma = [6258966.057744224];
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

    let ref_zk = -4.292405094857707;
    let ref_vrho = -5.3518404891691596;
    let ref_vsigma = -3.984689127819817e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_wpbeh_unpolarized_nitrogen_omega_011() {
    let func = WpbehExchange::with_omega(Spin::Unpolarized, 0.11);
    let rho = [179.0866770249757];
    let sigma = [6258966.057744224];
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

    let ref_zk = -4.230379911032795;
    let ref_vrho = -5.289897142819674;
    let ref_vsigma = -3.983579043305969e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_wpbeh_polarized_nitrogen_omega_0() {
    let func = WpbehExchange::with_omega(Spin::Polarized, 0.0);
    let rho = [89.54442843670316, 89.54224858827253];
    let sigma = [1564215.1225628094, 1564741.4701579725, 1565267.9948654694];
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

    let ref_zk = -4.2924051003730925;
    let ref_vrho_a = -5.3519400175866325;
    let ref_vsigma_aa = -7.969048783907187e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
    assert_relative_eq!(vrho[0], ref_vrho_a, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma_aa, epsilon = 1e-12);
}

#[test]
fn test_wpbeh_polarized_nitrogen_omega_011() {
    let func = WpbehExchange::with_omega(Spin::Polarized, 0.11);
    let rho = [89.54442843670316, 89.54224858827253];
    let sigma = [1564215.1225628094, 1564741.4701579725, 1565267.9948654694];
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

    let ref_zk = -4.230379916551499;
    let ref_vrho_a = -5.289996714476649;
    let ref_vsigma_aa = -7.966827021418695e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
    assert_relative_eq!(vrho[0], ref_vrho_a, epsilon = 1e-10);
    assert_relative_eq!(vsigma[0], ref_vsigma_aa, epsilon = 1e-12);
}
