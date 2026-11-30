use approx::assert_relative_eq;
use rustxc::gga::ItyhExchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_ityh_unpolarized_nitrogen() {
    let func = ItyhExchange::new(Spin::Unpolarized);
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

    // Reference values from LibXC 7.1.2
    let ref_zk = -4.204635722584239e+00;
    let ref_vrho = -5.275761923230889e+00;
    let ref_vsigma = -3.963929739543137e-06;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], ref_vsigma, epsilon = 1e-12);
}

#[test]
fn test_ityh_polarized_nitrogen() {
    let func = ItyhExchange::new(Spin::Polarized);
    let rho = [89.54442844, 89.54224859];
    let sigma = [1564215.12256281, 1564741.47015797, 1565267.99486547];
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

    let ref_zk = -4.204635725913922e+00;
    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-10);
}
