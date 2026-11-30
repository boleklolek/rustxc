use approx::assert_relative_eq;
use rustxc::gga::HjsExchange;
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_hjs_pbe_unpolarized_nitrogen() {
    let func = HjsExchange::new_pbe(Spin::Unpolarized);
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

    let ref_zk = -4.241448138600586e+00;
    let ref_vrho = -5.316987473064595e+00;

    assert_relative_eq!(zk[0], ref_zk, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], ref_vrho, epsilon = 1e-5);
}
