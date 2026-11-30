use approx::assert_relative_eq;
use rustxc::gga::{B86Exchange, Pw86Exchange};
use rustxc::traits::GgaFunctional;
use rustxc::types::Spin;

#[test]
fn test_b86_variants() {
    let rho = [0.1];
    let sigma = [0.02];

    // B86 (103)
    let f103 = B86Exchange::new(Spin::Unpolarized);
    let mut zk = [0.0];
    f103.eval_exc(1, &rho, &sigma, &mut zk);
    assert_relative_eq!(zk[0], -3.6126454343393249e-01, epsilon = 1e-12);

    // B86_MGC (105)
    let f105 = B86Exchange::new_mgc(Spin::Unpolarized);
    f105.eval_exc(1, &rho, &sigma, &mut zk);
    assert_relative_eq!(zk[0], -3.6162903466187124e-01, epsilon = 1e-12);

    // B86_R (41)
    let f41 = B86Exchange::new_b86_r(Spin::Unpolarized);
    f41.eval_exc(1, &rho, &sigma, &mut zk);
    assert_relative_eq!(zk[0], -3.5273828007965918e-01, epsilon = 1e-12);

    // OPTB86B_VDW (171)
    let f171 = B86Exchange::new_optb86b(Spin::Unpolarized);
    f171.eval_exc(1, &rho, &sigma, &mut zk);
    assert_relative_eq!(zk[0], -3.5283184023593472e-01, epsilon = 1e-12);
}

#[test]
fn test_pw86_variants() {
    let rho = [0.1];
    let sigma = [0.02];
    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    // PW86 (108)
    let f108 = Pw86Exchange::new(Spin::Unpolarized);
    f108.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
    assert_relative_eq!(zk[0], -0.3606480688828232, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], -0.4218741627301503, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], -0.110606117088026, epsilon = 1e-12);

    // RPW86 (144)
    let f144 = Pw86Exchange::new_rpw86(Spin::Unpolarized);
    f144.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));
    assert_relative_eq!(zk[0], -0.3641108155314927, epsilon = 1e-12);
    assert_relative_eq!(vrho[0], -0.42013038798965735, epsilon = 1e-12);
    assert_relative_eq!(vsigma[0], -0.12253256134812424, epsilon = 1e-12);
}

#[test]
fn test_b86_polarized_derivatives() {
    let f = B86Exchange::new(Spin::Polarized);
    let rho = [0.06, 0.04];
    let sigma = [0.015, 0.005, 0.008];
    let mut zk = [0.0];
    let mut vrho = [0.0, 0.0];
    let mut vsigma = [0.0, 0.0, 0.0];

    f.eval_exc_vxc(1, &rho, &sigma, Some(&mut zk), Some(&mut vrho), Some(&mut vsigma));

    // Basic sanity checks: negative energy, valid derivatives
    assert!(zk[0] < -0.3);
    assert!(vrho[0] < 0.0 && vrho[1] < 0.0);
    assert!(vsigma[0] < 0.0 && vsigma[2] < 0.0);
    assert_eq!(vsigma[1], 0.0);
}
