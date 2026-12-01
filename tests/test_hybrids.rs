use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_pbe0_hybrid() {
    let FunctionalInstance::Gga(pbe0) = create_functional(ids::XC_HYB_GGA_XC_PBEH, Spin::Unpolarized)
        .expect("PBEH functional")
    else {
        panic!("expected GGA instance for PBEH");
    };

    let rho = [0.2, 0.8];
    let sigma = [0.05, 0.4];
    let np = 2;

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];
    let mut vsigma = vec![0.0; np];

    pbe0.eval_exc_vxc(
        np,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    // Verify it is equal to 0.75 * PBE_X + PBE_C
    let pbe_x = PbeExchange::new(Spin::Unpolarized);
    let pbe_c = PbeCorrelation::new(Spin::Unpolarized);

    let mut zx = vec![0.0; np];
    let mut vrx = vec![0.0; np];
    let mut vsx = vec![0.0; np];

    let mut zc = vec![0.0; np];
    let mut vrc = vec![0.0; np];
    let mut vsc = vec![0.0; np];

    pbe_x.eval_exc_vxc(np, &rho, &sigma, Some(&mut zx), Some(&mut vrx), Some(&mut vsx));
    pbe_c.eval_exc_vxc(np, &rho, &sigma, Some(&mut zc), Some(&mut vrc), Some(&mut vsc));

    for i in 0..np {
        assert_relative_eq!(zk[i], 0.75 * zx[i] + zc[i], epsilon = 1e-14);
        assert_relative_eq!(vrho[i], 0.75 * vrx[i] + vrc[i], epsilon = 1e-14);
        assert_relative_eq!(vsigma[i], 0.75 * vsx[i] + vsc[i], epsilon = 1e-14);
    }
}

#[test]
fn test_b3lyp_hybrid() {
    let FunctionalInstance::Gga(b3lyp) =
        create_functional(ids::XC_HYB_GGA_XC_B3LYP, Spin::Unpolarized).expect("B3LYP functional")
    else {
        panic!("expected GGA instance for B3LYP");
    };

    let rho = [0.3];
    let sigma = [0.1];

    let mut zk = [0.0];
    let mut vrho = [0.0];
    let mut vsigma = [0.0];

    b3lyp.eval_exc_vxc(
        1,
        &rho,
        &sigma,
        Some(&mut zk),
        Some(&mut vrho),
        Some(&mut vsigma),
    );

    assert!(zk[0] < 0.0);
    assert!(vrho[0] < 0.0);
}
