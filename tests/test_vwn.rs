use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_vwn5_unpolarized() {
    let vwn5 = VwnCorrelation::new(Spin::Unpolarized);
    let rho = [0.05, 0.2, 1.0];
    let np = rho.len();

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];

    vwn5.eval_exc_vxc(np, &rho, Some(&mut zk), Some(&mut vrho));

    for i in 0..np {
        assert!(zk[i] < 0.0);
        assert!(vrho[i] < 0.0);
    }

    // Check numerical derivative
    let h = 1.0e-6;
    let r = 0.3;
    let mut zp = [0.0];
    let mut zm = [0.0];
    let mut vr = [0.0];
    vwn5.eval_exc(1, &[r + h], &mut zp);
    vwn5.eval_exc(1, &[r - h], &mut zm);
    vwn5.eval_exc_vxc(1, &[r], None, Some(&mut vr));

    let num_vr = ((r + h) * zp[0] - (r - h) * zm[0]) / (2.0 * h);
    assert_relative_eq!(vr[0], num_vr, epsilon = 1e-6);
}

#[test]
fn test_vwn_rpa_unpolarized() {
    let vwn_rpa = VwnCorrelation::new_rpa(Spin::Unpolarized);
    let rho = [0.1, 0.5];
    let mut zk = [0.0, 0.0];

    vwn_rpa.eval_exc(2, &rho, &mut zk);
    assert!(zk[0] < 0.0);
    assert!(zk[1] < 0.0);
}

#[test]
fn test_vwn3_polarized() {
    let vwn3 = VwnCorrelation::new_vwn3(Spin::Polarized);
    let rho = [0.06, 0.04];
    let mut zk = [0.0];
    vwn3.eval_exc(1, &rho, &mut zk);
    // LibXC reference value: -0.05267625622232408
    assert_relative_eq!(zk[0], -0.05267625622232408, epsilon = 1e-12);
}
