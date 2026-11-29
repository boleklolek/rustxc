use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_slater_unpolarized_analytical() {
    let func = SlaterExchange::new(Spin::Unpolarized);
    let rho = [0.1, 0.5, 1.0, 2.5];
    let np = rho.len();

    let mut zk = vec![0.0; np];
    let mut vrho = vec![0.0; np];
    let mut v2rho2 = vec![0.0; np];

    func.eval_exc_vxc(np, &rho, Some(&mut zk), Some(&mut vrho));
    func.eval_fxc(np, &rho, &mut v2rho2);

    for i in 0..np {
        let r = rho[i];
        let expected_zk = -CX_SLATER * r.powf(1.0 / 3.0);
        let expected_vrho = (4.0 / 3.0) * expected_zk;
        let expected_v2rho2 = -(4.0 / 9.0) * CX_SLATER * r.powf(-2.0 / 3.0);

        assert_relative_eq!(zk[i], expected_zk, epsilon = 1e-14);
        assert_relative_eq!(vrho[i], expected_vrho, epsilon = 1e-14);
        assert_relative_eq!(v2rho2[i], expected_v2rho2, epsilon = 1e-14);
    }
}

#[test]
fn test_slater_numerical_derivatives() {
    let func = SlaterExchange::new(Spin::Unpolarized);
    let h = 1e-6;

    let test_points = [0.01, 0.1, 0.8, 1.5, 5.0];

    for &r in &test_points {
        let mut zk = [0.0];
        let mut vrho = [0.0];
        let mut v2rho2 = [0.0];

        func.eval_exc_vxc(1, &[r], Some(&mut zk), Some(&mut vrho));
        func.eval_fxc(1, &[r], &mut v2rho2);

        // e(rho) = rho * zk
        // vrho = d(e) / d(rho)
        let mut zk_plus = [0.0];
        let mut zk_minus = [0.0];
        func.eval_exc(1, &[r + h], &mut zk_plus);
        func.eval_exc(1, &[r - h], &mut zk_minus);

        let e_plus = (r + h) * zk_plus[0];
        let e_minus = (r - h) * zk_minus[0];
        let num_vrho = (e_plus - e_minus) / (2.0 * h);

        assert_relative_eq!(vrho[0], num_vrho, epsilon = 1e-7);

        // v2rho2 = d(vrho) / d(rho)
        let mut vrho_plus = [0.0];
        let mut vrho_minus = [0.0];
        func.eval_exc_vxc(1, &[r + h], None, Some(&mut vrho_plus));
        func.eval_exc_vxc(1, &[r - h], None, Some(&mut vrho_minus));
        let num_v2rho2 = (vrho_plus[0] - vrho_minus[0]) / (2.0 * h);

        assert_relative_eq!(v2rho2[0], num_v2rho2, epsilon = 1e-6);
    }
}

#[test]
fn test_slater_polarized_numerical_derivatives() {
    let func = SlaterExchange::new(Spin::Polarized);
    let h = 1e-6;

    let test_cases = [(0.2, 0.1), (0.5, 0.3), (0.8, 0.05)];

    for &(ra, rb) in &test_cases {
        let rho = [ra, rb];
        let mut zk = [0.0];
        let mut vrho = [0.0, 0.0];
        let mut v2rho2 = [0.0, 0.0, 0.0];

        func.eval_exc_vxc(1, &rho, Some(&mut zk), Some(&mut vrho));
        func.eval_fxc(1, &rho, &mut v2rho2);

        // Perturb rho_alpha
        let mut zk_ap = [0.0];
        let mut zk_am = [0.0];
        func.eval_exc(1, &[ra + h, rb], &mut zk_ap);
        func.eval_exc(1, &[ra - h, rb], &mut zk_am);
        let e_ap = (ra + h + rb) * zk_ap[0];
        let e_am = (ra - h + rb) * zk_am[0];
        let num_v_a = (e_ap - e_am) / (2.0 * h);
        assert_relative_eq!(vrho[0], num_v_a, epsilon = 1e-7);

        // Perturb rho_beta
        let mut zk_bp = [0.0];
        let mut zk_bm = [0.0];
        func.eval_exc(1, &[ra, rb + h], &mut zk_bp);
        func.eval_exc(1, &[ra, rb - h], &mut zk_bm);
        let e_bp = (ra + rb + h) * zk_bp[0];
        let e_bm = (ra + rb - h) * zk_bm[0];
        let num_v_b = (e_bp - e_bm) / (2.0 * h);
        assert_relative_eq!(vrho[1], num_v_b, epsilon = 1e-7);

        // 2nd derivatives: d(v_a)/d(ra)
        let mut vr_ap = [0.0, 0.0];
        let mut vr_am = [0.0, 0.0];
        func.eval_exc_vxc(1, &[ra + h, rb], None, Some(&mut vr_ap));
        func.eval_exc_vxc(1, &[ra - h, rb], None, Some(&mut vr_am));
        let num_f_aa = (vr_ap[0] - vr_am[0]) / (2.0 * h);
        assert_relative_eq!(v2rho2[0], num_f_aa, epsilon = 1e-6);
        assert_relative_eq!(v2rho2[1], 0.0, epsilon = 1e-15); // f_ab is 0 for exchange
    }
}
