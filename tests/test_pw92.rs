use approx::assert_relative_eq;
use rustxc::prelude::*;

#[test]
fn test_pw92_unpolarized_numerical_derivatives() {
    let func = Pw92Correlation::new(Spin::Unpolarized);
    let h = 1e-6;

    let test_points = [0.005, 0.05, 0.2, 1.0, 3.5];

    for &r in &test_points {
        let mut zk = [0.0];
        let mut vrho = [0.0];

        func.eval_exc_vxc(1, &[r], Some(&mut zk), Some(&mut vrho));

        // Numerical derivative of total energy density: e(rho) = rho * zk
        let mut zk_plus = [0.0];
        let mut zk_minus = [0.0];
        func.eval_exc(1, &[r + h], &mut zk_plus);
        func.eval_exc(1, &[r - h], &mut zk_minus);

        let e_plus = (r + h) * zk_plus[0];
        let e_minus = (r - h) * zk_minus[0];
        let num_vrho = (e_plus - e_minus) / (2.0 * h);

        assert_relative_eq!(vrho[0], num_vrho, epsilon = 1e-7);
    }
}

#[test]
fn test_pw92_polarized_numerical_derivatives() {
    let func = Pw92Correlation::new(Spin::Polarized);
    let h = 1e-6;

    let test_cases = [(0.15, 0.10), (0.4, 0.2), (0.7, 0.05)];

    for &(ra, rb) in &test_cases {
        let rho = [ra, rb];
        let mut zk = [0.0];
        let mut vrho = [0.0, 0.0];

        func.eval_exc_vxc(1, &rho, Some(&mut zk), Some(&mut vrho));

        // Perturb rho_alpha
        let mut zk_ap = [0.0];
        let mut zk_am = [0.0];
        func.eval_exc(1, &[ra + h, rb], &mut zk_ap);
        func.eval_exc(1, &[ra - h, rb], &mut zk_am);
        let e_ap = (ra + h + rb) * zk_ap[0];
        let e_am = (ra - h + rb) * zk_am[0];
        let num_v_a = (e_ap - e_am) / (2.0 * h);
        assert_relative_eq!(vrho[0], num_v_a, epsilon = 1e-6);

        // Perturb rho_beta
        let mut zk_bp = [0.0];
        let mut zk_bm = [0.0];
        func.eval_exc(1, &[ra, rb + h], &mut zk_bp);
        func.eval_exc(1, &[ra, rb - h], &mut zk_bm);
        let e_bp = (ra + rb + h) * zk_bp[0];
        let e_bm = (ra + rb - h) * zk_bm[0];
        let num_v_b = (e_bp - e_bm) / (2.0 * h);
        assert_relative_eq!(vrho[1], num_v_b, epsilon = 1e-6);
    }
}

#[test]
fn test_pw92_variants_consistency() {
    let variants = [
        Pw92Correlation::new_pw(Spin::Unpolarized),
        Pw92Correlation::new_mod(Spin::Unpolarized),
        Pw92Correlation::new_ob(Spin::Unpolarized),
        Pw92Correlation::new_rpa(Spin::Unpolarized),
        Pw92Correlation::new_upw92(Spin::Unpolarized),
        Pw92Correlation::new_rpw92(Spin::Unpolarized),
    ];

    let h = 1e-6;
    let r = 0.5;

    for func in &variants {
        let mut zk = [0.0];
        let mut vrho = [0.0];
        func.eval_exc_vxc(1, &[r], Some(&mut zk), Some(&mut vrho));

        let mut zk_plus = [0.0];
        let mut zk_minus = [0.0];
        func.eval_exc(1, &[r + h], &mut zk_plus);
        func.eval_exc(1, &[r - h], &mut zk_minus);

        let e_plus = (r + h) * zk_plus[0];
        let e_minus = (r - h) * zk_minus[0];
        let num_vrho = (e_plus - e_minus) / (2.0 * h);

        assert_relative_eq!(vrho[0], num_vrho, epsilon = 1e-7);
    }
}
