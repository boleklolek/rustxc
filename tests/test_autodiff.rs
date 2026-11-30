use approx::assert_relative_eq;
use rustxc::autodiff::Dual;
use rustxc::constants::CX_SLATER;

#[test]
fn test_dual_number_slater_exchange() {
    // Exact Slater exchange energy: e(rho) = -Cx * rho^(4/3)
    // Derivative: de/drho = -4/3 * Cx * rho^(1/3)
    let rho = 0.45;
    let rho_dual = Dual::var(rho);

    let e_dual = -CX_SLATER * rho_dual.powf(4.0 / 3.0);

    let expected_val = -CX_SLATER * rho.powf(4.0 / 3.0);
    let expected_der = -(4.0 / 3.0) * CX_SLATER * rho.powf(1.0 / 3.0);

    assert_relative_eq!(e_dual.val, expected_val, epsilon = 1e-15);
    assert_relative_eq!(e_dual.der, expected_der, epsilon = 1e-15);
}

#[test]
fn test_dual_number_composite_transcendental() {
    // Testing nonlinear functions: ln, exp, asinh
    let x = 1.25;
    let x_dual = Dual::var(x);

    let f_dual = (1.0 + x_dual.asinh()).ln() * x_dual.exp();

    // Numerical finite difference comparison
    let h = 1.0e-7;
    let f_plus = (1.0 + (x + h).asinh()).ln() * (x + h).exp();
    let f_minus = (1.0 + (x - h).asinh()).ln() * (x - h).exp();
    let num_der = (f_plus - f_minus) / (2.0 * h);

    assert_relative_eq!(f_dual.der, num_der, epsilon = 1e-7);
}
