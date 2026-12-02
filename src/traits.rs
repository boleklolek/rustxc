//! Traits for exchange-correlation functionals.

use crate::types::{FunctionalInfo, Spin};

/// Common trait for all XC functionals regardless of family
pub trait Functional: Send + Sync {
    /// Returns the metadata descriptor of this functional
    fn info(&self) -> &FunctionalInfo;

    /// Returns the active spin configuration
    fn spin(&self) -> Spin;
}

/// Local Density Approximation (LDA) functional evaluation trait
pub trait LdaFunctional: Functional {
    /// Evaluates the energy density per particle $\epsilon$ (`zk`).
    ///
    /// - `rho`: density values.
    ///   - If `Spin::Unpolarized`: length `np` (total density $\rho$).
    ///   - If `Spin::Polarized`: length `2 * np` interleaved ($\rho_\alpha, \rho_\beta$).
    /// - `zk`: output slice of length `np` ($\epsilon$).
    fn eval_exc(&self, np: usize, rho: &[f64], zk: &mut [f64]);

    /// Evaluates energy density $\epsilon$ (`zk`) and 1st derivatives ($v_\rho = \frac{\partial e}{\partial \rho}$).
    ///
    /// - `vrho`: output slice:
    ///   - If `Spin::Unpolarized`: length `np` ($v_\rho$).
    ///   - If `Spin::Polarized`: length `2 * np` interleaved ($v_{\rho_\alpha}, v_{\rho_\beta}$).
    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
    );

    /// Evaluates 2nd derivatives ($f_{\rho\rho} = \frac{\partial^2 e}{\partial \rho^2}$).
    ///
    /// - `v2rho2`: output slice:
    ///   - If `Spin::Unpolarized`: length `np` ($v_{2\rho\rho}$).
    ///   - If `Spin::Polarized`: length `3 * np` ($v_{2\rho_\alpha\rho_\alpha}, v_{2\rho_\alpha\rho_\beta}, v_{2\rho_\beta\rho_\beta}$).
    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]) {
        crate::fxc::lda_fxc_fd(self, np, rho, v2rho2);
    }

    /// Evaluates 3rd derivatives ($v_{3\rho3}$: length `np` unpol, `4 * np` pol).
    fn eval_kxc(&self, np: usize, rho: &[f64], v3rho3: &mut [f64]) {
        crate::kxc::lda_kxc_fd(self, np, rho, v3rho3);
    }

    /// Evaluates 4th derivatives ($v_{4\rho4}$: length `np` unpol, `5 * np` pol).
    fn eval_lxc(&self, np: usize, rho: &[f64], v4rho4: &mut [f64]) {
        crate::lxc::lda_lxc_fd(self, np, rho, v4rho4);
    }
}

/// Generalized Gradient Approximation (GGA) functional evaluation trait
pub trait GgaFunctional: Functional {
    /// Evaluates energy density $\epsilon$ (`zk`).
    ///
    /// - `rho`: density values.
    ///   - Unpolarized: length `np` ($\rho$).
    ///   - Polarized: length `2 * np` ($\rho_\alpha, \rho_\beta$).
    /// - `sigma`: gradient squared $\nabla \rho \cdot \nabla \rho$.
    ///   - Unpolarized: length `np` ($\sigma$).
    ///   - Polarized: length `3 * np` ($\sigma_{\alpha\alpha}, \sigma_{\alpha\beta}, \sigma_{\beta\beta}$).
    /// - `zk`: output slice of length `np`.
    fn eval_exc(&self, np: usize, rho: &[f64], sigma: &[f64], zk: &mut [f64]);

    /// Evaluates energy density $\epsilon$ and 1st derivatives $v_\rho, v_\sigma$.
    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
    );

    /// Evaluates 2nd derivatives ($v_{2\rho2}, v_{2\rho\sigma}, v_{2\sigma2}$).
    fn eval_fxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        v2rho2: Option<&mut [f64]>,
        v2rhosigma: Option<&mut [f64]>,
        v2sigma2: Option<&mut [f64]>,
    ) {
        crate::fxc::gga_fxc_fd(self, np, rho, sigma, v2rho2, v2rhosigma, v2sigma2);
    }

    /// Evaluates 3rd derivatives ($v_{3\rho3}, v_{3\rho2\sigma}, v_{3\rho\sigma2}, v_{3\sigma3}$).
    fn eval_kxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        v3rho3: Option<&mut [f64]>,
        v3rho2sigma: Option<&mut [f64]>,
        v3rhosigma2: Option<&mut [f64]>,
        v3sigma3: Option<&mut [f64]>,
    ) {
        crate::kxc::gga_kxc_fd(self, np, rho, sigma, v3rho3, v3rho2sigma, v3rhosigma2, v3sigma3);
    }

    /// Evaluates 4th derivatives ($v_{4\rho4}, v_{4\rho3\sigma}, v_{4\rho2\sigma2}, v_{4\rho\sigma3}, v_{4\sigma4}$).
    #[allow(clippy::too_many_arguments)]
    fn eval_lxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        v4rho4: Option<&mut [f64]>,
        v4rho3sigma: Option<&mut [f64]>,
        v4rho2sigma2: Option<&mut [f64]>,
        v4rhosigma3: Option<&mut [f64]>,
        v4sigma4: Option<&mut [f64]>,
    ) {
        crate::lxc::gga_lxc_fd(
            self,
            np,
            rho,
            sigma,
            v4rho4,
            v4rho3sigma,
            v4rho2sigma2,
            v4rhosigma3,
            v4sigma4,
        );
    }
}

/// Optional output buffers for Meta-GGA second derivatives (`eval_fxc`).
///
/// Buffer lengths per grid point (`Unpolarized` / `Polarized`):
/// - `v2rho2`: 1 / 3 (`aa, ab, bb`)
/// - `v2rhosigma`: 1 / 6 (`a_aa, a_ab, a_bb, b_aa, b_ab, b_bb`)
/// - `v2rholapl`: 1 / 4 (`a_a, a_b, b_a, b_b`)
/// - `v2rhotau`: 1 / 4 (`a_a, a_b, b_a, b_b`)
/// - `v2sigma2`: 1 / 6 (`aa_aa, aa_ab, aa_bb, ab_ab, ab_bb, bb_bb`)
/// - `v2sigmalapl`: 1 / 6 (`aa_a, aa_b, ab_a, ab_b, bb_a, bb_b`)
/// - `v2sigmatau`: 1 / 6 (`aa_a, aa_b, ab_a, ab_b, bb_a, bb_b`)
/// - `v2lapl2`: 1 / 3 (`aa, ab, bb`)
/// - `v2lapltau`: 1 / 4 (`a_a, a_b, b_a, b_b`)
/// - `v2tau2`: 1 / 3 (`aa, ab, bb`)
#[derive(Default)]
pub struct MggaFxcOut<'a> {
    pub v2rho2: Option<&'a mut [f64]>,
    pub v2rhosigma: Option<&'a mut [f64]>,
    pub v2rholapl: Option<&'a mut [f64]>,
    pub v2rhotau: Option<&'a mut [f64]>,
    pub v2sigma2: Option<&'a mut [f64]>,
    pub v2sigmalapl: Option<&'a mut [f64]>,
    pub v2sigmatau: Option<&'a mut [f64]>,
    pub v2lapl2: Option<&'a mut [f64]>,
    pub v2lapltau: Option<&'a mut [f64]>,
    pub v2tau2: Option<&'a mut [f64]>,
}

/// Optional output buffers for Meta-GGA third derivatives (`eval_kxc`).
#[derive(Default)]
pub struct MggaKxcOut<'a> {
    pub v3rho3: Option<&'a mut [f64]>,
    pub v3rho2sigma: Option<&'a mut [f64]>,
    pub v3rho2lapl: Option<&'a mut [f64]>,
    pub v3rho2tau: Option<&'a mut [f64]>,
    pub v3rhosigma2: Option<&'a mut [f64]>,
    pub v3rhosigmalapl: Option<&'a mut [f64]>,
    pub v3rhosigmatau: Option<&'a mut [f64]>,
    pub v3rholapl2: Option<&'a mut [f64]>,
    pub v3rholapltau: Option<&'a mut [f64]>,
    pub v3rhotau2: Option<&'a mut [f64]>,
    pub v3sigma3: Option<&'a mut [f64]>,
    pub v3sigma2lapl: Option<&'a mut [f64]>,
    pub v3sigma2tau: Option<&'a mut [f64]>,
    pub v3sigmalapl2: Option<&'a mut [f64]>,
    pub v3sigmalapltau: Option<&'a mut [f64]>,
    pub v3sigmatau2: Option<&'a mut [f64]>,
    pub v3lapl3: Option<&'a mut [f64]>,
    pub v3lapl2tau: Option<&'a mut [f64]>,
    pub v3lapltau2: Option<&'a mut [f64]>,
    pub v3tau3: Option<&'a mut [f64]>,
}

/// Optional output buffers for Meta-GGA fourth derivatives (`eval_lxc`).
#[derive(Default)]
pub struct MggaLxcOut<'a> {
    pub v4rho4: Option<&'a mut [f64]>,
    pub v4rho3sigma: Option<&'a mut [f64]>,
    pub v4rho3lapl: Option<&'a mut [f64]>,
    pub v4rho3tau: Option<&'a mut [f64]>,
    pub v4rho2sigma2: Option<&'a mut [f64]>,
    pub v4rho2sigmalapl: Option<&'a mut [f64]>,
    pub v4rho2sigmatau: Option<&'a mut [f64]>,
    pub v4rho2lapl2: Option<&'a mut [f64]>,
    pub v4rho2lapltau: Option<&'a mut [f64]>,
    pub v4rho2tau2: Option<&'a mut [f64]>,
    pub v4rhosigma3: Option<&'a mut [f64]>,
    pub v4rhosigma2lapl: Option<&'a mut [f64]>,
    pub v4rhosigma2tau: Option<&'a mut [f64]>,
    pub v4rhosigmalapl2: Option<&'a mut [f64]>,
    pub v4rhosigmalapltau: Option<&'a mut [f64]>,
    pub v4rhosigmatau2: Option<&'a mut [f64]>,
    pub v4rholapl3: Option<&'a mut [f64]>,
    pub v4rholapl2tau: Option<&'a mut [f64]>,
    pub v4rholapltau2: Option<&'a mut [f64]>,
    pub v4rhotau3: Option<&'a mut [f64]>,
    pub v4sigma4: Option<&'a mut [f64]>,
    pub v4sigma3lapl: Option<&'a mut [f64]>,
    pub v4sigma3tau: Option<&'a mut [f64]>,
    pub v4sigma2lapl2: Option<&'a mut [f64]>,
    pub v4sigma2lapltau: Option<&'a mut [f64]>,
    pub v4sigma2tau2: Option<&'a mut [f64]>,
    pub v4sigmalapl3: Option<&'a mut [f64]>,
    pub v4sigmalapl2tau: Option<&'a mut [f64]>,
    pub v4sigmalapltau2: Option<&'a mut [f64]>,
    pub v4sigmatau3: Option<&'a mut [f64]>,
    pub v4lapl4: Option<&'a mut [f64]>,
    pub v4lapl3tau: Option<&'a mut [f64]>,
    pub v4lapl2tau2: Option<&'a mut [f64]>,
    pub v4lapltau3: Option<&'a mut [f64]>,
    pub v4tau4: Option<&'a mut [f64]>,
}

/// Meta-Generalized Gradient Approximation (meta-GGA) functional evaluation trait
pub trait MggaFunctional: Functional {
    /// Evaluates energy density $\epsilon$ (`zk`).
    ///
    /// - `rho`: density values (`np` for Unpol, `2*np` for Pol).
    /// - `sigma`: gradient squared $\nabla\rho\cdot\nabla\rho$ (`np` for Unpol, `3*np` for Pol).
    /// - `lapl`: Laplacian $\nabla^2\rho$ (`np` for Unpol, `2*np` for Pol, or empty slice if functional does not require it).
    /// - `tau`: kinetic energy density $\tau$ (`np` for Unpol, `2*np` for Pol).
    /// - `zk`: output slice of length `np`.
    fn eval_exc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: &mut [f64],
    );

    /// Evaluates energy density $\epsilon$ and 1st derivatives $v_\rho, v_\sigma, v_{\text{lapl}}, v_\tau$.
    #[allow(clippy::too_many_arguments)]
    fn eval_exc_vxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        zk: Option<&mut [f64]>,
        vrho: Option<&mut [f64]>,
        vsigma: Option<&mut [f64]>,
        vlapl: Option<&mut [f64]>,
        vtau: Option<&mut [f64]>,
    );

    /// Evaluates 2nd derivatives (`v2rho2`, `v2rhosigma`, ..., `v2tau2`).
    fn eval_fxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        out: MggaFxcOut<'_>,
    ) {
        crate::fxc::mgga_fxc_fd(self, np, rho, sigma, lapl, tau, out);
    }

    /// Evaluates 3rd derivatives (`v3rho3`, ..., `v3tau3`).
    fn eval_kxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        out: MggaKxcOut<'_>,
    ) {
        crate::kxc::mgga_kxc_fd(self, np, rho, sigma, lapl, tau, out);
    }

    /// Evaluates 4th derivatives (`v4rho4`, ..., `v4tau4`).
    fn eval_lxc(
        &self,
        np: usize,
        rho: &[f64],
        sigma: &[f64],
        lapl: Option<&[f64]>,
        tau: &[f64],
        out: MggaLxcOut<'_>,
    ) {
        crate::lxc::mgga_lxc_fd(self, np, rho, sigma, lapl, tau, out);
    }
}
