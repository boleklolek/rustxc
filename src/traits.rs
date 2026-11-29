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
    fn eval_fxc(&self, np: usize, rho: &[f64], v2rho2: &mut [f64]);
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
    );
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
}
