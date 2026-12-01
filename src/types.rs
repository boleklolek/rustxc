//! Core types and identifiers for rustxc, adhering to LibXC standards.

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Spin {
    /// Unpolarized (spin-restricted): single density $\rho$
    Unpolarized = 1,
    /// Polarized (spin-unrestricted): spin channels $\rho_\alpha, \rho_\beta$
    Polarized = 2,
}

impl Spin {
    /// Number of density channels: 1 for Unpolarized, 2 for Polarized
    #[inline(always)]
    pub const fn channels(self) -> usize {
        match self {
            Spin::Unpolarized => 1,
            Spin::Polarized => 2,
        }
    }

    /// Alias for density channels
    #[inline(always)]
    pub const fn rho_channels(self) -> usize {
        self.channels()
    }

    /// Number of $\sigma = |\nabla \rho|^2$ channels:
    /// - 1 for Unpolarized ($\sigma$)
    /// - 3 for Polarized ($\sigma_{\alpha\alpha}, \sigma_{\alpha\beta}, \sigma_{\beta\beta}$)
    #[inline(always)]
    pub const fn sigma_channels(self) -> usize {
        match self {
            Spin::Unpolarized => 1,
            Spin::Polarized => 3,
        }
    }

    /// Number of 2nd derivative $\frac{\partial^2 e}{\partial \rho_i \partial \rho_j}$ components:
    /// - 1 for Unpolarized ($v_{2\rho\rho}$)
    /// - 3 for Polarized ($v_{2\rho_\alpha\rho_\alpha}, v_{2\rho_\alpha\rho_\beta}, v_{2\rho_\beta\rho_\beta}$)
    #[inline(always)]
    pub const fn v2rho2_channels(self) -> usize {
        match self {
            Spin::Unpolarized => 1,
            Spin::Polarized => 3,
        }
    }

    /// Number of $\frac{\partial^2 e}{\partial \rho_i \partial \sigma_{jk}}$ components:
    /// - 1 for Unpolarized ($v_{2\rho\sigma}$)
    /// - 6 for Polarized ($(\alpha,\beta) \times (\alpha\alpha, \alpha\beta, \beta\beta)$)
    #[inline(always)]
    pub const fn v2rhosigma_channels(self) -> usize {
        match self {
            Spin::Unpolarized => 1,
            Spin::Polarized => 6,
        }
    }

    /// Number of $\frac{\partial^2 e}{\partial \sigma_{ij} \partial \sigma_{kl}}$ components:
    /// - 1 for Unpolarized ($v_{2\sigma\sigma}$)
    /// - 6 for Polarized (symmetric 3x3 matrix)
    #[inline(always)]
    pub const fn v2sigma2_channels(self) -> usize {
        match self {
            Spin::Unpolarized => 1,
            Spin::Polarized => 6,
        }
    }
}

/// Functional family according to LibXC bitmask classification (`xc.h`)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Family {
    Lda = 1,
    Gga = 2,
    Mgga = 4,
    HybGga = 32,
    HybMgga = 64,
    HybLda = 128,
}

/// Functional kind according to LibXC classification
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Kind {
    Exchange = 0,
    Correlation = 1,
    ExchangeCorrelation = 2,
    Kinetic = 3,
}

/// Flags indicating the derivative capabilities of a functional
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct DerivativeFlags {
    /// Computes energy density $\epsilon$ (zk)
    pub exc: bool,
    /// Computes 1st derivatives (potential $v_\rho, v_\sigma$, etc.)
    pub vxc: bool,
    /// Computes 2nd derivatives (fxc kernel)
    pub fxc: bool,
    /// Computes 3rd derivatives (kxc)
    pub kxc: bool,
    /// Computes 4th derivatives (lxc)
    pub lxc: bool,
}

impl DerivativeFlags {
    pub const fn new() -> Self {
        Self {
            exc: true,
            vxc: false,
            fxc: false,
            kxc: false,
            lxc: false,
        }
    }

    pub const fn with_vxc(mut self) -> Self {
        self.vxc = true;
        self
    }

    pub const fn with_fxc(mut self) -> Self {
        self.vxc = true;
        self.fxc = true;
        self
    }

    pub const fn with_kxc(mut self) -> Self {
        self.vxc = true;
        self.fxc = true;
        self.kxc = true;
        self
    }
}

/// Metadata and bibliographic reference for a functional
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct FunctionalInfo {
    /// LibXC functional ID number (e.g. 1 for XC_LDA_X, 101 for XC_GGA_X_PBE)
    pub id: i32,
    /// Codename (e.g. "XC_LDA_X", "XC_GGA_X_PBE")
    pub codename: &'static str,
    /// Human readable name (e.g. "Slater exchange")
    pub name: &'static str,
    /// Family (LDA, GGA, etc.)
    pub family: Family,
    /// Kind (Exchange, Correlation, etc.)
    pub kind: Kind,
    /// Supported derivative orders
    pub flags: DerivativeFlags,
    /// Scientific literature references
    pub references: &'static [&'static str],
    /// Optional DOI links
    pub doi: &'static [&'static str],
}
