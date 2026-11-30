//! Meta-Generalized Gradient Approximation (meta-GGA) functionals

pub mod r2scan;
pub mod r2scan_c;

pub use r2scan::R2scanExchange;
pub use r2scan_c::R2scanCorrelation;
