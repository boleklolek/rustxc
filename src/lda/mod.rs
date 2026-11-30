//! Local Density Approximation (LDA) functionals

pub mod pw92;
pub mod slater;
pub mod vwn;

pub use pw92::Pw92Correlation;
pub use slater::SlaterExchange;
pub use vwn::VwnCorrelation;
