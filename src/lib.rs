//! # rustxc: Pure Rust implementation of LibXC
//!
//! A high-performance, pure Rust library for Density Functional Theory (DFT)
//! exchange-correlation functionals.

pub mod autodiff;
pub mod catalog_generated;
pub mod common;
pub mod constants;
pub mod ext_params_generated;
pub mod ffi;
pub mod fxc;
pub mod gga;
pub mod hyb_nlc_generated;
pub mod kxc;
pub mod lda;
pub mod lxc;
pub mod mgga;
pub mod mixed;
pub mod mixed_generated;
pub mod parallel;
pub mod registry;
pub mod special;
pub mod traits;
pub mod types;

pub mod prelude {
    pub use crate::autodiff::*;
    pub use crate::catalog_generated::{lookup_info_by_id, lookup_info_by_name, ALL_FUNCTIONALS};
    pub use crate::constants::*;
    pub use crate::gga::*;
    pub use crate::lda::*;
    pub use crate::mgga::*;
    pub use crate::registry::{create_functional, get_info, ids, FunctionalInstance};
    pub use crate::traits::{Functional, GgaFunctional, LdaFunctional, MggaFunctional};
    pub use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};
}

pub use prelude::*;
