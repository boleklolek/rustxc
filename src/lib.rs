//! # rustxc: Pure Rust implementation of LibXC
//!
//! A high-performance, pure Rust library for Density Functional Theory (DFT)
//! exchange-correlation functionals.
//!
//! ## Example
//!
//! ```rust
//! use rustxc::prelude::*;
//!
//! let lda_x = SlaterExchange::new(Spin::Unpolarized);
//! let rho = [0.1, 0.2, 0.5];
//! let mut zk = [0.0; 3];
//!
//! lda_x.eval_exc(3, &rho, &mut zk);
//! println!("zk: {:?}", zk);
//! ```

pub mod constants;
pub mod gga;
pub mod lda;
pub mod parallel;
pub mod registry;
pub mod traits;
pub mod types;

pub mod prelude {
    pub use crate::constants::*;
    pub use crate::gga::*;
    pub use crate::lda::*;
    pub use crate::registry::{create_functional, get_info, ids, FunctionalInstance};
    pub use crate::traits::{Functional, GgaFunctional, LdaFunctional, MggaFunctional};
    pub use crate::types::{DerivativeFlags, Family, FunctionalInfo, Kind, Spin};
}

pub use prelude::*;
