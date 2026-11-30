//! Pure Rust Forward-Mode Automatic Differentiation (Dual Numbers)
//!
//! Enables exact analytical evaluation of arbitrary XC energy densities and derivatives
//! (potentials $v_\rho, v_\sigma, v_\tau$ and Hessian kernels) directly from the energy formula.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Dual number for 1st-order exact forward differentiation: $x + \dot{x} \epsilon$ with $\epsilon^2 = 0$
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Dual {
    pub val: f64,
    pub der: f64,
}

impl Dual {
    #[inline(always)]
    pub const fn new(val: f64, der: f64) -> Self {
        Self { val, der }
    }

    #[inline(always)]
    pub const fn constant(val: f64) -> Self {
        Self { val, der: 0.0 }
    }

    #[inline(always)]
    pub const fn var(val: f64) -> Self {
        Self { val, der: 1.0 }
    }

    #[inline(always)]
    pub fn sqrt(self) -> Self {
        let s = self.val.sqrt();
        Self {
            val: s,
            der: if s == 0.0 { 0.0 } else { self.der / (2.0 * s) },
        }
    }

    #[inline(always)]
    pub fn cbrt(self) -> Self {
        let c = self.val.cbrt();
        Self {
            val: c,
            der: if c == 0.0 { 0.0 } else { self.der / (3.0 * c * c) },
        }
    }

    #[inline(always)]
    pub fn ln(self) -> Self {
        Self {
            val: self.val.ln(),
            der: self.der / self.val,
        }
    }

    #[inline(always)]
    pub fn ln_1p(self) -> Self {
        Self {
            val: self.val.ln_1p(),
            der: self.der / (1.0 + self.val),
        }
    }

    #[inline(always)]
    pub fn exp(self) -> Self {
        let e = self.val.exp();
        Self {
            val: e,
            der: self.der * e,
        }
    }

    #[inline(always)]
    pub fn expm1(self) -> Self {
        let e1 = self.val.exp_m1();
        let e = self.val.exp();
        Self {
            val: e1,
            der: self.der * e,
        }
    }

    #[inline(always)]
    pub fn powf(self, p: f64) -> Self {
        if self.val == 0.0 && p > 0.0 {
            Self::constant(0.0)
        } else {
            Self {
                val: self.val.powf(p),
                der: self.der * p * self.val.powf(p - 1.0),
            }
        }
    }

    #[inline(always)]
    pub fn asinh(self) -> Self {
        Self {
            val: self.val.asinh(),
            der: self.der / (1.0 + self.val * self.val).sqrt(),
        }
    }

    #[inline(always)]
    pub fn erf(self) -> Self {
        let val = libm::erf(self.val);
        let der = (2.0 / std::f64::consts::PI.sqrt()) * (-self.val * self.val).exp() * self.der;
        Self { val, der }
    }

    #[inline(always)]
    pub fn erfc(self) -> Self {
        let val = libm::erfc(self.val);
        let der = -(2.0 / std::f64::consts::PI.sqrt()) * (-self.val * self.val).exp() * self.der;
        Self { val, der }
    }

    #[inline(always)]
    pub fn sin(self) -> Self {
        Self {
            val: self.val.sin(),
            der: self.der * self.val.cos(),
        }
    }

    #[inline(always)]
    pub fn cos(self) -> Self {
        Self {
            val: self.val.cos(),
            der: -self.der * self.val.sin(),
        }
    }

    #[inline(always)]
    pub fn tanh(self) -> Self {
        let t = self.val.tanh();
        Self {
            val: t,
            der: self.der * (1.0 - t * t),
        }
    }

    #[inline(always)]
    pub fn atan(self) -> Self {
        Self {
            val: self.val.atan(),
            der: self.der / (1.0 + self.val * self.val),
        }
    }
}

// Operators for Dual
impl Add for Dual {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self {
            val: self.val + rhs.val,
            der: self.der + rhs.der,
        }
    }
}

impl Add<f64> for Dual {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: f64) -> Self {
        Self {
            val: self.val + rhs,
            der: self.der,
        }
    }
}

impl Add<Dual> for f64 {
    type Output = Dual;
    #[inline(always)]
    fn add(self, rhs: Dual) -> Dual {
        Dual {
            val: self + rhs.val,
            der: rhs.der,
        }
    }
}

impl Sub<Dual> for f64 {
    type Output = Dual;
    #[inline(always)]
    fn sub(self, rhs: Dual) -> Dual {
        Dual {
            val: self - rhs.val,
            der: -rhs.der,
        }
    }
}

impl Sub for Dual {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self {
            val: self.val - rhs.val,
            der: self.der - rhs.der,
        }
    }
}

impl Sub<f64> for Dual {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: f64) -> Self {
        Self {
            val: self.val - rhs,
            der: self.der,
        }
    }
}

impl Neg for Dual {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self {
            val: -self.val,
            der: -self.der,
        }
    }
}

impl Mul for Dual {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        Self {
            val: self.val * rhs.val,
            der: self.der * rhs.val + self.val * rhs.der,
        }
    }
}

impl Mul<f64> for Dual {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: f64) -> Self {
        Self {
            val: self.val * rhs,
            der: self.der * rhs,
        }
    }
}

impl Mul<Dual> for f64 {
    type Output = Dual;
    #[inline(always)]
    fn mul(self, rhs: Dual) -> Dual {
        Dual {
            val: self * rhs.val,
            der: self * rhs.der,
        }
    }
}

impl Div for Dual {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        Self {
            val: self.val / rhs.val,
            der: (self.der * rhs.val - self.val * rhs.der) / (rhs.val * rhs.val),
        }
    }
}

impl Div<f64> for Dual {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: f64) -> Self {
        Self {
            val: self.val / rhs,
            der: self.der / rhs,
        }
    }
}

impl Div<Dual> for f64 {
    type Output = Dual;
    #[inline(always)]
    fn div(self, rhs: Dual) -> Dual {
        Dual {
            val: self / rhs.val,
            der: -self * rhs.der / (rhs.val * rhs.val),
        }
    }
}
