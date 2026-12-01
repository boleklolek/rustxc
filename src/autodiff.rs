//! Pure Rust Forward-Mode Automatic Differentiation (Dual Numbers)
//!
//! Enables exact analytical evaluation of arbitrary XC energy densities and derivatives
//! (potentials $v_\rho, v_\sigma, v_\tau$ and Hessian kernels) directly from the energy formula.

use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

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
    pub fn recip(self) -> Self {
        Self {
            val: 1.0 / self.val,
            der: -self.der / (self.val * self.val),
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
    pub fn powi(self, n: i32) -> Self {
        if n == 0 {
            Self::constant(1.0)
        } else if self.val == 0.0 && n > 0 {
            Self::constant(0.0)
        } else {
            Self {
                val: self.val.powi(n),
                der: self.der * (n as f64) * self.val.powi(n - 1),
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
    pub fn atanh(self) -> Self {
        Self {
            val: self.val.atanh(),
            der: self.der / (1.0 - self.val * self.val),
        }
    }

    #[inline(always)]
    pub fn pow_dual(self, p: Self) -> Self {
        if self.val <= 0.0 {
            Self::constant(0.0)
        } else {
            (p * self.ln()).exp()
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
    pub fn cosh(self) -> Self {
        Self {
            val: self.val.cosh(),
            der: self.der * self.val.sinh(),
        }
    }

    /// Dilogarithm Li_2(x) for x in [-1, 0], with exact derivative -ln(1 - x) / x.
    #[inline(always)]
    pub fn dilog(self) -> Self {
        let (val, d) = dilog_val_der(self.val);
        Self {
            val,
            der: self.der * d,
        }
    }

    #[inline(always)]
    pub fn atan(self) -> Self {
        Self {
            val: self.val.atan(),
            der: self.der / (1.0 + self.val * self.val),
        }
    }

    #[inline(always)]
    pub fn erfcx(self) -> Self {
        let val = crate::special::erfcx(self.val);
        // d/dx erfcx(x) = 2*x*erfcx(x) - 2 / sqrt(pi)
        let d = 2.0 * self.val * val - 2.0 / std::f64::consts::PI.sqrt();
        Self {
            val,
            der: self.der * d,
        }
    }

    #[inline(always)]
    pub fn exp_e1(self) -> Self {
        let val = crate::special::exp_e1(self.val);
        // d/dx [exp(x) E_1(x)] = exp(x) E_1(x) - 1 / x
        let d = if self.val == 0.0 { 0.0 } else { val - 1.0 / self.val };
        Self {
            val,
            der: self.der * d,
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

/// Shared helper for dilogarithm Li_2(x) and its derivative for x in [-1, 0].
#[inline(always)]
fn dilog_val_der(x: f64) -> (f64, f64) {
    let val = if x == 0.0 {
        0.0
    } else if x.abs() <= 0.5 {
        let mut sum = 0.0;
        let mut term = x;
        for k in 1..=60 {
            let kf = k as f64;
            let add = term / (kf * kf);
            sum += add;
            if add.abs() <= 1e-17 * sum.abs().max(1e-30) {
                break;
            }
            term *= x;
        }
        sum
    } else {
        // x in [-1, -0.5): Li_2(x) = -Li_2(x/(x-1)) - 0.5 * ln^2(1 - x)
        let w = x / (x - 1.0);
        let mut sum = 0.0;
        let mut term = w;
        for k in 1..=60 {
            let kf = k as f64;
            let add = term / (kf * kf);
            sum += add;
            if add.abs() <= 1e-17 * sum.abs().max(1e-30) {
                break;
            }
            term *= w;
        }
        let l = (-x).ln_1p();
        -sum - 0.5 * l * l
    };
    let d = if x.abs() < 1e-12 {
        1.0 + 0.5 * x + x * x / 3.0
    } else {
        -(-x).ln_1p() / x
    };
    (val, d)
}

/// Vectorized 1st-order forward-mode dual number computing `val` and all `N` partial
/// derivatives in a single evaluation pass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DualVec<const N: usize> {
    pub val: f64,
    pub der: [f64; N],
}

impl<const N: usize> DualVec<N> {
    #[inline(always)]
    pub const fn new(val: f64, der: [f64; N]) -> Self {
        Self { val, der }
    }

    #[inline(always)]
    pub const fn constant(val: f64) -> Self {
        Self { val, der: [0.0; N] }
    }

    #[inline(always)]
    pub fn var(val: f64, idx: usize) -> Self {
        let mut der = [0.0; N];
        der[idx] = 1.0;
        Self { val, der }
    }

    #[inline(always)]
    fn chain(val: f64, factor: f64, der: [f64; N]) -> Self {
        let mut out = [0.0; N];
        let mut i = 0;
        while i < N {
            out[i] = der[i] * factor;
            i += 1;
        }
        Self { val, der: out }
    }

    #[inline(always)]
    pub fn sqrt(self) -> Self {
        let s = self.val.sqrt();
        let factor = if s == 0.0 { 0.0 } else { 0.5 / s };
        Self::chain(s, factor, self.der)
    }

    #[inline(always)]
    pub fn cbrt(self) -> Self {
        let c = self.val.cbrt();
        let factor = if c == 0.0 { 0.0 } else { 1.0 / (3.0 * c * c) };
        Self::chain(c, factor, self.der)
    }

    #[inline(always)]
    pub fn recip(self) -> Self {
        let inv = 1.0 / self.val;
        Self::chain(inv, -inv * inv, self.der)
    }

    #[inline(always)]
    pub fn ln(self) -> Self {
        Self::chain(self.val.ln(), 1.0 / self.val, self.der)
    }

    #[inline(always)]
    pub fn ln_1p(self) -> Self {
        Self::chain(self.val.ln_1p(), 1.0 / (1.0 + self.val), self.der)
    }

    #[inline(always)]
    pub fn exp(self) -> Self {
        let e = self.val.exp();
        Self::chain(e, e, self.der)
    }

    #[inline(always)]
    pub fn expm1(self) -> Self {
        let e1 = self.val.exp_m1();
        let e = self.val.exp();
        Self::chain(e1, e, self.der)
    }

    #[inline(always)]
    pub fn powf(self, p: f64) -> Self {
        if self.val == 0.0 && p > 0.0 {
            Self::constant(0.0)
        } else {
            Self::chain(self.val.powf(p), p * self.val.powf(p - 1.0), self.der)
        }
    }

    #[inline(always)]
    pub fn powi(self, n: i32) -> Self {
        if n == 0 {
            Self::constant(1.0)
        } else if self.val == 0.0 && n > 0 {
            Self::constant(0.0)
        } else {
            Self::chain(
                self.val.powi(n),
                (n as f64) * self.val.powi(n - 1),
                self.der,
            )
        }
    }

    #[inline(always)]
    pub fn pow_dual(self, p: Self) -> Self {
        if self.val <= 0.0 {
            Self::constant(0.0)
        } else {
            (p * self.ln()).exp()
        }
    }

    #[inline(always)]
    pub fn asinh(self) -> Self {
        Self::chain(
            self.val.asinh(),
            1.0 / (1.0 + self.val * self.val).sqrt(),
            self.der,
        )
    }

    #[inline(always)]
    pub fn atan(self) -> Self {
        Self::chain(self.val.atan(), 1.0 / (1.0 + self.val * self.val), self.der)
    }

    #[inline(always)]
    pub fn atan2(self, x: Self) -> Self {
        let denom = x.val * x.val + self.val * self.val;
        let inv = 1.0 / denom;
        let mut der = [0.0; N];
        for i in 0..N {
            der[i] = (x.val * self.der[i] - self.val * x.der[i]) * inv;
        }
        Self {
            val: self.val.atan2(x.val),
            der,
        }
    }

    #[inline(always)]
    pub fn atanh(self) -> Self {
        Self::chain(
            self.val.atanh(),
            1.0 / (1.0 - self.val * self.val),
            self.der,
        )
    }

    #[inline(always)]
    pub fn sin(self) -> Self {
        Self::chain(self.val.sin(), self.val.cos(), self.der)
    }

    #[inline(always)]
    pub fn cos(self) -> Self {
        Self::chain(self.val.cos(), -self.val.sin(), self.der)
    }

    #[inline(always)]
    pub fn tanh(self) -> Self {
        let t = self.val.tanh();
        Self::chain(t, 1.0 - t * t, self.der)
    }

    #[inline(always)]
    pub fn sinh(self) -> Self {
        Self::chain(self.val.sinh(), self.val.cosh(), self.der)
    }

    #[inline(always)]
    pub fn cosh(self) -> Self {
        Self::chain(self.val.cosh(), self.val.sinh(), self.der)
    }

    #[inline(always)]
    pub fn erf(self) -> Self {
        let val = libm::erf(self.val);
        let factor = (2.0 / std::f64::consts::PI.sqrt()) * (-self.val * self.val).exp();
        Self::chain(val, factor, self.der)
    }

    #[inline(always)]
    pub fn erfc(self) -> Self {
        let val = libm::erfc(self.val);
        let factor = -(2.0 / std::f64::consts::PI.sqrt()) * (-self.val * self.val).exp();
        Self::chain(val, factor, self.der)
    }

    #[inline(always)]
    pub fn erfcx(self) -> Self {
        let val = crate::special::erfcx(self.val);
        let factor = 2.0 * self.val * val - 2.0 / std::f64::consts::PI.sqrt();
        Self::chain(val, factor, self.der)
    }

    #[inline(always)]
    pub fn exp_e1(self) -> Self {
        let val = crate::special::exp_e1(self.val);
        let factor = if self.val == 0.0 {
            0.0
        } else {
            val - 1.0 / self.val
        };
        Self::chain(val, factor, self.der)
    }

    #[inline(always)]
    pub fn dilog(self) -> Self {
        let (val, factor) = dilog_val_der(self.val);
        Self::chain(val, factor, self.der)
    }

    #[inline(always)]
    pub fn abs(self) -> Self {
        if self.val < 0.0 {
            -self
        } else {
            self
        }
    }

    #[inline(always)]
    pub fn max_val(self, floor: f64) -> Self {
        if self.val < floor {
            Self::constant(floor)
        } else {
            self
        }
    }
}

impl<const N: usize> Add for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        let mut der = [0.0; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] + rhs.der[i];
            i += 1;
        }
        Self {
            val: self.val + rhs.val,
            der,
        }
    }
}

impl<const N: usize> Add<f64> for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: f64) -> Self {
        Self {
            val: self.val + rhs,
            der: self.der,
        }
    }
}

impl<const N: usize> Add<DualVec<N>> for f64 {
    type Output = DualVec<N>;
    #[inline(always)]
    fn add(self, rhs: DualVec<N>) -> DualVec<N> {
        DualVec {
            val: self + rhs.val,
            der: rhs.der,
        }
    }
}

impl<const N: usize> AddAssign for DualVec<N> {
    #[inline(always)]
    fn add_assign(&mut self, rhs: Self) {
        self.val += rhs.val;
        let mut i = 0;
        while i < N {
            self.der[i] += rhs.der[i];
            i += 1;
        }
    }
}

impl<const N: usize> AddAssign<f64> for DualVec<N> {
    #[inline(always)]
    fn add_assign(&mut self, rhs: f64) {
        self.val += rhs;
    }
}

impl<const N: usize> Sub for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        let mut der = [0.0; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] - rhs.der[i];
            i += 1;
        }
        Self {
            val: self.val - rhs.val,
            der,
        }
    }
}

impl<const N: usize> Sub<f64> for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: f64) -> Self {
        Self {
            val: self.val - rhs,
            der: self.der,
        }
    }
}

impl<const N: usize> Sub<DualVec<N>> for f64 {
    type Output = DualVec<N>;
    #[inline(always)]
    fn sub(self, rhs: DualVec<N>) -> DualVec<N> {
        let mut der = [0.0; N];
        let mut i = 0;
        while i < N {
            der[i] = -rhs.der[i];
            i += 1;
        }
        DualVec {
            val: self - rhs.val,
            der,
        }
    }
}

impl<const N: usize> SubAssign for DualVec<N> {
    #[inline(always)]
    fn sub_assign(&mut self, rhs: Self) {
        self.val -= rhs.val;
        let mut i = 0;
        while i < N {
            self.der[i] -= rhs.der[i];
            i += 1;
        }
    }
}

impl<const N: usize> SubAssign<f64> for DualVec<N> {
    #[inline(always)]
    fn sub_assign(&mut self, rhs: f64) {
        self.val -= rhs;
    }
}

impl<const N: usize> Neg for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        let mut der = [0.0; N];
        let mut i = 0;
        while i < N {
            der[i] = -self.der[i];
            i += 1;
        }
        Self {
            val: -self.val,
            der,
        }
    }
}

impl<const N: usize> Mul for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        let mut der = [0.0; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] * rhs.val + self.val * rhs.der[i];
            i += 1;
        }
        Self {
            val: self.val * rhs.val,
            der,
        }
    }
}

impl<const N: usize> Mul<f64> for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: f64) -> Self {
        Self::chain(self.val * rhs, rhs, self.der)
    }
}

impl<const N: usize> Mul<DualVec<N>> for f64 {
    type Output = DualVec<N>;
    #[inline(always)]
    fn mul(self, rhs: DualVec<N>) -> DualVec<N> {
        DualVec::chain(self * rhs.val, self, rhs.der)
    }
}

impl<const N: usize> MulAssign for DualVec<N> {
    #[inline(always)]
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

impl<const N: usize> MulAssign<f64> for DualVec<N> {
    #[inline(always)]
    fn mul_assign(&mut self, rhs: f64) {
        self.val *= rhs;
        let mut i = 0;
        while i < N {
            self.der[i] *= rhs;
            i += 1;
        }
    }
}

impl<const N: usize> Div for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: Self) -> Self {
        let inv = 1.0 / rhs.val;
        let inv2 = inv * inv;
        let mut der = [0.0; N];
        let mut i = 0;
        while i < N {
            der[i] = (self.der[i] * rhs.val - self.val * rhs.der[i]) * inv2;
            i += 1;
        }
        Self {
            val: self.val * inv,
            der,
        }
    }
}

impl<const N: usize> Div<f64> for DualVec<N> {
    type Output = Self;
    #[inline(always)]
    fn div(self, rhs: f64) -> Self {
        let inv = 1.0 / rhs;
        Self::chain(self.val * inv, inv, self.der)
    }
}

impl<const N: usize> Div<DualVec<N>> for f64 {
    type Output = DualVec<N>;
    #[inline(always)]
    fn div(self, rhs: DualVec<N>) -> DualVec<N> {
        let inv = 1.0 / rhs.val;
        DualVec::chain(self * inv, -self * inv * inv, rhs.der)
    }
}

impl<const N: usize> DivAssign for DualVec<N> {
    #[inline(always)]
    fn div_assign(&mut self, rhs: Self) {
        *self = *self / rhs;
    }
}

impl<const N: usize> DivAssign<f64> for DualVec<N> {
    #[inline(always)]
    fn div_assign(&mut self, rhs: f64) {
        let inv = 1.0 / rhs;
        self.val *= inv;
        let mut i = 0;
        while i < N {
            self.der[i] *= inv;
            i += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn test_erfcx_dual() {
        let x = 1.5;
        let d = Dual::var(x).erfcx();
        let h = 1e-7;
        let fd = (Dual::var(x + h).erfcx().val - Dual::var(x - h).erfcx().val) / (2.0 * h);
        assert_relative_eq!(d.der, fd, epsilon = 1e-8);
    }

    #[test]
    fn test_exp_e1_dual() {
        let x = 2.0;
        let d = Dual::var(x).exp_e1();
        let h = 1e-7;
        let fd = (Dual::var(x + h).exp_e1().val - Dual::var(x - h).exp_e1().val) / (2.0 * h);
        assert_relative_eq!(d.der, fd, epsilon = 1e-8);
    }

    #[test]
    fn test_dualvec_matches_dual_multivar() {
        // f(x, y, z) = exp(x * y) / (1 + z^2) + ln(x + z) * sqrt(y) + erf(x - y) + erfcx(z) + exp_e1(x) + dilog(-0.3 * y)
        let (x, y, z) = (1.3, 0.7, 2.1);

        let dv = {
            let x = DualVec::<3>::var(x, 0);
            let y = DualVec::<3>::var(y, 1);
            let z = DualVec::<3>::var(z, 2);
            (x * y).exp() / (1.0 + z * z)
                + (x + z).ln() * y.sqrt()
                + (x - y).erf()
                + z.erfcx()
                + x.exp_e1()
                + (-0.3 * y).dilog()
                + x.pow_dual(y)
                + (z * 0.2).atanh()
                + x.cbrt()
                + (y * 0.5).tanh()
        };

        let eval_scalar = |dx: f64, dy: f64, dz: f64| {
            let x = Dual::new(x, dx);
            let y = Dual::new(y, dy);
            let z = Dual::new(z, dz);
            (x * y).exp() / (1.0 + z * z)
                + (x + z).ln() * y.sqrt()
                + (x - y).erf()
                + z.erfcx()
                + x.exp_e1()
                + (-0.3 * y).dilog()
                + x.pow_dual(y)
                + (z * 0.2).atanh()
                + x.cbrt()
                + (y * 0.5).tanh()
        };

        let rx = eval_scalar(1.0, 0.0, 0.0);
        let ry = eval_scalar(0.0, 1.0, 0.0);
        let rz = eval_scalar(0.0, 0.0, 1.0);

        assert_relative_eq!(dv.val, rx.val, epsilon = 1e-14);
        assert_relative_eq!(dv.der[0], rx.der, epsilon = 1e-14);
        assert_relative_eq!(dv.der[1], ry.der, epsilon = 1e-14);
        assert_relative_eq!(dv.der[2], rz.der, epsilon = 1e-14);
    }
}
