//! Vectorized 2nd-order forward-mode dual number (`Dual2<N>`).

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Vectorized 2nd-order forward-mode dual number (`val`, gradient `der: [f64; N]`,
/// and symmetric Hessian `hes: [[f64; N]; N]`) for exact analytical 1st and 2nd
/// derivatives (`vxc` + `fxc`) in a single evaluation pass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dual2<const N: usize> {
    pub val: f64,
    pub der: [f64; N],
    pub hes: [[f64; N]; N],
}

impl<const N: usize> Dual2<N> {
    #[inline(always)]
    pub const fn constant(val: f64) -> Self {
        Self {
            val,
            der: [0.0; N],
            hes: [[0.0; N]; N],
        }
    }

    #[inline(always)]
    pub fn var(val: f64, idx: usize) -> Self {
        let mut der = [0.0; N];
        der[idx] = 1.0;
        Self {
            val,
            der,
            hes: [[0.0; N]; N],
        }
    }

    /// Chain rule for univariate $g(u)$:
    /// $(g(u))'_i = g'(u) u'_i$,
    /// $(g(u))''_{ij} = g'(u) u''_{ij} + g''(u) u'_i u'_j$.
    #[inline(always)]
    fn chain2(val: f64, fp: f64, fpp: f64, der: [f64; N], hes: [[f64; N]; N]) -> Self {
        let mut out_der = [0.0; N];
        let mut out_hes = [[0.0; N]; N];
        let mut i = 0;
        while i < N {
            let di = der[i];
            out_der[i] = fp * di;
            let mut j = i;
            while j < N {
                let h = fp * hes[i][j] + fpp * di * der[j];
                out_hes[i][j] = h;
                out_hes[j][i] = h;
                j += 1;
            }
            i += 1;
        }
        Self {
            val,
            der: out_der,
            hes: out_hes,
        }
    }

    #[inline(always)]
    pub fn sqrt(self) -> Self {
        let s = self.val.sqrt();
        if s == 0.0 {
            Self::constant(0.0)
        } else {
            let fp = 0.5 / s;
            let fpp = -0.25 / (s * self.val);
            Self::chain2(s, fp, fpp, self.der, self.hes)
        }
    }

    #[inline(always)]
    pub fn cbrt(self) -> Self {
        let c = self.val.cbrt();
        if c == 0.0 {
            Self::constant(0.0)
        } else {
            let fp = 1.0 / (3.0 * c * c);
            let fpp = -2.0 / (9.0 * self.val * c * c);
            Self::chain2(c, fp, fpp, self.der, self.hes)
        }
    }

    #[inline(always)]
    pub fn recip(self) -> Self {
        let inv = 1.0 / self.val;
        let inv2 = inv * inv;
        Self::chain2(inv, -inv2, 2.0 * inv2 * inv, self.der, self.hes)
    }

    #[inline(always)]
    pub fn ln(self) -> Self {
        let inv = 1.0 / self.val;
        Self::chain2(self.val.ln(), inv, -inv * inv, self.der, self.hes)
    }

    #[inline(always)]
    pub fn ln_1p(self) -> Self {
        let inv = 1.0 / (1.0 + self.val);
        Self::chain2(self.val.ln_1p(), inv, -inv * inv, self.der, self.hes)
    }

    #[inline(always)]
    pub fn exp(self) -> Self {
        let e = self.val.exp();
        Self::chain2(e, e, e, self.der, self.hes)
    }

    #[inline(always)]
    pub fn expm1(self) -> Self {
        let e1 = self.val.exp_m1();
        let e = self.val.exp();
        Self::chain2(e1, e, e, self.der, self.hes)
    }

    #[inline(always)]
    pub fn powf(self, p: f64) -> Self {
        if self.val == 0.0 && p > 0.0 {
            Self::constant(0.0)
        } else {
            let v = self.val.powf(p);
            let fp = p * self.val.powf(p - 1.0);
            let fpp = p * (p - 1.0) * self.val.powf(p - 2.0);
            Self::chain2(v, fp, fpp, self.der, self.hes)
        }
    }

    #[inline(always)]
    pub fn powi(self, n: i32) -> Self {
        if n == 0 {
            Self::constant(1.0)
        } else if self.val == 0.0 && n > 0 {
            Self::constant(0.0)
        } else {
            let nf = n as f64;
            let v = self.val.powi(n);
            let fp = nf * self.val.powi(n - 1);
            let fpp = if n == 1 {
                0.0
            } else {
                nf * (nf - 1.0) * self.val.powi(n - 2)
            };
            Self::chain2(v, fp, fpp, self.der, self.hes)
        }
    }

    #[inline(always)]
    pub fn asinh(self) -> Self {
        let s2 = 1.0 + self.val * self.val;
        let s = s2.sqrt();
        let fp = 1.0 / s;
        let fpp = -self.val / (s2 * s);
        Self::chain2(self.val.asinh(), fp, fpp, self.der, self.hes)
    }

    #[inline(always)]
    pub fn atan(self) -> Self {
        let d = 1.0 + self.val * self.val;
        let fp = 1.0 / d;
        let fpp = -2.0 * self.val / (d * d);
        Self::chain2(self.val.atan(), fp, fpp, self.der, self.hes)
    }

    #[inline(always)]
    pub fn tanh(self) -> Self {
        let t = self.val.tanh();
        let sech2 = 1.0 - t * t;
        Self::chain2(t, sech2, -2.0 * t * sech2, self.der, self.hes)
    }

    #[inline(always)]
    pub fn erf(self) -> Self {
        let val = libm::erf(self.val);
        let fp = (2.0 / std::f64::consts::PI.sqrt()) * (-self.val * self.val).exp();
        let fpp = -2.0 * self.val * fp;
        Self::chain2(val, fp, fpp, self.der, self.hes)
    }
}

impl<const N: usize> Add for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        let mut der = [0.0; N];
        let mut hes = [[0.0; N]; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] + rhs.der[i];
            let mut j = i;
            while j < N {
                let h = self.hes[i][j] + rhs.hes[i][j];
                hes[i][j] = h;
                hes[j][i] = h;
                j += 1;
            }
            i += 1;
        }
        Self {
            val: self.val + rhs.val,
            der,
            hes,
        }
    }
}

impl<const N: usize> Add<f64> for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: f64) -> Self {
        Self {
            val: self.val + rhs,
            der: self.der,
            hes: self.hes,
        }
    }
}

impl<const N: usize> Add<Dual2<N>> for f64 {
    type Output = Dual2<N>;
    #[inline(always)]
    fn add(self, rhs: Dual2<N>) -> Dual2<N> {
        rhs + self
    }
}

impl<const N: usize> Sub for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        let mut der = [0.0; N];
        let mut hes = [[0.0; N]; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] - rhs.der[i];
            let mut j = i;
            while j < N {
                let h = self.hes[i][j] - rhs.hes[i][j];
                hes[i][j] = h;
                hes[j][i] = h;
                j += 1;
            }
            i += 1;
        }
        Self {
            val: self.val - rhs.val,
            der,
            hes,
        }
    }
}

impl<const N: usize> Sub<f64> for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: f64) -> Self {
        Self {
            val: self.val - rhs,
            der: self.der,
            hes: self.hes,
        }
    }
}

impl<const N: usize> Sub<Dual2<N>> for f64 {
    type Output = Dual2<N>;
    #[inline(always)]
    fn sub(self, rhs: Dual2<N>) -> Dual2<N> {
        let mut der = [0.0; N];
        let mut hes = [[0.0; N]; N];
        let mut i = 0;
        while i < N {
            der[i] = -rhs.der[i];
            let mut j = i;
            while j < N {
                let h = -rhs.hes[i][j];
                hes[i][j] = h;
                hes[j][i] = h;
                j += 1;
            }
            i += 1;
        }
        Dual2 {
            val: self - rhs.val,
            der,
            hes,
        }
    }
}

impl<const N: usize> Neg for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        0.0 - self
    }
}

impl<const N: usize> Mul for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        let mut der = [0.0; N];
        let mut hes = [[0.0; N]; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] * rhs.val + self.val * rhs.der[i];
            let mut j = i;
            while j < N {
                let h = self.hes[i][j] * rhs.val
                    + self.der[i] * rhs.der[j]
                    + self.der[j] * rhs.der[i]
                    + self.val * rhs.hes[i][j];
                hes[i][j] = h;
                hes[j][i] = h;
                j += 1;
            }
            i += 1;
        }
        Self {
            val: self.val * rhs.val,
            der,
            hes,
        }
    }
}

impl<const N: usize> Mul<f64> for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: f64) -> Self {
        let mut der = [0.0; N];
        let mut hes = [[0.0; N]; N];
        let mut i = 0;
        while i < N {
            der[i] = self.der[i] * rhs;
            let mut j = i;
            while j < N {
                let h = self.hes[i][j] * rhs;
                hes[i][j] = h;
                hes[j][i] = h;
                j += 1;
            }
            i += 1;
        }
        Self {
            val: self.val * rhs,
            der,
            hes,
        }
    }
}

impl<const N: usize> Mul<Dual2<N>> for f64 {
    type Output = Dual2<N>;
    #[inline(always)]
    fn mul(self, rhs: Dual2<N>) -> Dual2<N> {
        rhs * self
    }
}

impl<const N: usize> Div for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, rhs: Self) -> Self {
        self * rhs.recip()
    }
}

impl<const N: usize> Div<f64> for Dual2<N> {
    type Output = Self;
    #[inline(always)]
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, rhs: f64) -> Self {
        self * (1.0 / rhs)
    }
}

impl<const N: usize> Div<Dual2<N>> for f64 {
    type Output = Dual2<N>;
    #[inline(always)]
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, rhs: Dual2<N>) -> Dual2<N> {
        rhs.recip() * self
    }
}

