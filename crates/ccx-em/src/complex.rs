//! Minimal complex arithmetic (no external dependency).
//!
//! CalculiX represents a steady-state harmonic (AC) electromagnetic solution
//! as the block system `<K -wM; wM K>{U_R; U_I} = {F; 0}`
//! (`../src/mafillfreq_em.f`), i.e. as the complex system
//! `(K + i w M) U = F` with `U = U_R + i U_I`. This module provides just
//! enough of a complex type to write that system down.

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// A complex number with `f64` real and imaginary parts.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Complex {
    /// Real part.
    pub re: f64,
    /// Imaginary part.
    pub im: f64,
}

impl Complex {
    /// The additive neutral element.
    pub const ZERO: Complex = Complex { re: 0.0, im: 0.0 };
    /// The multiplicative neutral element.
    pub const ONE: Complex = Complex { re: 1.0, im: 0.0 };
    /// The imaginary unit.
    pub const I: Complex = Complex { re: 0.0, im: 1.0 };

    /// `re + i im`.
    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    /// A real value as a complex number.
    pub const fn from_real(re: f64) -> Self {
        Self { re, im: 0.0 }
    }

    /// The complex conjugate.
    pub const fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    /// `|z|^2`.
    pub fn norm_sqr(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    /// `|z|`.
    pub fn abs(self) -> f64 {
        self.norm_sqr().sqrt()
    }

    /// `true` when both parts are finite.
    pub fn is_finite(self) -> bool {
        self.re.is_finite() && self.im.is_finite()
    }

    /// Multiplication by a real scalar.
    pub fn scale(self, s: f64) -> Self {
        Self {
            re: self.re * s,
            im: self.im * s,
        }
    }
}

impl From<f64> for Complex {
    fn from(v: f64) -> Self {
        Self::from_real(v)
    }
}

impl Add for Complex {
    type Output = Complex;
    fn add(self, rhs: Self) -> Self {
        Self {
            re: self.re + rhs.re,
            im: self.im + rhs.im,
        }
    }
}

impl Sub for Complex {
    type Output = Complex;
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: self.re - rhs.re,
            im: self.im - rhs.im,
        }
    }
}

impl Neg for Complex {
    type Output = Complex;
    fn neg(self) -> Self {
        Self {
            re: -self.re,
            im: -self.im,
        }
    }
}

impl Mul for Complex {
    type Output = Complex;
    fn mul(self, rhs: Self) -> Self {
        Self {
            re: self.re * rhs.re - self.im * rhs.im,
            im: self.re * rhs.im + self.im * rhs.re,
        }
    }
}

impl Mul<f64> for Complex {
    type Output = Complex;
    fn mul(self, rhs: f64) -> Self {
        self.scale(rhs)
    }
}

impl Div for Complex {
    type Output = Complex;
    fn div(self, rhs: Self) -> Self {
        // Smith's algorithm keeps the result accurate when the denominator
        // has very different real and imaginary magnitudes.
        if rhs.re.abs() >= rhs.im.abs() {
            let r = rhs.im / rhs.re;
            let d = rhs.re + rhs.im * r;
            Self {
                re: (self.re + self.im * r) / d,
                im: (self.im - self.re * r) / d,
            }
        } else {
            let r = rhs.re / rhs.im;
            let d = rhs.re * r + rhs.im;
            Self {
                re: (self.re * r + self.im) / d,
                im: (self.im * r - self.re) / d,
            }
        }
    }
}

impl AddAssign for Complex {
    fn add_assign(&mut self, rhs: Self) {
        self.re += rhs.re;
        self.im += rhs.im;
    }
}

impl SubAssign for Complex {
    fn sub_assign(&mut self, rhs: Self) {
        self.re -= rhs.re;
        self.im -= rhs.im;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arithmetic() {
        let a = Complex::new(3.0, -4.0);
        let b = Complex::new(-1.0, 2.0);
        assert_eq!(a + b, Complex::new(2.0, -2.0));
        assert_eq!(a - b, Complex::new(4.0, -6.0));
        assert_eq!(a * b, Complex::new(5.0, 10.0));
        assert_eq!(a.conj(), Complex::new(3.0, 4.0));
        assert!((a.abs() - 5.0).abs() < 1e-15);
    }

    #[test]
    fn division_is_exact_enough() {
        let a = Complex::new(1.0, 2.0);
        let b = Complex::new(3.0, -7.0);
        let q = a / b;
        let back = q * b;
        assert!((back.re - 1.0).abs() < 1e-14);
        assert!((back.im - 2.0).abs() < 1e-14);
        // Extreme ratio of magnitudes.
        let tiny = Complex::new(1e-30, 1.0);
        let q = a / tiny;
        let back = q * tiny;
        assert!((back.re - 1.0).abs() < 1e-12);
        assert!((back.im - 2.0).abs() < 1e-12);
    }

    #[test]
    fn scalar_multiplication() {
        let a = Complex::new(1.5, -2.0);
        assert_eq!(a * 2.0, Complex::new(3.0, -4.0));
        assert_eq!(Complex::I * Complex::I, -Complex::ONE);
    }
}
