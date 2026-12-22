//! Two independent right-hand sides follow the same sparse traversal.
//! Keeping their values together lets LLVM generate packed f64 arithmetic
//! without changing the order of reductions within either report.

use std::ops::{Add, AddAssign, Mul, Sub, SubAssign};

pub(super) trait Lanes:
    Copy
    + Default
    + From<f64>
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + AddAssign
    + SubAssign
{
    fn positive(self) -> bool;
    fn inv_sqrt(self) -> Self;
}

impl Lanes for f64 {
    #[inline]
    fn positive(self) -> bool {
        self > 0.0
    }
    #[inline]
    fn inv_sqrt(self) -> Self {
        self.sqrt().recip()
    }
}

#[derive(Clone, Copy, Default)]
#[repr(C, align(16))]
pub(super) struct Pair(pub [f64; 2]);

impl From<f64> for Pair {
    #[inline]
    fn from(x: f64) -> Self {
        Self([x; 2])
    }
}
impl Add for Pair {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        Self([self.0[0] + b.0[0], self.0[1] + b.0[1]])
    }
}
impl Sub for Pair {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        Self([self.0[0] - b.0[0], self.0[1] - b.0[1]])
    }
}
impl Mul for Pair {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        Self([self.0[0] * b.0[0], self.0[1] * b.0[1]])
    }
}
impl AddAssign for Pair {
    #[inline]
    fn add_assign(&mut self, b: Self) {
        *self = *self + b;
    }
}
impl SubAssign for Pair {
    #[inline]
    fn sub_assign(&mut self, b: Self) {
        *self = *self - b;
    }
}
impl Lanes for Pair {
    #[inline]
    fn positive(self) -> bool {
        (self.0[0] > 0.0) & (self.0[1] > 0.0)
    }
    #[inline]
    fn inv_sqrt(self) -> Self {
        Self(self.0.map(|x| x.sqrt().recip()))
    }
}
