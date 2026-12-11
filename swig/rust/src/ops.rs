//! Elementwise arithmetic operators; mtimes is the matrix product
use crate::{fmod, minus, plus, rdivide, times, Sparsity, DM, MX, SX};
use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Sub, SubAssign};

macro_rules! binop {
    ($L:ty, $R:ty => $O:ty) => {
        binop!(@ Add add plus $L, $R => $O);
        binop!(@ Sub sub minus $L, $R => $O);
        binop!(@ Mul mul times $L, $R => $O);
        binop!(@ Div div rdivide $L, $R => $O);
        binop!(@ Rem rem trunc_rem $L, $R => $O);
    };
    (@ $Tr:ident $m:ident $f:ident $L:ty, $R:ty => $O:ty) => {
        impl $Tr<&$R> for &$L {
            type Output = $O;
            fn $m(self, r: &$R) -> $O {
                $f(self, r)
            }
        }
        impl $Tr<$R> for &$L {
            type Output = $O;
            fn $m(self, r: $R) -> $O {
                $f(self, &r)
            }
        }
        impl $Tr<&$R> for $L {
            type Output = $O;
            fn $m(self, r: &$R) -> $O {
                $f(&self, r)
            }
        }
        impl $Tr<$R> for $L {
            type Output = $O;
            fn $m(self, r: $R) -> $O {
                $f(&self, &r)
            }
        }
    };
}

/// Rust's % on f64: the remainder has the sign of the dividend, as fmod
trait TruncRem<R> {
    type Output;
    fn trunc_rem(&self, r: &R) -> Self::Output;
}

macro_rules! trunc_rem {
    ($L:ty, $R:ty => $O:ty) => {
        impl TruncRem<$R> for $L {
            type Output = $O;
            fn trunc_rem(&self, r: &$R) -> $O {
                fmod(self, r)
            }
        }
    };
}

fn trunc_rem<L: TruncRem<R>, R>(l: &L, r: &R) -> L::Output {
    l.trunc_rem(r)
}

macro_rules! assignop {
    ($L:ty, $R:ty) => {
        assignop!(@ AddAssign add_assign plus $L, $R);
        assignop!(@ SubAssign sub_assign minus $L, $R);
        assignop!(@ MulAssign mul_assign times $L, $R);
        assignop!(@ DivAssign div_assign rdivide $L, $R);
        assignop!(@ RemAssign rem_assign trunc_rem $L, $R);
    };
    (@ $Tr:ident $m:ident $f:ident $L:ty, $R:ty) => {
        impl $Tr<&$R> for $L {
            fn $m(&mut self, r: &$R) {
                *self = $f(&*self, r);
            }
        }
        impl $Tr<$R> for $L {
            fn $m(&mut self, r: $R) {
                *self = $f(&*self, &r);
            }
        }
    };
}

macro_rules! neg {
    ($T:ty) => {
        impl Neg for &$T {
            type Output = $T;
            fn neg(self) -> $T {
                self.uminus()
            }
        }
        impl Neg for $T {
            type Output = $T;
            fn neg(self) -> $T {
                self.uminus()
            }
        }
    };
}

macro_rules! arith {
    ($($L:ty, $R:ty => $O:ty;)*) => {$(
        trunc_rem!($L, $R => $O);
        binop!($L, $R => $O);
    )*};
}

arith! {
    DM, DM => DM;
    DM, f64 => DM;
    f64, DM => DM;
    SX, SX => SX;
    SX, DM => SX;
    DM, SX => SX;
    SX, f64 => SX;
    f64, SX => SX;
    MX, MX => MX;
    MX, DM => MX;
    DM, MX => MX;
    MX, f64 => MX;
    f64, MX => MX;
    DM, i32 => DM;
    i32, DM => DM;
    SX, i32 => SX;
    i32, SX => SX;
    MX, i32 => MX;
    i32, MX => MX;
}

assignop!(DM, DM);
assignop!(DM, f64);
assignop!(DM, i32);
assignop!(SX, SX);
assignop!(SX, DM);
assignop!(SX, f64);
assignop!(SX, i32);
assignop!(MX, MX);
assignop!(MX, DM);
assignop!(MX, f64);
assignop!(MX, i32);

neg!(DM);
neg!(SX);
neg!(MX);

/// Equal patterns, as Python's ==
impl PartialEq for Sparsity {
    fn eq(&self, other: &Sparsity) -> bool {
        self.is_equal(other)
    }
}

impl Eq for Sparsity {}
