//! CasADi: nonlinear optimization and algorithmic differentiation
#![allow(clippy::all, non_camel_case_types, non_snake_case)]

include!(concat!(env!("CASADI_RUST_GEN"), "/casadi.rs"));

mod buffer;
mod catch;
mod conv;
mod eval;
mod fmt;
mod index;
mod matrix;
mod ops;
mod opti;

pub use catch::catch;
pub use eval::{Args, Elem, EvalArgs, EvalOut, Target};
pub use rt::{Dict, Error, Value};
pub use index::{step, At, Idx, Index};
pub use matrix::Matrix;
/// Python's fabs
pub use self::abs as fabs;
/// Values by name, as casadi's DMDict/SXDict/MXDict
pub type DMDict = std::collections::BTreeMap<String, DM>;
pub type SXDict = std::collections::BTreeMap<String, SX>;
pub type MXDict = std::collections::BTreeMap<String, MX>;

// casadi is built with atomic reference counts and thread-safe evaluation
unsafe impl Send for Function {}
unsafe impl Sync for Function {}
unsafe impl Send for Callback {}
unsafe impl Sync for Callback {}
