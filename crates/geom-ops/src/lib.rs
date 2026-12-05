#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]

pub mod curve;
pub mod error;

pub use curve::{
    curve_domain, curve_evaluate, curve_is_closed, curve_is_periodic, curve_tangent, extend_curve,
    join_curves, reverse_curve, safe_domain, split_curve, trim_curve, CurveEnd, ExtendMode,
    TrimMode,
};
pub use error::{OpsError, OpsResult};
