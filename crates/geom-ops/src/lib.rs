#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]

pub mod curve;
pub mod error;
pub mod face;
pub mod surface_edit;
pub mod uv;

pub use curve::{
    curve_domain, curve_evaluate, curve_is_closed, curve_is_periodic, curve_tangent, extend_curve,
    join_curves, reverse_curve, safe_domain, split_curve, trim_curve, CurveEnd, ExtendMode,
    TrimMode,
};
pub use error::{OpsError, OpsResult};
pub use face::{
    add_circle_hole, add_hole, explode, join_faces, split_face, trim_face, untrim_face,
    HoleOptions, JoinReport, SplitDirection, SplitOptions, SplitReport, SplitSpec, TrimCurve,
    TrimOptions, TrimSide, UntrimReport,
};
pub use surface_edit::{
    curve_to_uv_curve, face_area, face_natural_domain, face_outer_uv_loop, face_uv_loops,
    natural_domain_from_polygon, project_curve_to_surface, sample_pcurve, sample_surface_segment,
    CurveProjectionReport, ProjectedSample, ProjectionOptions, UvLoop,
};
pub use uv::{SegmentCross, Uv};
