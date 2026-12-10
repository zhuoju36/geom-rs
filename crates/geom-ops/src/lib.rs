#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]

pub mod construct;
pub mod curve;
pub mod error;
pub mod face;
pub mod offset;
pub mod patch;
pub mod pipe;
pub mod ray_surface;
pub mod raycast;
pub mod sew;
pub mod snapshot;
pub mod surface_edit;
pub mod surface_normalize;
pub mod surface_shape;
pub mod sweep;
pub mod uv;
pub mod uv_project;

pub use construct::{
    box_solid, brep_bounds, cone_solid, cylinder_solid, edge_trim_counts, extrude_solid,
    extrude_surface, loft_solid, loft_solid_with_options, loft_surface, loft_surface_with_options,
    naked_edges, revolve_solid, revolve_surface, solid_area, solid_centroid, solid_volume,
    torus_solid, transform_solid, Bounds, LoftOptions, CONSTRUCT_TOLERANCE,
};
pub use curve::{
    curve_domain, curve_evaluate, curve_is_closed, curve_is_periodic, curve_tangent, extend_curve,
    join_curves, reverse_curve, safe_domain, split_curve, split_curve_with_domains, trim_curve,
    trim_curve_with_domains, CurveDomainMap, CurveEnd, ExtendMode, MappedCurve, TrimMode,
};
pub use error::{OpsError, OpsResult};
pub use face::{
    add_circle_hole, add_hole, explode, join_faces, split_face, trim_face, untrim_face,
    HoleOptions, JoinReport, SplitDirection, SplitOptions, SplitReport, SplitSpec, TrimCurve,
    TrimOptions, TrimSide, UntrimReport,
};
pub use offset::{
    offset_curve, offset_curve_with_options, offset_surface, offset_surface_default,
    offset_surface_report, offset_surface_with_options, OffsetOptions, OffsetReport, OffsetSide,
    SurfaceOffsetOptions, SurfaceOffsetReport,
};
pub use patch::{patch_surface, PatchError, PatchResult};
pub use pipe::{pipe_curve, pipe_curve_mitered, ClosedMode, PipeOptions};
pub use ray_surface::{
    ray_surface, ray_surface_all, RaySurfaceError, RaySurfaceHit, RaySurfaceOptions,
};
pub use raycast::{
    raycast_brep, raycast_brep_with_options, RayHit, RaycastError, RaycastOptions, RaycastScene,
};
pub use sew::{cap_boundaries, sew_faces, sew_faces_open, CapOptions};
pub use snapshot::{
    capture, capture_faces, capture_faces_with_edge_tolerance, capture_with_edge_tolerance,
    restore, BrepSnapshot, EdgeTopology, RestoreError, RestoreErrorKind, SnapshotBounds,
    TopologySummary, CODEC,
};
pub use surface_edit::{
    curve_to_uv_curve, face_area, face_natural_domain, face_outer_uv_loop, face_uv_loops,
    natural_domain_from_polygon, project_curve_to_surface, project_curve_to_surface_along,
    sample_pcurve, sample_surface_segment, AlongProjectionHit, AlongProjectionOptions,
    AlongProjectionReport, AlongProjectionSample, CurveProjectionReport, ProjectedSample,
    ProjectionOptions, UvLoop,
};
pub use surface_normalize::{needs_normalize, surface_to_nurbs, surfaces_to_nurbs};
pub use surface_shape::{edge_face_ids, edge_polyline, planar_face_from_polygon, seam_edge_count};
pub use sweep::{rail_revolve, sweep1, sweep2, ClosedRailPolicy, RailRevolveOptions, SweepOptions};
pub use uv::{SegmentCross, Uv};
pub use uv_project::{unwrap_near, UvProjector};
