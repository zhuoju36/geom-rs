use geom_poly::{
    collapse_edge, knife_cut_plane, loop_cut, split_face_by_plane, split_face_by_vertices,
    PolyError, PolyHalfEdge, PolyMesh,
};

fn unit_quad_cube() -> PolyMesh {
    let positions = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let faces = vec![
        vec![3, 2, 1, 0], // 0 bottom
        vec![4, 5, 6, 7], // 1 top
        vec![0, 1, 5, 4], // 2 front
        vec![1, 2, 6, 5], // 3 right
        vec![2, 3, 7, 6], // 4 back
        vec![3, 0, 4, 7], // 5 left
    ];
    PolyMesh::from_faces(positions, &faces).unwrap()
}

fn quad_strip_2x1() -> PolyMesh {
    PolyMesh::from_faces(
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        &[vec![0, 1, 4, 5], vec![1, 2, 3, 4]],
    )
    .unwrap()
}

#[test]
fn split_face_by_vertices_and_by_plane_keep_manifold_without_t_junctions() {
    let cube = unit_quad_cube();
    // 对顶面 quad [4,5,6,7] 按对角顶点 4-6 剖分成两个三角形。
    let tri_top = split_face_by_vertices(&cube, 1, 4, 6).unwrap();
    assert_eq!(tri_top.face_count(), 7);
    let he = PolyHalfEdge::build(&tri_top).unwrap();
    assert_eq!(he.stats().boundary_edge_count, 0);
    assert_eq!(he.stats().non_manifold_edge_count, 0);
    assert_eq!(he.stats().euler_characteristic, 2);

    // 平面 x=0.5 仅切顶面（face 1）：共享边自动给前/后面插入中点（4->5-gon），消除 T-junction！
    let single_plane = split_face_by_plane(&cube, 1, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
    let he2 = PolyHalfEdge::build(&single_plane).unwrap();
    assert_eq!(single_plane.face_count(), 7);
    assert_eq!(he2.stats().boundary_edge_count, 0);
    assert_eq!(he2.stats().non_manifold_edge_count, 0);
    assert_eq!(he2.stats().euler_characteristic, 2);
}

#[test]
fn knife_cut_whole_cube_slices_ring_into_ten_quads() {
    let cube = unit_quad_cube();
    // 沿 x=0.5 切穿整个立方体（穿过 bottom/top/front/back 四个面）：6 面 -> 10 个四边面，闭合流形 Euler=2。
    let cut = knife_cut_plane(&cube, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], None).unwrap();
    let counts = cut.counts();
    assert_eq!(counts.face_count, 10);
    assert_eq!(counts.quad_face_count, 10);
    let he = PolyHalfEdge::build(&cut).unwrap();
    assert_eq!(he.stats().boundary_edge_count, 0);
    assert_eq!(he.stats().non_manifold_edge_count, 0);
    assert_eq!(he.stats().euler_characteristic, 2);
}

#[test]
fn loop_cut_walks_closed_quad_ring_on_cube_and_open_strip() {
    let cube = unit_quad_cube();
    // 从垂直棱 [0, 4] 开始 Loop Cut，绕立方体四面一圈生成闭合 4 段插边（10 quads, Euler=2）。
    let cut_cube = loop_cut(&cube, [0, 4], 0.5).unwrap();
    assert_eq!(cut_cube.counts().face_count, 10);
    assert_eq!(cut_cube.counts().quad_face_count, 10);
    let he_cube = PolyHalfEdge::build(&cut_cube).unwrap();
    assert_eq!(he_cube.stats().boundary_edge_count, 0);
    assert_eq!(he_cube.stats().non_manifold_edge_count, 0);
    assert_eq!(he_cube.stats().euler_characteristic, 2);

    // 开放条带两张四边面：沿共边 [1, 4] 切分应穿两张四边面变成 4 张四边面。
    let strip = quad_strip_2x1();
    let cut_strip = loop_cut(&strip, [0, 5], 0.25).unwrap();
    assert_eq!(cut_strip.counts().face_count, 4);
    assert_eq!(cut_strip.counts().quad_face_count, 4);
    assert_eq!(
        PolyHalfEdge::build(&cut_strip)
            .unwrap()
            .stats()
            .non_manifold_edge_count,
        0
    );
}

#[test]
fn collapse_edge_reduces_quad_to_tri_and_rejects_tetrahedron_pinch() {
    let strip = quad_strip_2x1();
    // 坍缩右面顶边 [2, 3]：右四边面缩成三边面，总边数减少、无非流形边。
    let collapsed = collapse_edge(&strip, [2, 3], 0.5).unwrap();
    assert_eq!(collapsed.counts().face_count, 2);
    assert_eq!(collapsed.counts().quad_face_count, 1);
    assert_eq!(collapsed.counts().triangle_face_count, 1);
    assert_eq!(
        PolyHalfEdge::build(&collapsed)
            .unwrap()
            .stats()
            .non_manifold_edge_count,
        0
    );

    // 单位四边体直接坍缩底边 [0, 1]：在 quad 面下，[0,1] 的邻接点有公共三角形以外的闭合风险？
    // 验证四面体（最小闭合三角多面体）坍缩任一边必定因 Link Condition / 退化面被明确拒绝！
    let tet = PolyMesh::from_faces(
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.5, 1.0, 0.0],
            [0.5, 0.5, 1.0],
        ],
        &[vec![0, 2, 1], vec![0, 1, 3], vec![1, 2, 3], vec![2, 0, 3]],
    )
    .unwrap();
    let err = collapse_edge(&tet, [0, 1], 0.5).unwrap_err();
    assert!(matches!(err, PolyError::OperationFailed(_)));
}
