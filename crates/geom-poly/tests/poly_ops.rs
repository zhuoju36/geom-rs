use geom_poly::{
    delete_faces, explode_mesh, extrude_faces, join_meshes, merge_faces, transform_subobjects,
    unweld_edges, unweld_mesh, weld_mesh, PolyError, PolyHalfEdge, PolyMesh, PolyTransformSpec,
    SubObjectTarget, TriCache,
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
        vec![3, 2, 1, 0], // bottom (-Z)
        vec![4, 5, 6, 7], // top (+Z)
        vec![0, 1, 5, 4], // front (-Y)
        vec![1, 2, 6, 5], // right (+X)
        vec![2, 3, 7, 6], // back (+Y)
        vec![3, 0, 4, 7], // left (-X)
    ];
    PolyMesh::from_faces(positions, &faces).unwrap()
}

fn two_adjacent_quads() -> PolyMesh {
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
fn extrude_quad_face_on_cube_preserves_manifold_closed_euler_and_volume() {
    let cube = unit_quad_cube();
    // 挤出顶面 +1.0 Z：生成 4 个侧壁 quad + 提升顶面。
    let extruded = extrude_faces(&cube, &[1], None, Some(1.0)).unwrap();
    let counts = extruded.counts();
    assert_eq!(counts.face_count, 10);
    assert_eq!(counts.quad_face_count, 10);
    assert_eq!(counts.vertex_count, 12);

    let he = PolyHalfEdge::build(&extruded).unwrap();
    let stats = he.stats();
    assert_eq!(stats.boundary_edge_count, 0);
    assert_eq!(stats.non_manifold_edge_count, 0);
    assert_eq!(stats.inverted_shared_edge_count, 0);
    assert_eq!(stats.euler_characteristic, 2);
    assert!((extruded.signed_volume().unwrap() - 2.0).abs() < 1e-9);
}

#[test]
fn merge_adjacent_quads_produces_six_sided_polygon_and_rejects_disconnected() {
    let quads = two_adjacent_quads();
    let merged = merge_faces(&quads, &[0, 1]).unwrap();
    // 外边界是 6 条边 [0,1,2,3,4,5]，合并成 1 个 6-gon，顶点数 6。
    assert_eq!(merged.face_count(), 1);
    assert_eq!(merged.face_slice(0).unwrap().len(), 6);
    assert!((merged.area().unwrap() - 2.0).abs() < 1e-9);

    // 不相邻的两对面不能直接合并。
    let cube = unit_quad_cube();
    let err = merge_faces(&cube, &[0, 1]).unwrap_err();
    assert!(matches!(err, PolyError::OperationFailed(_)));
}

#[test]
fn delete_face_and_transform_face_keep_quad_topology() {
    let cube = unit_quad_cube();
    let open = delete_faces(&cube, &[0]).unwrap();
    assert_eq!(open.counts().face_count, 5);
    assert_eq!(open.counts().quad_face_count, 5);

    let he_open = PolyHalfEdge::build(&open).unwrap();
    assert_eq!(he_open.stats().boundary_edge_count, 4);
    assert_eq!(he_open.stats().non_manifold_edge_count, 0);

    // 拉伸顶面 (+1 Z) 不撕裂侧面拓扑。
    let stretched = transform_subobjects(
        &cube,
        &SubObjectTarget::Faces(vec![1]),
        &PolyTransformSpec {
            translate: Some([0.0, 0.0, 1.0]),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(stretched.counts().face_count, 6);
    assert_eq!(stretched.counts().vertex_count, 8);
    assert!((stretched.signed_volume().unwrap() - 2.0).abs() < 1e-9);
}

#[test]
fn unweld_preserves_connectivity_and_separates_render_normals_while_weld_merges_them() {
    let cube = unit_quad_cube();
    let unwelded = unweld_mesh(&cube, 30.0).unwrap();
    // 位置顶点与半边邻接完全不撕裂！
    assert_eq!(unwelded.positions.len(), 8);
    assert!(unwelded.corner_normals.is_some());
    let he = PolyHalfEdge::build(&unwelded).unwrap();
    let stats = he.stats();
    assert_eq!(stats.boundary_edge_count, 0);
    assert_eq!(stats.non_manifold_edge_count, 0);
    assert_eq!(stats.euler_characteristic, 2);

    // 渲染展开支持硬边 24 角法向。
    let cache = TriCache::build(&unwelded).unwrap();
    let render = cache.expand_render_buffers(&unwelded).unwrap();
    assert_eq!(render.positions.len(), 36); // 12 triangles * 3 corners

    // Weld(120°) 重新合并 90° 二面角折痕。
    let rewelded = weld_mesh(&unwelded, 120.0, 0.0).unwrap();
    assert!(rewelded.corner_normals.is_none());

    // 仅拆开顶面环边：4 边 -> 形成顶面折痕壳，其它 5 个面保持平滑连通。
    let edge_unwelded = unweld_edges(&cube, &[[4, 5], [5, 6], [6, 7], [7, 4]]).unwrap();
    let shells = explode_mesh(&edge_unwelded, false).unwrap();
    assert_eq!(shells.len(), 2);
}

#[test]
fn join_and_explode_roundtrip_two_disjoint_meshes() {
    let box_a = unit_quad_cube();
    let box_b = transform_subobjects(
        &box_a,
        &SubObjectTarget::All,
        &PolyTransformSpec {
            translate: Some([5.0, 0.0, 0.0]),
            ..Default::default()
        },
    )
    .unwrap();

    let joined = join_meshes(&[box_a.clone(), box_b.clone()], None).unwrap();
    assert_eq!(joined.counts().face_count, 12);
    assert_eq!(joined.counts().quad_face_count, 12);

    let pieces = explode_mesh(&joined, false).unwrap();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].counts().face_count, 6);
    assert_eq!(pieces[1].counts().face_count, 6);
}
