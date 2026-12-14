use geom_poly::{
    parse_obj, parse_ply, validate_poly_mesh, write_obj, write_ply, PolyError, PolyHalfEdge,
    PolyMesh, TriCache,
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
        vec![0, 3, 2, 1], // z=0
        vec![4, 5, 6, 7], // z=1
        vec![0, 1, 5, 4], // y=0
        vec![1, 2, 6, 5], // x=1
        vec![2, 3, 7, 6], // y=1
        vec![3, 0, 4, 7], // x=0
    ];
    PolyMesh::from_faces(positions, &faces).unwrap()
}

#[test]
fn quad_cube_metrics_topology_and_edges() {
    let mesh = unit_quad_cube();
    let counts = mesh.counts();
    assert_eq!(counts.vertex_count, 8);
    assert_eq!(counts.face_count, 6);
    assert_eq!(counts.triangle_face_count, 0);
    assert_eq!(counts.quad_face_count, 6);
    assert_eq!(counts.ngon_face_count, 0);

    assert!((mesh.area().unwrap() - 6.0).abs() < 1e-12);
    assert!((mesh.signed_volume().unwrap() - 1.0).abs() < 1e-12);

    let he = PolyHalfEdge::build(&mesh).unwrap();
    let stats = he.stats();
    assert_eq!(stats.undirected_edge_count, 12);
    assert_eq!(stats.boundary_edge_count, 0);
    assert_eq!(stats.non_manifold_edge_count, 0);
    assert_eq!(stats.inverted_shared_edge_count, 0);
    assert_eq!(stats.euler_characteristic, 2);
    assert_eq!(he.face_neighbors(&mesh, 0), vec![2, 3, 4, 5]);

    let cache = TriCache::build(&mesh).unwrap();
    assert_eq!(cache.indices.len(), 12);
    assert_eq!(cache.face_of_triangle.len(), 12);
    assert_eq!(cache.poly_edges.len(), 12);
    assert!(cache.face_of_triangle.iter().all(|&f| f < 6));
}

#[test]
fn arbitrary_ngon_including_concave_l_shape_ear_clips_exact_area() {
    // 凹 L 形六边形：2x2 正方形缺右上角 1x1 → 面积应精确为 3.0，而非凸包 3.5/4.0。
    let l_positions = vec![
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [0.0, 2.0, 0.0],
    ];
    let l_mesh = PolyMesh::from_faces(l_positions, &[vec![0, 1, 2, 3, 4, 5]]).unwrap();
    assert_eq!(l_mesh.counts().ngon_face_count, 1);
    assert!((l_mesh.area().unwrap() - 3.0).abs() < 1e-12);

    // 8 边形（突破原 3..=6 限制，验证 Rhino 柱帽等任意 N 边面）。
    let oct_positions: Vec<[f64; 3]> = (0..8)
        .map(|k| {
            let a = std::f64::consts::TAU * (k as f64) / 8.0;
            [a.cos(), a.sin(), 0.0]
        })
        .collect();
    let oct_mesh = PolyMesh::from_faces(oct_positions, &[vec![0, 1, 2, 3, 4, 5, 6, 7]]).unwrap();
    assert_eq!(oct_mesh.counts().ngon_face_count, 1);
    let expected_area = 4.0 * (std::f64::consts::FRAC_PI_4).sin();
    assert!((oct_mesh.area().unwrap() - expected_area).abs() < 1e-10);
    let cache = TriCache::build(&oct_mesh).unwrap();
    assert_eq!(cache.indices.len(), 6);
    assert_eq!(cache.poly_edges.len(), 8);
}

#[test]
fn corner_normals_preserve_sharp_creases_without_breaking_halfedge_topology() {
    let base = unit_quad_cube();
    let face_normals = [
        [0.0, 0.0, -1.0],
        [0.0, 0.0, 1.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ];
    let mut cn = Vec::new();
    for n in face_normals {
        for _ in 0..4 {
            cn.push(n);
        }
    }
    let unwelded = base.with_corner_normals(cn).unwrap();
    // 拓扑连通仍完整（Unweld 不把箱体拆成 6 块孤立面）。
    let stats = PolyHalfEdge::build(&unwelded).unwrap().stats();
    assert_eq!(stats.boundary_edge_count, 0);
    assert_eq!(stats.euler_characteristic, 2);

    // 渲染展开按角拆点：12 三角 * 3 角 = 36 个展开顶点与精确面法向。
    let cache = TriCache::build(&unwelded).unwrap();
    let buffers = cache.expand_render_buffers(&unwelded).unwrap();
    assert_eq!(buffers.positions.len(), 36);
    assert_eq!(buffers.normals.len(), 36);
    assert_eq!(buffers.indices.len(), 12);
    assert_eq!(buffers.normals[0], [0.0, 0.0, -1.0]);
    assert_eq!(buffers.normals[6], [0.0, 0.0, 1.0]);
}

#[test]
fn validation_rejects_broken_csr_and_corners() {
    assert!(matches!(
        PolyMesh::from_faces(vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[vec![0, 1]]),
        Err(PolyError::InvalidFaceArity { face: 0, arity: 2 })
    ));
    assert!(matches!(
        PolyMesh::from_faces(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            &[vec![0, 1, 3]],
        ),
        Err(PolyError::IndexOutOfBounds {
            face: 0,
            vertex: 3,
            ..
        })
    ));
    assert!(matches!(
        PolyMesh::from_faces(
            vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            &[vec![0, 1, 1]],
        ),
        Err(PolyError::DuplicateVertexInFace { face: 0, vertex: 1 })
    ));
    let cube = unit_quad_cube();
    assert!(matches!(
        cube.with_corner_normals(vec![[0.0, 0.0, 1.0]; 3]),
        Err(PolyError::InvalidCornerNormals(_))
    ));
    let mut broken = unit_quad_cube();
    broken.face_offsets[2] = 2;
    assert!(matches!(
        validate_poly_mesh(&broken),
        Err(PolyError::InvalidOffsets(_))
    ));
}

#[test]
fn obj_and_ply_preserve_mixed_tri_quad_ngon_roundtrip() {
    // 1 个三角形 + 1 个四边形 + 1 个五边形
    let positions = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.5, 0.0],
        [0.5, 2.0, 0.0],
    ];
    let mesh = PolyMesh::from_faces(
        positions,
        &[
            vec![0, 1, 2, 3],    // quad
            vec![1, 4, 2],       // tri
            vec![0, 1, 4, 2, 5], // 5-gon
        ],
    )
    .unwrap();

    let obj_text = write_obj(&mesh).unwrap();
    let from_obj = parse_obj(&obj_text).unwrap();
    assert_eq!(from_obj.counts(), mesh.counts());
    assert_eq!(from_obj.face_offsets, mesh.face_offsets);
    assert_eq!(from_obj.face_vertices, mesh.face_vertices);

    let ply_text = write_ply(&mesh).unwrap();
    let from_ply = parse_ply(&ply_text).unwrap();
    assert_eq!(from_ply.counts(), mesh.counts());
    assert_eq!(from_ply.face_offsets, mesh.face_offsets);
    assert_eq!(from_ply.face_vertices, mesh.face_vertices);

    // 带 corner_normals 的 OBJ round-trip
    let cube = unit_quad_cube()
        .with_corner_normals(vec![[0.0, 0.0, 1.0]; 24])
        .unwrap();
    let obj_cn = write_obj(&cube).unwrap();
    let cube_rt = parse_obj(&obj_cn).unwrap();
    assert_eq!(cube_rt.counts(), cube.counts());
    assert_eq!(cube_rt.corner_normals.as_ref().map(Vec::len), Some(24));
}
