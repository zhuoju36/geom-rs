//! `geom-sidecar --model` 与 `--model --frame` 的多边形网格 `mesh.*` 协议测试（ADR-0069 M1）。

use std::io::{Cursor, Read, Write};
use std::process::{Command, Stdio};

use serde_json::{json, Value};

const FRAME_MAGIC: [u8; 4] = *b"BIOF";
const FRAME_HEADER_LEN: usize = 16;

fn align4_pad(len: usize) -> usize {
    (4 - (len % 4)) % 4
}

fn encode_frame(meta: &Value) -> Vec<u8> {
    let bytes = serde_json::to_vec(meta).expect("encode meta json");
    let mut out = Vec::new();
    out.extend_from_slice(&FRAME_MAGIC);
    out.push(1);
    out.push(0);
    out.extend_from_slice(&0u16.to_le_bytes());
    out.extend_from_slice(&(bytes.len() as u32).to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&bytes);
    out.resize(out.len() + align4_pad(bytes.len()), 0);
    out
}

fn decode_frames(bytes: &[u8]) -> Vec<(Value, Vec<u8>)> {
    let mut cursor = Cursor::new(bytes);
    let mut frames = Vec::new();
    loop {
        let mut header = [0u8; FRAME_HEADER_LEN];
        match cursor.read(&mut header[0..1]).expect("read magic0") {
            0 => break,
            1 => {}
            _ => unreachable!(),
        }
        cursor
            .read_exact(&mut header[1..])
            .expect("read rest of header");
        assert_eq!(&header[0..4], &FRAME_MAGIC);
        let meta_len = u32::from_le_bytes(header[8..12].try_into().unwrap()) as usize;
        let bin_len = u32::from_le_bytes(header[12..16].try_into().unwrap()) as usize;
        let mut meta_bytes = vec![0u8; meta_len];
        cursor.read_exact(&mut meta_bytes).expect("read meta");
        let pad = align4_pad(meta_len);
        if pad > 0 {
            let mut pad_buf = vec![0u8; pad];
            cursor.read_exact(&mut pad_buf).expect("read pad");
        }
        let mut bin = vec![0u8; bin_len];
        if bin_len > 0 {
            cursor.read_exact(&mut bin).expect("read bin");
        }
        let meta: Value = serde_json::from_slice(&meta_bytes).expect("meta json");
        frames.push((meta, bin));
    }
    frames
}

#[test]
fn mesh_ops_ndjson_lifecycle_quad_ngon_snapshot_and_export() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn geom-sidecar --model");

    // 四边形 + 五边形混合测试网格（8 顶点）。
    let requests = [
        json!({
            "op": "mesh.create",
            "positions": [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.5, 0.8, 0.0],
                [1.8, 1.4, 0.0],
            ],
            "faces": [
                [0, 1, 2, 3],
                [1, 4, 5, 6, 2],
            ],
        }),
        json!({ "op": "status" }),
        json!({ "op": "mesh.query", "id": "mesh-1" }),
        json!({ "op": "mesh.tessellate", "id": "mesh-1", "flat": true }),
        json!({ "op": "mesh.capture", "id": "mesh-1" }),
        json!({ "op": "mesh.export", "id": "mesh-1", "format": "obj" }),
        json!({ "op": "mesh.query", "id": "mesh-999" }),
        json!({ "op": "mesh.dispose", "id": "mesh-1" }),
        json!({ "op": "mesh.dispose", "id": "mesh-1" }),
        json!({ "op": "close" }),
    ];

    {
        let stdin = child.stdin.as_mut().expect("stdin");
        for req in &requests {
            writeln!(stdin, "{req}").expect("write ndjson");
        }
    }
    let output = child.wait_with_output().expect("wait child");
    assert!(output.status.success(), "sidecar exited non-zero");

    let stdout = String::from_utf8(output.stdout).expect("utf8 stdout");
    let responses: Vec<Value> = stdout
        .lines()
        .map(|line| serde_json::from_str(line).expect("json line"))
        .collect();
    assert_eq!(responses.len(), requests.len());

    let create = &responses[0];
    assert_eq!(create["ok"], true);
    assert_eq!(create["id"], "mesh-1");
    assert_eq!(create["faceCount"], 2);
    assert_eq!(create["quadCount"], 1);
    assert_eq!(create["nGonCount"], 1);
    // Quad = 2 tris + pentagon = 3 tris -> 5 tris; poly edges = 4 + 5 - 1 shared = 8.
    assert_eq!(create["triangleCount"], 5);
    assert_eq!(create["polyEdgeCount"], 8);

    let status = &responses[1];
    assert_eq!(status["meshes"], 1);

    let query = &responses[2];
    assert_eq!(query["ok"], true);
    assert_eq!(query["topology"]["manifold"], true);
    assert_eq!(query["topology"]["closed"], false);
    assert!((query["area"].as_f64().unwrap() - 2.53).abs() < 1e-9);

    let tess = &responses[3];
    assert_eq!(tess["ok"], true);
    assert_eq!(tess["faceOfTriangle"], json!([0, 0, 1, 1, 1]));
    assert_eq!(tess["polyEdges"].as_array().unwrap().len(), 16);

    let capture = &responses[4];
    assert_eq!(capture["codec"], "geom-poly@1");
    let hash = capture["triCacheHash"].as_str().unwrap().to_string();

    let exported = &responses[5];
    assert!(exported["content"].as_str().unwrap().contains("f 1 2 3 4"));
    assert!(exported["content"]
        .as_str()
        .unwrap()
        .contains("f 2 5 6 7 3"));

    assert_eq!(responses[6]["ok"], false);
    assert_eq!(responses[6]["code"], "mesh-not-found");

    assert_eq!(responses[7]["freed"], true);
    assert_eq!(responses[8]["freed"], false);

    // 验证 capture -> restore + 篡改 hash 被拒。
    let mut child2 = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("spawn child2");
    {
        let stdin = child2.stdin.as_mut().unwrap();
        writeln!(
            stdin,
            "{}",
            json!({
                "op": "mesh.restore",
                "codec": capture["codec"],
                "positionsBase64": capture["positionsBase64"],
                "faceOffsetsBase64": capture["faceOffsetsBase64"],
                "faceVerticesBase64": capture["faceVerticesBase64"],
                "triCacheHash": hash,
            })
        )
        .unwrap();
        writeln!(
            stdin,
            "{}",
            json!({
                "op": "mesh.restore",
                "codec": "geom-poly@99",
                "positionsBase64": capture["positionsBase64"],
                "faceOffsetsBase64": capture["faceOffsetsBase64"],
                "faceVerticesBase64": capture["faceVerticesBase64"],
            })
        )
        .unwrap();
        writeln!(
            stdin,
            "{}",
            json!({
                "op": "mesh.restore",
                "codec": capture["codec"],
                "positionsBase64": capture["positionsBase64"],
                "faceOffsetsBase64": capture["faceOffsetsBase64"],
                "faceVerticesBase64": capture["faceVerticesBase64"],
                "triCacheHash": "0000000000000000",
            })
        )
        .unwrap();
        writeln!(stdin, "{}", json!({ "op": "close" })).unwrap();
    }
    let out2 = child2.wait_with_output().unwrap();
    let resps2: Vec<Value> = String::from_utf8(out2.stdout)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(resps2[0]["ok"], true);
    assert_eq!(resps2[0]["quadCount"], 1);
    assert_eq!(resps2[0]["nGonCount"], 1);
    assert_eq!(resps2[1]["code"], "unsupported-codec");
    assert_eq!(resps2[2]["code"], "invalid-payload");
}

#[test]
fn mesh_tessellate_binary_frame_roundtrip_and_corner_normals() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model", "--frame"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("spawn sidecar --model --frame");

    // OBJ  cube with 6 quad faces and corner normals.
    let mut cube_obj = String::new();
    for (x, y, z) in [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (1.0, 1.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, 1.0),
        (0.0, 1.0, 1.0),
    ] {
        cube_obj.push_str(&format!("v {x} {y} {z}\n"));
    }
    let normals = [
        [0.0, 0.0, -1.0],
        [0.0, 0.0, 1.0],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
    ];
    for [nx, ny, nz] in normals {
        cube_obj.push_str(&format!("vn {nx} {ny} {nz}\n"));
    }
    let faces = [
        [4, 3, 2, 1],
        [5, 6, 7, 8],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 4, 8, 7],
        [4, 1, 5, 8],
    ];
    for (fi, [a, b, c, d]) in faces.iter().enumerate() {
        let ni = fi + 1;
        cube_obj.push_str(&format!("f {a}//{ni} {b}//{ni} {c}//{ni} {d}//{ni}\n"));
    }

    let requests = [
        json!({ "op": "mesh.create", "format": "obj", "content": cube_obj }),
        json!({ "op": "mesh.tessellate", "id": "mesh-1" }),
        json!({ "op": "close" }),
    ];

    {
        let stdin = child.stdin.as_mut().unwrap();
        for req in &requests {
            stdin.write_all(&encode_frame(req)).unwrap();
        }
    }
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());

    let frames = decode_frames(&out.stdout);
    assert_eq!(frames.len(), 3);
    let (create_meta, create_bin) = &frames[0];
    assert_eq!(create_meta["ok"], true);
    assert_eq!(create_meta["quadCount"], 6);
    assert_eq!(create_meta["hasCornerNormals"], true);
    assert!(create_bin.is_empty());

    let (tess_meta, tess_bin) = &frames[1];
    assert_eq!(tess_meta["ok"], true);
    assert_eq!(tess_meta["faceCount"], 6);
    assert_eq!(tess_meta["quadCount"], 6);
    let bm = tess_meta["binaryMesh"].as_object().unwrap();
    let pos_floats = bm["positionsFloats"].as_u64().unwrap() as usize;
    let norm_floats = bm["normalsFloats"].as_u64().unwrap() as usize;
    let idx_ints = bm["indicesInts"].as_u64().unwrap() as usize;
    let face_ints = bm["faceOfTriangleInts"].as_u64().unwrap() as usize;
    let edge_ints = bm["polyEdgesInts"].as_u64().unwrap() as usize;

    assert_eq!(idx_ints, 12 * 3);
    assert_eq!(face_ints, 12);
    assert_eq!(edge_ints, 12 * 2);
    assert_eq!(
        tess_bin.len(),
        (pos_floats + norm_floats + idx_ints + face_ints + edge_ints) * 4
    );
}

#[test]
fn mesh_m2_edit_ops_roundtrip_extrude_delete_merge_transform_join_explode_weld_unweld() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("spawn sidecar --model");

    let requests = [
        // mesh-1: unit quad cube (6 quads)
        json!({
            "op": "mesh.create",
            "positions": [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [1.0, 1.0, 1.0],
                [0.0, 1.0, 1.0],
            ],
            "faces": [
                [3, 2, 1, 0],
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [1, 2, 6, 5],
                [2, 3, 7, 6],
                [3, 0, 4, 7],
            ],
        }),
        // mesh-2: extrude top face +1Z -> 10 quads, manifold closed, euler=2
        json!({ "op": "mesh.edit.extrude_face", "id": "mesh-1", "faces": [1], "distance": 1.0 }),
        // mesh-3: delete bottom face -> 9 quads open
        json!({ "op": "mesh.edit.delete_face", "id": "mesh-2", "faces": [0] }),
        // mesh-4: unweld(30 deg) on mesh-1 -> 8 positions intact + cornerNormals + closed manifold
        json!({ "op": "mesh.unweld", "id": "mesh-1", "angleDeg": 30.0 }),
        // mesh-5: weld(120 deg) on mesh-4 -> smooth (hasCornerNormals=false)
        json!({ "op": "mesh.weld", "id": "mesh-4", "angleDeg": 120.0 }),
        // mesh-6: translated box
        json!({
            "op": "mesh.edit.transform",
            "id": "mesh-1",
            "translate": [4.0, 0.0, 0.0],
        }),
        // mesh-7: join mesh-1 + mesh-6 -> 12 quads
        json!({ "op": "mesh.join", "ids": ["mesh-1", "mesh-6"] }),
        // mesh-8, mesh-9: explode mesh-7 -> 2 pieces of 6 quads each
        json!({ "op": "mesh.explode", "id": "mesh-7" }),
        // mesh-10: two adjacent quads
        json!({
            "op": "mesh.create",
            "positions": [
                [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
            ],
            "faces": [[0, 1, 4, 5], [1, 2, 3, 4]],
        }),
        // mesh-11: merge both quads into 1 hexagon
        json!({ "op": "mesh.edit.merge_faces", "id": "mesh-10", "faces": [0, 1] }),
        json!({ "op": "close" }),
    ];

    {
        let stdin = child.stdin.as_mut().unwrap();
        for req in &requests {
            writeln!(stdin, "{req}").unwrap();
        }
    }
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());

    let resps: Vec<Value> = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(resps.len(), requests.len());

    let extrude = &resps[1];
    assert_eq!(extrude["ok"], true);
    assert_eq!(extrude["quadCount"], 10);
    assert_eq!(extrude["topology"]["closed"], true);
    assert_eq!(extrude["topology"]["eulerCharacteristic"], 2);

    let del = &resps[2];
    assert_eq!(del["ok"], true);
    assert_eq!(del["quadCount"], 9);
    assert_eq!(del["topology"]["boundaryEdges"], 4);

    let unweld = &resps[3];
    assert_eq!(unweld["ok"], true);
    assert_eq!(unweld["vertexCount"], 8);
    assert_eq!(unweld["hasCornerNormals"], true);
    assert_eq!(unweld["topology"]["closed"], true);

    let weld = &resps[4];
    assert_eq!(weld["ok"], true);
    assert_eq!(weld["hasCornerNormals"], false);

    let joined = &resps[6];
    assert_eq!(joined["ok"], true);
    assert_eq!(joined["quadCount"], 12);

    let exploded = &resps[7];
    assert_eq!(exploded["ok"], true);
    assert_eq!(exploded["count"], 2);

    let merged = &resps[9];
    assert_eq!(merged["ok"], true);
    assert_eq!(merged["faceCount"], 1);
    assert_eq!(merged["nGonCount"], 1);
}

#[test]
fn mesh_m3_edit_ops_split_knife_loop_cut_collapse() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .expect("spawn sidecar --model");

    let requests = [
        // mesh-1: unit quad cube
        json!({
            "op": "mesh.create",
            "positions": [
                [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
            ],
            "faces": [
                [3, 2, 1, 0], [4, 5, 6, 7], [0, 1, 5, 4],
                [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7],
            ],
        }),
        // mesh-2: split_face on top quad (face 1) by plane x=0.5 -> 7 faces, closed manifold
        json!({
            "op": "mesh.edit.split_face",
            "id": "mesh-1",
            "faceIndex": 1,
            "planeOrigin": [0.5, 0.0, 0.0],
            "planeNormal": [1.0, 0.0, 0.0],
        }),
        // mesh-3: knife whole cube along x=0.5 -> 10 quads, Euler=2
        json!({
            "op": "mesh.edit.knife",
            "id": "mesh-1",
            "planeOrigin": [0.5, 0.0, 0.0],
            "planeNormal": [1.0, 0.0, 0.0],
        }),
        // mesh-4: loop_cut closed quad ring from [0,4] at 0.5 -> 10 quads, Euler=2
        json!({ "op": "mesh.edit.loop_cut", "id": "mesh-1", "edge": [0, 4], "factor": 0.5 }),
        // mesh-5: two adjacent quads strip
        json!({
            "op": "mesh.create",
            "positions": [
                [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
            ],
            "faces": [[0, 1, 4, 5], [1, 2, 3, 4]],
        }),
        // mesh-6: collapse_edge [2,3] -> 1 quad + 1 tri
        json!({ "op": "mesh.edit.collapse_edge", "id": "mesh-5", "edge": [2, 3], "keepFactor": 0.5 }),
        json!({ "op": "close" }),
    ];

    {
        let stdin = child.stdin.as_mut().unwrap();
        for req in &requests {
            writeln!(stdin, "{req}").unwrap();
        }
    }
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());

    let resps: Vec<Value> = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(resps.len(), requests.len());

    assert_eq!(resps[1]["ok"], true);
    assert_eq!(resps[1]["faceCount"], 7);
    assert_eq!(resps[1]["topology"]["nonManifoldEdges"], 0);
    assert_eq!(resps[1]["topology"]["eulerCharacteristic"], 2);

    assert_eq!(resps[2]["ok"], true);
    assert_eq!(resps[2]["quadCount"], 10);
    assert_eq!(resps[2]["topology"]["nonManifoldEdges"], 0);

    assert_eq!(resps[3]["ok"], true);
    assert_eq!(resps[3]["quadCount"], 10);
    assert_eq!(resps[3]["topology"]["closed"], true);

    assert_eq!(resps[5]["ok"], true);
    assert_eq!(resps[5]["quadCount"], 1);
    assert_eq!(resps[5]["triFaceCount"], 1);
    assert_eq!(resps[5]["topology"]["nonManifoldEdges"], 0);
}
