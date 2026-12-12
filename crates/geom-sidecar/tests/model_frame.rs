//! `geom-sidecar --model --frame` 黑盒二进制帧协议测试（ADR-0001 阶段二路线 A）。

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
        assert_eq!(header[4], 1);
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
fn frame_flag_requires_model_mode() {
    let out = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--frame"])
        .output()
        .expect("spawn sidecar --frame");
    assert_eq!(out.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("--frame"));
}

#[test]
fn model_frame_roundtrip_box_surface_and_mesh_buffers() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_geom-sidecar"))
        .args(["--model", "--frame"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn geom-sidecar --model --frame");

    let requests = [
        json!({ "op": "status" }),
        json!({
            "op": "create",
            "id": "b1",
            "kind": "box",
            "params": { "center": [0.0, 0.0, 0.0], "size": [2.0, 4.0, 6.0] }
        }),
        json!({ "op": "tessellate", "id": "b1", "includeEdges": true }),
        json!({
            "op": "surface.create",
            "spec": {
                "kind": "revolve",
                "profile": [[1, 0, 0], [2, 0, 0], [2, 0, 1], [1, 0, 1]],
                "axisOrigin": [0, 0, 0],
                "axisDirection": [0, 0, 1],
                "angle": std::f64::consts::TAU
            }
        }),
        json!({ "op": "tessellate", "id": "surface-1" }),
        json!({ "op": "dispose", "id": "b1" }),
        json!({ "op": "close" }),
    ];

    {
        let mut stdin = child.stdin.take().expect("stdin");
        for req in &requests {
            stdin.write_all(&encode_frame(req)).expect("write frame");
        }
    }

    let output = child.wait_with_output().expect("wait output");
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let frames = decode_frames(&output.stdout);
    assert_eq!(frames.len(), requests.len());

    // 0: status 带 bio-frame@1 标识
    assert_eq!(frames[0].0["ok"], true);
    assert_eq!(frames[0].0["framing"], "bio-frame@1");
    assert!(frames[0].1.is_empty());

    // 2: box tessellate（6 面 / 12 三角形 / 12 边）直接走二进制 f32/u32 载荷
    let (ref mesh_meta, ref mesh_bin) = frames[2];
    assert_eq!(mesh_meta["ok"], true);
    assert_eq!(mesh_meta["op"], "tessellate");
    assert_eq!(mesh_meta["faceCount"], 6);
    assert!(mesh_meta.get("positions").is_none());
    let bm = &mesh_meta["binaryMesh"];
    let pos_floats = bm["positionsFloats"].as_u64().unwrap() as usize;
    let norm_floats = bm["normalsFloats"].as_u64().unwrap() as usize;
    let idx_ints = bm["indicesInts"].as_u64().unwrap() as usize;
    let face_ints = bm["faceOfTriangleInts"].as_u64().unwrap() as usize;
    let edge_floats = bm["edgePointFloats"].as_u64().unwrap() as usize;
    assert_eq!(idx_ints, 12 * 3);
    assert_eq!(face_ints, 12);
    assert_eq!(mesh_meta["edges"].as_array().unwrap().len(), 12);
    assert_eq!(
        mesh_bin.len(),
        (pos_floats + norm_floats + idx_ints + face_ints + edge_floats) * 4
    );

    // 验证 f32 positions 没有 NaN 且在 [-1..1, -2..2, -3..3] 包围盒内
    for i in 0..pos_floats {
        let offset = i * 4;
        let val = f32::from_le_bytes(mesh_bin[offset..offset + 4].try_into().unwrap());
        assert!(val.is_finite());
        let axis = i % 3;
        let bound = match axis {
            0 => 1.01,
            1 => 2.01,
            _ => 3.01,
        };
        assert!(val.abs() <= bound, "position[{i}]={val} 超出盒尺寸");
    }

    // 4: surface-1 走统一 tessellate 二进制返回，seamCount 透传
    assert_eq!(frames[4].0["ok"], true, "{:?}", frames[4].0);
    assert_eq!(frames[4].0["faceCount"], 1);
    assert!(frames[4].0["seamCount"].as_u64().is_some());
    assert!(!frames[4].1.is_empty());

    // 6: close 正常退出
    assert_eq!(frames[6].0["ok"], true);
    assert_eq!(frames[6].0["op"], "close");
}
