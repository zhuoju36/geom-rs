//! 网格质量检查（基础）：洞/非流形、退化、朝向不一致、自交。
//!
//! 自交检查用 AABB 剪枝 + 边-三角形相交（Möller–Trumbore）；共面重叠的
//! 三角形只能部分覆盖，M2-A 不追求完备。检查有配对上限，超限时
//! `self_intersection_checked = false`，不会把“没检查”当成“没问题”。

use std::collections::HashMap;

use geom_core::math::Point3;

use crate::mesh::Mesh;

/// 网格检查结果。
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MeshCheck {
    pub triangles: usize,
    /// 只被 1 个三角形使用的边（开放边界/洞）。
    pub boundary_edges: usize,
    /// 被 3 个及以上三角形使用的边。
    pub non_manifold_edges: usize,
    pub degenerate_triangles: usize,
    /// 共享边两侧绕向不一致的三角形数（朝向翻转）。
    pub flipped_triangles: usize,
    /// 非相邻三角形对的自交数。
    pub self_intersections: usize,
    /// 自交检查是否真的完成（配对超过上限时为 false）。
    pub self_intersection_checked: bool,
}

/// 检查一个网格。
pub fn check_mesh(mesh: &Mesh) -> MeshCheck {
    let mut check = MeshCheck {
        triangles: mesh.indices.len(),
        self_intersection_checked: true,
        ..MeshCheck::default()
    };
    let scale = mesh
        .bounds()
        .map(|bounds| bounds.size().length())
        .unwrap_or(1.0)
        .max(1e-12);
    let degenerate_area = 1e-14 * scale * scale;

    // 边使用次数 + 绕向。
    let mut edges: HashMap<(u32, u32), (usize, i32)> = HashMap::new();
    let mut triangle_of_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (triangle_index, triangle) in mesh.indices.iter().enumerate() {
        for (a, b) in [
            (triangle[0], triangle[1]),
            (triangle[1], triangle[2]),
            (triangle[2], triangle[0]),
        ] {
            let key = if a < b { (a, b) } else { (b, a) };
            let orientation = if key == (a, b) { 1 } else { -1 };
            let entry = edges.entry(key).or_insert((0, 0));
            entry.0 += 1;
            entry.1 += orientation;
            triangle_of_edge
                .entry(key)
                .or_default()
                .push(triangle_index);
        }
    }
    let mut inconsistent_triangles = vec![false; mesh.indices.len()];
    for (edge, (count, orientation)) in &edges {
        match *count {
            1 => check.boundary_edges += 1,
            2 => {
                if *orientation != 0 {
                    for triangle in &triangle_of_edge[edge] {
                        inconsistent_triangles[*triangle] = true;
                    }
                }
            }
            _ => check.non_manifold_edges += 1,
        }
    }
    check.flipped_triangles = inconsistent_triangles
        .iter()
        .filter(|value| **value)
        .count();

    let mut boxes = Vec::with_capacity(mesh.indices.len());
    for triangle in &mesh.indices {
        let a = mesh.positions[triangle[0] as usize];
        let b = mesh.positions[triangle[1] as usize];
        let c = mesh.positions[triangle[2] as usize];
        let area = 0.5 * (b - a).cross(c - a).length();
        if area <= degenerate_area {
            check.degenerate_triangles += 1;
        }
        boxes.push((
            Point3::new(
                a.x.min(b.x).min(c.x),
                a.y.min(b.y).min(c.y),
                a.z.min(b.z).min(c.z),
            ),
            Point3::new(
                a.x.max(b.x).max(c.x),
                a.y.max(b.y).max(c.y),
                a.z.max(b.z).max(c.z),
            ),
        ));
    }

    // 自交：AABB 剪枝 + 边-三角形相交。
    const PAIR_LIMIT: usize = 100_000;
    const EXAMINE_LIMIT: usize = 500_000;
    let mut pairs = 0usize;
    let mut examined = 0usize;
    'outer: for i in 0..mesh.indices.len() {
        for j in (i + 1)..mesh.indices.len() {
            examined += 1;
            if examined > EXAMINE_LIMIT {
                check.self_intersection_checked = false;
                break 'outer;
            }
            if shares_vertex(mesh.indices[i], mesh.indices[j]) {
                continue;
            }
            if !boxes_overlap(boxes[i], boxes[j], 1e-12 * scale) {
                continue;
            }
            pairs += 1;
            if pairs > PAIR_LIMIT {
                check.self_intersection_checked = false;
                break 'outer;
            }
            if triangles_intersect(mesh, i, j, 1e-10 * scale) {
                check.self_intersections += 1;
            }
        }
    }
    check
}

fn shares_vertex(a: [u32; 3], b: [u32; 3]) -> bool {
    a.iter().any(|index| b.contains(index))
}

fn boxes_overlap(a: (Point3, Point3), b: (Point3, Point3), epsilon: f64) -> bool {
    a.0.x <= b.1.x + epsilon
        && a.1.x + epsilon >= b.0.x
        && a.0.y <= b.1.y + epsilon
        && a.1.y + epsilon >= b.0.y
        && a.0.z <= b.1.z + epsilon
        && a.1.z + epsilon >= b.0.z
}

fn triangle(mesh: &Mesh, index: usize) -> [Point3; 3] {
    let triangle = mesh.indices[index];
    [
        mesh.positions[triangle[0] as usize],
        mesh.positions[triangle[1] as usize],
        mesh.positions[triangle[2] as usize],
    ]
}

fn triangles_intersect(mesh: &Mesh, first: usize, second: usize, epsilon: f64) -> bool {
    let a = triangle(mesh, first);
    let b = triangle(mesh, second);
    for edge in [(0, 1), (1, 2), (2, 0)] {
        if segment_triangle(a[edge.0], a[edge.1], b, epsilon) {
            return true;
        }
    }
    for edge in [(0, 1), (1, 2), (2, 0)] {
        if segment_triangle(b[edge.0], b[edge.1], a, epsilon) {
            return true;
        }
    }
    false
}

fn segment_triangle(start: Point3, end: Point3, triangle: [Point3; 3], epsilon: f64) -> bool {
    let direction = end - start;
    let edge1 = triangle[1] - triangle[0];
    let edge2 = triangle[2] - triangle[0];
    let p = direction.cross(edge2);
    let determinant = edge1.dot(p);
    if determinant.abs() < epsilon.max(1e-18) {
        return false;
    }
    let inverse = 1.0 / determinant;
    let t_vector = start - triangle[0];
    let u = t_vector.dot(p) * inverse;
    if !(-epsilon..=1.0 + epsilon).contains(&u) {
        return false;
    }
    let q = t_vector.cross(edge1);
    let v = direction.dot(q) * inverse;
    if v < -epsilon || u + v > 1.0 + epsilon {
        return false;
    }
    let t = edge2.dot(q) * inverse;
    t > -epsilon && t < 1.0 + epsilon
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn check_mesh_accepts_empty_and_clean_closed_tetrahedron() {
        let empty = check_mesh(&Mesh::default());
        assert_eq!(
            empty,
            MeshCheck {
                triangles: 0,
                boundary_edges: 0,
                non_manifold_edges: 0,
                degenerate_triangles: 0,
                flipped_triangles: 0,
                self_intersections: 0,
                self_intersection_checked: true,
            }
        );

        let tetra = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(0.0, 0.0, 1.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
        };
        let check = check_mesh(&tetra);
        assert_eq!(
            check,
            MeshCheck {
                triangles: 4,
                boundary_edges: 0,
                non_manifold_edges: 0,
                degenerate_triangles: 0,
                flipped_triangles: 0,
                self_intersections: 0,
                self_intersection_checked: true,
            }
        );
    }

    #[test]
    fn check_mesh_detects_non_manifold_flipped_degenerate_and_self_intersection() {
        // 3 个三角形共享边 (0, 1) -> non_manifold_edges == 1。
        let non_manifold = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.5, 1.0, 0.0),
                Point3::new(0.5, -1.0, 0.0),
                Point3::new(0.5, 0.0, 1.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2], [1, 0, 3], [0, 1, 4]],
        };
        let nm_check = check_mesh(&non_manifold);
        assert_eq!(nm_check.non_manifold_edges, 1);
        assert_eq!(nm_check.boundary_edges, 6);

        // 两个三角形同向共享边 (0, 1) -> flipped_triangles == 2。
        let flipped = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.5, 1.0, 0.0),
                Point3::new(0.5, -1.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2], [0, 1, 3]],
        };
        let fl_check = check_mesh(&flipped);
        assert_eq!(fl_check.flipped_triangles, 2);
        assert_eq!(fl_check.non_manifold_edges, 0);

        // 共线零面积三角形 -> degenerate_triangles == 1。
        let degenerate = Mesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2]],
        };
        let deg_check = check_mesh(&degenerate);
        assert_eq!(deg_check.degenerate_triangles, 1);

        // 两个无共享顶点的相交三角形 -> self_intersections > 0。
        let intersecting = Mesh {
            positions: vec![
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(2.0, -1.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
                Point3::new(0.2, 0.2, -1.0),
                Point3::new(0.2, 0.2, 1.0),
                Point3::new(1.0, 0.2, 0.0),
            ],
            normals: Vec::new(),
            indices: vec![[0, 1, 2], [3, 4, 5]],
        };
        let si_check = check_mesh(&intersecting);
        assert!(si_check.self_intersection_checked);
        assert!(si_check.self_intersections > 0);
    }

    #[test]
    fn check_mesh_marks_self_intersection_unchecked_when_limit_exceeded() {
        // 1001 个互不相连的小三角形产生 1001 * 1000 / 2 = 500_500 > EXAMINE_LIMIT 对。
        let count = 1001usize;
        let mut positions = Vec::with_capacity(count * 3);
        let mut indices = Vec::with_capacity(count);
        for i in 0..count {
            let x = i as f64 * 2.0;
            let base = (i * 3) as u32;
            positions.push(Point3::new(x, 0.0, 0.0));
            positions.push(Point3::new(x + 1.0, 0.0, 0.0));
            positions.push(Point3::new(x, 1.0, 0.0));
            indices.push([base, base + 1, base + 2]);
        }
        let mesh = Mesh {
            positions,
            normals: Vec::new(),
            indices,
        };
        let check = check_mesh(&mesh);
        assert_eq!(check.triangles, count);
        assert!(!check.self_intersection_checked);
    }
}
