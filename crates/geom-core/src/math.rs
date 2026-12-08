//! 基础数学类型：三维向量/点、二维点、4×4 变换、包围盒。
//!
//! 序列化约定：`Vec3` / `Point3` 写成 `[x, y, z]`，`Point2` 写成 `[x, y]`，
//! 与 3dm sidecar 的 JSON 数组口径一致；`Transform` 为 4×4 行主序嵌套数组。

use serde::{Deserialize, Serialize};
use std::fmt;
use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// 三维向量。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Vec3 = Vec3 {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };
    pub const X: Vec3 = Vec3 {
        x: 1.0,
        y: 0.0,
        z: 0.0,
    };
    pub const Y: Vec3 = Vec3 {
        x: 0.0,
        y: 1.0,
        z: 0.0,
    };
    pub const Z: Vec3 = Vec3 {
        x: 0.0,
        y: 0.0,
        z: 1.0,
    };

    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn from_array(value: [f64; 3]) -> Self {
        Self::new(value[0], value[1], value[2])
    }

    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }

    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    pub fn length(self) -> f64 {
        self.length_squared().sqrt()
    }

    /// 单位化；零向量返回 `None`，避免静默产生 NaN。
    pub fn normalized(self) -> Option<Self> {
        let length = self.length();
        if length > 0.0 && length.is_finite() {
            Some(self / length)
        } else {
            None
        }
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    pub fn distance_to(self, other: Self) -> f64 {
        (self - other).length()
    }

    /// 分量近似相等（绝对容差）。
    pub fn approx_eq(self, other: Self, tolerance: f64) -> bool {
        (self.x - other.x).abs() <= tolerance
            && (self.y - other.y).abs() <= tolerance
            && (self.z - other.z).abs() <= tolerance
    }
}

impl Serialize for Vec3 {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.to_array().serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Vec3 {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let value = <[f64; 3]>::deserialize(deserializer)?;
        Ok(Self::from_array(value))
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, rhs: Self) -> Self::Output {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl AddAssign for Vec3 {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, rhs: Self) -> Self::Output {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl SubAssign for Vec3 {
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, rhs: f64) -> Self::Output {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;
    fn mul(self, rhs: Vec3) -> Self::Output {
        rhs * self
    }
}

impl Div<f64> for Vec3 {
    type Output = Vec3;
    fn div(self, rhs: f64) -> Self::Output {
        Self::new(self.x / rhs, self.y / rhs, self.z / rhs)
    }
}

impl Neg for Vec3 {
    type Output = Vec3;
    fn neg(self) -> Self::Output {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl fmt::Display for Vec3 {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "({}, {}, {})", self.x, self.y, self.z)
    }
}

/// 三维点。与 `Vec3` 分开，避免把点当向量相加的语义错误。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Point3 {
    pub const ORIGIN: Point3 = Point3 {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn from_array(value: [f64; 3]) -> Self {
        Self::new(value[0], value[1], value[2])
    }

    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }

    pub fn to_vec3(self) -> Vec3 {
        Vec3::new(self.x, self.y, self.z)
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    pub fn distance_to(self, other: Self) -> f64 {
        (self - other).length()
    }

    pub fn lerp(self, other: Self, t: f64) -> Self {
        self + (other - self) * t
    }

    pub fn approx_eq(self, other: Self, tolerance: f64) -> bool {
        self.to_vec3().approx_eq(other.to_vec3(), tolerance)
    }
}

impl Serialize for Point3 {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.to_array().serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Point3 {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let value = <[f64; 3]>::deserialize(deserializer)?;
        Ok(Self::from_array(value))
    }
}

impl Add<Vec3> for Point3 {
    type Output = Point3;
    fn add(self, rhs: Vec3) -> Self::Output {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl AddAssign<Vec3> for Point3 {
    fn add_assign(&mut self, rhs: Vec3) {
        *self = *self + rhs;
    }
}

impl Sub<Vec3> for Point3 {
    type Output = Point3;
    fn sub(self, rhs: Vec3) -> Self::Output {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl SubAssign<Vec3> for Point3 {
    fn sub_assign(&mut self, rhs: Vec3) {
        *self = *self - rhs;
    }
}

impl Sub for Point3 {
    type Output = Vec3;
    fn sub(self, rhs: Self) -> Self::Output {
        Vec3::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl fmt::Display for Point3 {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "({}, {}, {})", self.x, self.y, self.z)
    }
}

/// 二维点（3dm trim 的 `(u, v)` 参数点）。
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point2 {
    pub x: f64,
    pub y: f64,
}

impl Point2 {
    pub const ORIGIN: Point2 = Point2 { x: 0.0, y: 0.0 };

    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    pub fn from_array(value: [f64; 2]) -> Self {
        Self::new(value[0], value[1])
    }

    pub fn to_array(self) -> [f64; 2] {
        [self.x, self.y]
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    pub fn distance_to(self, other: Self) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        (dx * dx + dy * dy).sqrt()
    }
}

impl Serialize for Point2 {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.to_array().serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for Point2 {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let value = <[f64; 2]>::deserialize(deserializer)?;
        Ok(Self::from_array(value))
    }
}

/// 4×4 行主序仿射变换。`matrix[row][column]`。
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Transform {
    pub matrix: [[f64; 4]; 4],
}

impl Default for Transform {
    fn default() -> Self {
        Self::identity()
    }
}

impl Transform {
    pub const fn identity() -> Self {
        Self {
            matrix: [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ],
        }
    }

    pub const fn from_translation(offset: Vec3) -> Self {
        let mut matrix = Self::identity().matrix;
        matrix[0][3] = offset.x;
        matrix[1][3] = offset.y;
        matrix[2][3] = offset.z;
        Self { matrix }
    }

    pub const fn from_matrix(matrix: [[f64; 4]; 4]) -> Self {
        Self { matrix }
    }

    pub fn is_finite(self) -> bool {
        self.matrix.iter().flatten().all(|value| value.is_finite())
    }

    /// 变换点（w=1，含平移）。
    pub fn apply_point(self, point: Point3) -> Point3 {
        let matrix = self.matrix;
        let x =
            matrix[0][0] * point.x + matrix[0][1] * point.y + matrix[0][2] * point.z + matrix[0][3];
        let y =
            matrix[1][0] * point.x + matrix[1][1] * point.y + matrix[1][2] * point.z + matrix[1][3];
        let z =
            matrix[2][0] * point.x + matrix[2][1] * point.y + matrix[2][2] * point.z + matrix[2][3];
        Point3::new(x, y, z)
    }

    /// 变换向量（忽略平移）。
    pub fn apply_vector(self, vector: Vec3) -> Vec3 {
        let matrix = self.matrix;
        Vec3::new(
            matrix[0][0] * vector.x + matrix[0][1] * vector.y + matrix[0][2] * vector.z,
            matrix[1][0] * vector.x + matrix[1][1] * vector.y + matrix[1][2] * vector.z,
            matrix[2][0] * vector.x + matrix[2][1] * vector.y + matrix[2][2] * vector.z,
        )
    }

    /// 组合变换：先 `self` 后 `other`（矩阵乘法 `other * self`）。
    pub fn then(self, other: Self) -> Self {
        let mut result = [[0.0_f64; 4]; 4];
        for row in 0..4 {
            for column in 0..4 {
                let mut value = 0.0;
                for k in 0..4 {
                    value += other.matrix[row][k] * self.matrix[k][column];
                }
                result[row][column] = value;
            }
        }
        Self::from_matrix(result)
    }
}

/// 轴对齐包围盒。构造时自动归一化 min/max。
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Box3 {
    pub min: Point3,
    pub max: Point3,
}

impl Box3 {
    pub fn new(a: Point3, b: Point3) -> Self {
        Self {
            min: Point3::new(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z)),
            max: Point3::new(a.x.max(b.x), a.y.max(b.y), a.z.max(b.z)),
        }
    }

    pub fn from_points(points: &[Point3]) -> Option<Self> {
        let (first, rest) = points.split_first()?;
        let mut result = Self::new(*first, *first);
        for point in rest {
            result = result.union_point(*point);
        }
        Some(result)
    }

    pub fn union(self, other: Self) -> Self {
        Self {
            min: Point3::new(
                self.min.x.min(other.min.x),
                self.min.y.min(other.min.y),
                self.min.z.min(other.min.z),
            ),
            max: Point3::new(
                self.max.x.max(other.max.x),
                self.max.y.max(other.max.y),
                self.max.z.max(other.max.z),
            ),
        }
    }

    pub fn union_point(self, point: Point3) -> Self {
        self.union(Self::new(point, point))
    }

    pub fn contains(self, point: Point3) -> bool {
        point.x >= self.min.x
            && point.x <= self.max.x
            && point.y >= self.min.y
            && point.y <= self.max.y
            && point.z >= self.min.z
            && point.z <= self.max.z
    }

    pub fn center(self) -> Point3 {
        Point3::new(
            (self.min.x + self.max.x) * 0.5,
            (self.min.y + self.max.y) * 0.5,
            (self.min.z + self.max.z) * 0.5,
        )
    }

    pub fn size(self) -> Vec3 {
        self.max - self.min
    }
}

/// 由平面法向构造平面内正交基 `(u, v)`，满足 `v = n × u`。
///
/// 参考轴选取是确定的：法向 `y` 分量绝对值 < 0.9 时用 `+Y`，否则用 `+X`，
/// 再取 `u = normalize(reference × n)`。这是常见的 arbitrary-axis 约定
/// （DXF/graphics Gems），保证同一法向总得到同一组基——椭圆转角、3dm 平面
/// 往返都依赖这一确定性。`normal` 退化（长度 0 / 非有限）时返回 `None`。
pub fn plane_basis(normal: Vec3) -> Option<(Vec3, Vec3)> {
    let n = normal.normalized()?;
    let reference = if n.y.abs() < 0.9 { Vec3::Y } else { Vec3::X };
    let u = reference.cross(n).normalized()?;
    let v = n.cross(u);
    Some((u, v))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vector_ops() {
        let a = Vec3::new(1.0, 2.0, 3.0);
        let b = Vec3::new(4.0, 5.0, 6.0);
        assert_eq!(a + b, Vec3::new(5.0, 7.0, 9.0));
        assert_eq!(b - a, Vec3::new(3.0, 3.0, 3.0));
        assert_eq!(a.dot(b), 32.0);
        assert_eq!(a.cross(Vec3::Z), Vec3::new(2.0, -1.0, 0.0));
        assert!((a.length() - 14.0_f64.sqrt()).abs() < 1e-12);
        assert!(Vec3::ZERO.normalized().is_none());
        assert_eq!(Vec3::new(3.0, 0.0, 0.0).normalized(), Some(Vec3::X));
    }

    #[test]
    fn point_ops() {
        let a = Point3::new(1.0, 2.0, 3.0);
        let b = Point3::new(4.0, 6.0, 3.0);
        assert_eq!(b - a, Vec3::new(3.0, 4.0, 0.0));
        assert!((a.distance_to(b) - 5.0).abs() < 1e-12);
        assert_eq!(a + Vec3::X, Point3::new(2.0, 2.0, 3.0));
    }

    #[test]
    fn transform_translation_and_compose() {
        let translation = Transform::from_translation(Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(
            translation.apply_point(Point3::ORIGIN),
            Point3::new(1.0, 2.0, 3.0)
        );
        assert_eq!(translation.apply_vector(Vec3::X), Vec3::X);
        let twice = translation.then(translation);
        assert_eq!(
            twice.apply_point(Point3::ORIGIN),
            Point3::new(2.0, 4.0, 6.0)
        );

        // 非交换组合验证：旋转 90°(Z) 与平移 (1,0,0) 的不同先后顺序。
        let rotate_z_90 = Transform::from_matrix([
            [0.0, -1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        let translate_x = Transform::from_translation(Vec3::new(1.0, 0.0, 0.0));
        let rot_then_trans = rotate_z_90.then(translate_x);
        let trans_then_rot = translate_x.then(rotate_z_90);
        // 点 (1,0,0)：先旋转得 (0,1,0) 再平移得 (1,1,0)；先平移得 (2,0,0) 再旋转得 (0,2,0)。
        assert_eq!(
            rot_then_trans.apply_point(Point3::new(1.0, 0.0, 0.0)),
            Point3::new(1.0, 1.0, 0.0)
        );
        assert_eq!(
            trans_then_rot.apply_point(Point3::new(1.0, 0.0, 0.0)),
            Point3::new(0.0, 2.0, 0.0)
        );
        assert_ne!(rot_then_trans, trans_then_rot);
    }

    #[test]
    fn box_union_and_contains() {
        let cube = Box3::new(Point3::new(1.0, 1.0, 1.0), Point3::new(-1.0, -1.0, -1.0));
        assert_eq!(cube.min, Point3::new(-1.0, -1.0, -1.0));
        assert!(cube.contains(Point3::ORIGIN));
        assert!(!cube.contains(Point3::new(2.0, 0.0, 0.0)));
        let union = cube.union_point(Point3::new(3.0, 0.0, 0.0));
        assert_eq!(union.max, Point3::new(3.0, 1.0, 1.0));
    }

    #[test]
    fn json_uses_arrays() {
        let point = Point3::new(1.0, 2.0, 3.0);
        assert_eq!(serde_json::to_string(&point).unwrap(), "[1.0,2.0,3.0]");
        let parsed: Point3 = serde_json::from_str("[1.0,2.0,3.0]").unwrap();
        assert_eq!(parsed, point);
        let vector = Vec3::new(0.0, -1.0, 2.0);
        assert_eq!(serde_json::to_string(&vector).unwrap(), "[0.0,-1.0,2.0]");
    }

    #[test]
    fn vector_assign_ops_and_display() {
        let mut vector = Vec3::new(1.0, 2.0, 3.0);
        vector += Vec3::new(1.0, 1.0, 1.0);
        assert_eq!(vector, Vec3::new(2.0, 3.0, 4.0));
        vector -= Vec3::new(0.5, 0.5, 0.5);
        assert_eq!(vector, Vec3::new(1.5, 2.5, 3.5));
        assert_eq!(2.0 * Vec3::X, Vec3::new(2.0, 0.0, 0.0));
        assert_eq!(Vec3::new(2.0, 4.0, 6.0) / 2.0, Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(-Vec3::X, Vec3::new(-1.0, 0.0, 0.0));
        assert_eq!(Vec3::new(1.0, 2.5, -3.0).to_string(), "(1, 2.5, -3)");
    }

    #[test]
    fn vector_numeric_helpers_and_degenerate_normalization() {
        let a = Vec3::new(1.0, 2.0, 2.0);
        assert_eq!(a.length_squared(), 9.0);
        assert_eq!(a.length(), 3.0);
        assert!(a.is_finite());
        assert!(!Vec3::new(f64::INFINITY, 0.0, 0.0).is_finite());
        assert!(!Vec3::new(f64::NAN, 0.0, 0.0).is_finite());
        assert!((a.distance_to(Vec3::new(1.0, 2.0, 0.0)) - 2.0).abs() < 1e-12);
        assert!(a.approx_eq(Vec3::new(1.0 + 1e-9, 2.0, 2.0), 1e-6));
        assert!(!a.approx_eq(Vec3::new(1.1, 2.0, 2.0), 1e-6));

        // 长度为 0 / 非有限的向量不产生 NaN 单位向量。
        assert_eq!(Vec3::ZERO.normalized(), None);
        assert_eq!(Vec3::new(f64::INFINITY, 0.0, 0.0).normalized(), None);
        assert_eq!(Vec3::new(f64::NAN, 0.0, 0.0).normalized(), None);
        assert_eq!(
            Vec3::from_array([0.0, 0.0, 5.0]).normalized(),
            Some(Vec3::Z)
        );
        assert_eq!(
            Vec3::from_array([1.0, 2.0, 3.0]).to_array(),
            [1.0, 2.0, 3.0]
        );
    }

    #[test]
    fn point_helpers_and_assign_ops() {
        let a = Point3::new(1.0, 2.0, 3.0);
        assert_eq!(Point3::from_array([1.0, 2.0, 3.0]), a);
        assert_eq!(a.to_vec3(), Vec3::new(1.0, 2.0, 3.0));
        assert_eq!(a.to_array(), [1.0, 2.0, 3.0]);
        assert!(a.is_finite());
        assert!(!Point3::new(f64::NAN, 0.0, 0.0).is_finite());
        assert_eq!(
            a.lerp(Point3::new(3.0, 4.0, 5.0), 0.5),
            Point3::new(2.0, 3.0, 4.0)
        );
        assert!(a.approx_eq(Point3::new(1.0 + 1e-9, 2.0, 3.0), 1e-6));
        assert!(!a.approx_eq(Point3::new(2.0, 2.0, 3.0), 1e-6));

        let mut b = Point3::ORIGIN;
        b += Vec3::new(1.0, 2.0, 3.0);
        assert_eq!(b, a);
        b -= Vec3::new(1.0, 1.0, 1.0);
        assert_eq!(b, Point3::new(0.0, 1.0, 2.0));
        assert_eq!(Point3::new(1.0, 2.0, 3.0).to_string(), "(1, 2, 3)");
    }

    #[test]
    fn point2_roundtrip_and_distance() {
        let origin = Point2::ORIGIN;
        assert_eq!(origin, Point2::new(0.0, 0.0));
        let point = Point2::from_array([3.0, 4.0]);
        assert_eq!(point.to_array(), [3.0, 4.0]);
        assert!(point.is_finite());
        assert!(!Point2::new(f64::INFINITY, 0.0).is_finite());
        assert!((point.distance_to(origin) - 5.0).abs() < 1e-12);

        let text = serde_json::to_string(&point).unwrap();
        assert_eq!(text, "[3.0,4.0]");
        assert_eq!(serde_json::from_str::<Point2>(&text).unwrap(), point);
    }

    #[test]
    fn transform_default_matrix_is_finite_and_serializes() {
        let transform = Transform::default();
        assert_eq!(transform, Transform::identity());
        assert!(transform.is_finite());
        assert!(!Transform::from_matrix([[f64::NAN; 4]; 4]).is_finite());

        let custom = Transform::from_matrix([
            [1.0, 0.0, 0.0, 1.0],
            [0.0, 1.0, 0.0, 2.0],
            [0.0, 0.0, 1.0, 3.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        assert_eq!(
            custom.apply_point(Point3::ORIGIN),
            Point3::new(1.0, 2.0, 3.0)
        );
        let value = serde_json::to_value(custom).unwrap();
        assert_eq!(value["matrix"][0][3], 1.0);
        assert_eq!(serde_json::from_value::<Transform>(value).unwrap(), custom);
    }

    #[test]
    fn box_from_points_union_center_and_size() {
        assert_eq!(Box3::from_points(&[]), None);
        let boxed = Box3::from_points(&[
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-1.0, 2.0, 0.0),
            Point3::new(0.0, 0.0, 3.0),
        ])
        .unwrap();
        assert_eq!(boxed.min, Point3::new(-1.0, 0.0, 0.0));
        assert_eq!(boxed.max, Point3::new(1.0, 2.0, 3.0));
        assert_eq!(boxed.center(), Point3::new(0.0, 1.0, 1.5));
        assert_eq!(boxed.size(), Vec3::new(2.0, 2.0, 3.0));
        assert!(boxed.contains(Point3::new(1.0, 2.0, 3.0)));

        let union = Box3::new(Point3::ORIGIN, Point3::new(1.0, 1.0, 1.0)).union(Box3::new(
            Point3::new(-2.0, -2.0, -2.0),
            Point3::new(0.5, 0.5, 0.5),
        ));
        assert_eq!(union.min, Point3::new(-2.0, -2.0, -2.0));
        let value = serde_json::to_value(union).unwrap();
        assert_eq!(value["min"], serde_json::json!([-2.0, -2.0, -2.0]));
        assert_eq!(serde_json::from_value::<Box3>(value).unwrap(), union);
    }

    #[test]
    fn plane_basis_covers_both_reference_axes_and_degenerate_normals() {
        // |n.y| < 0.9：参考 +Y，u = Y × n。
        let (u, v) = plane_basis(Vec3::Z).unwrap();
        assert!(u.approx_eq(Vec3::X, 1e-12));
        assert!(v.approx_eq(Vec3::Y, 1e-12));

        // |n.y| >= 0.9：参考 +X，u = X × n。
        let (u, v) = plane_basis(Vec3::Y).unwrap();
        assert!(u.approx_eq(Vec3::Z, 1e-12), "u = {u:?}");
        assert!(v.approx_eq(Vec3::X, 1e-12), "v = {v:?}");

        // 零向量 / 非有限向量退化。
        assert_eq!(plane_basis(Vec3::ZERO), None);
        assert_eq!(plane_basis(Vec3::new(f64::NAN, 0.0, 0.0)), None);
        assert_eq!(plane_basis(Vec3::new(f64::INFINITY, 0.0, 0.0)), None);

        // 同一法向总得到同一组基（确定性）。
        assert_eq!(plane_basis(Vec3::Z), plane_basis(Vec3::Z * 5.0));
    }
}
