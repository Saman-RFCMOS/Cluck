use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// 1 picometer = 1e-12 m = 1e-6 um. Fits +/-9.22 m chips in i64 without overflow.
pub const PM_PER_UM: f64 = 1e6;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct PointPm {
    pub x: i64,
    pub y: i64,
}

impl PointPm {
    pub const fn new(x: i64, y: i64) -> Self {
        Self { x, y }
    }

    pub fn from_um(x_um: f64, y_um: f64) -> Self {
        Self {
            x: (x_um * PM_PER_UM).round() as i64,
            y: (y_um * PM_PER_UM).round() as i64,
        }
    }

    pub fn to_um(self) -> [f64; 2] {
        [self.x as f64 / PM_PER_UM, self.y as f64 / PM_PER_UM]
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct BBoxPm {
    pub min_x: i64,
    pub min_y: i64,
    pub max_x: i64,
    pub max_y: i64,
}

impl BBoxPm {
    pub fn from_points(pts: &[PointPm]) -> Self {
        let mut min_x = pts[0].x;
        let mut max_x = pts[0].x;
        let mut min_y = pts[0].y;
        let mut max_y = pts[0].y;
        for p in &pts[1..] {
            if p.x < min_x {
                min_x = p.x;
            }
            if p.x > max_x {
                max_x = p.x;
            }
            if p.y < min_y {
                min_y = p.y;
            }
            if p.y > max_y {
                max_y = p.y;
            }
        }
        Self {
            min_x,
            min_y,
            max_x,
            max_y,
        }
    }

    pub fn union(self, other: Self) -> Self {
        Self {
            min_x: self.min_x.min(other.min_x),
            min_y: self.min_y.min(other.min_y),
            max_x: self.max_x.max(other.max_x),
            max_y: self.max_y.max(other.max_y),
        }
    }

    pub fn width_um(self) -> f64 {
        (self.max_x as f64 - self.min_x as f64) / PM_PER_UM
    }

    pub fn height_um(self) -> f64 {
        (self.max_y as f64 - self.min_y as f64) / PM_PER_UM
    }

    pub fn area_um2(self) -> f64 {
        self.width_um() * self.height_um()
    }

    pub fn center_um(self) -> [f64; 2] {
        [
            0.5 * (self.min_x as f64 + self.max_x as f64) / PM_PER_UM,
            0.5 * (self.min_y as f64 + self.max_y as f64) / PM_PER_UM,
        ]
    }

    /// Euclidean gap between two axis-aligned bounding boxes [pm] (0 if touching/overlapping).
    pub fn gap_pm(self, other: Self) -> f64 {
        let dx = (self.min_x.saturating_sub(other.max_x))
            .max(other.min_x.saturating_sub(self.max_x))
            .max(0) as f64;
        let dy = (self.min_y.saturating_sub(other.max_y))
            .max(other.min_y.saturating_sub(self.max_y))
            .max(0) as f64;
        dx.hypot(dy)
    }

    pub fn contains(self, other: Self) -> bool {
        self.min_x <= other.min_x
            && self.min_y <= other.min_y
            && self.max_x >= other.max_x
            && self.max_y >= other.max_y
    }

    pub fn overlaps_with_tol(self, other: Self, tol_pm: f64) -> bool {
        self.gap_pm(other) <= tol_pm
    }
}

/// Simple closed polygon (open vertex ring: last vertex != first vertex), CCW orientation.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PolygonPm {
    pub vertices: Vec<PointPm>,
}

impl PolygonPm {
    /// Normalize vertices: strip consecutive/closing duplicates, remove forward-collinear
    /// vertices, enforce CCW winding. Returns `None` if fewer than 3 vertices or zero area.
    pub fn normalized(mut vertices: Vec<PointPm>) -> Option<Self> {
        vertices.dedup();
        while vertices.len() >= 2 && vertices.first() == vertices.last() {
            vertices.pop();
        }
        if vertices.len() < 3 {
            return None;
        }

        // Remove strictly forward-collinear redundant vertices
        let mut changed = true;
        while changed && vertices.len() >= 3 {
            changed = false;
            let n = vertices.len();
            let mut next = Vec::with_capacity(n);
            for i in 0..n {
                let prev = vertices[(i + n - 1) % n];
                let curr = vertices[i];
                let nxt = vertices[(i + 1) % n];
                let cross = orient(prev, curr, nxt);
                let dot = ((curr.x - prev.x) as i128) * ((nxt.x - curr.x) as i128)
                    + ((curr.y - prev.y) as i128) * ((nxt.y - curr.y) as i128);
                if cross == 0 && dot >= 0 {
                    changed = true;
                } else {
                    next.push(curr);
                }
            }
            vertices = next;
        }

        if vertices.len() < 3 {
            return None;
        }

        let area2 = signed_area2_i128(&vertices);
        if area2 == 0 {
            return None;
        }
        if area2 < 0 {
            vertices.reverse();
        }

        Some(Self { vertices })
    }

    pub fn bbox(&self) -> BBoxPm {
        BBoxPm::from_points(&self.vertices)
    }

    pub fn signed_area_um2(&self) -> f64 {
        (signed_area2_i128(&self.vertices) as f64) * 0.5 / (PM_PER_UM * PM_PER_UM)
    }

    pub fn area_um2(&self) -> f64 {
        self.signed_area_um2().abs()
    }

    pub fn is_axis_aligned_rect(&self) -> bool {
        if self.vertices.len() != 4 {
            return false;
        }
        let bb = self.bbox();
        let rect_area = (bb.max_x - bb.min_x) as i128 * (bb.max_y - bb.min_y) as i128;
        rect_area > 0 && signed_area2_i128(&self.vertices).abs() == 2 * rect_area
    }

    /// Rotation-invariant vertex key for exact duplicate detection (polygons are already CCW).
    pub fn canonical_key(&self) -> Vec<PointPm> {
        let mut min_idx = 0;
        for i in 1..self.vertices.len() {
            if self.vertices[i] < self.vertices[min_idx] {
                min_idx = i;
            }
        }
        let mut key = Vec::with_capacity(self.vertices.len());
        key.extend_from_slice(&self.vertices[min_idx..]);
        key.extend_from_slice(&self.vertices[..min_idx]);
        key
    }
}

/// 2D affine transform in picometer units: [x'; y'] = [a b; c d][x; y] + [tx; ty].
#[derive(Debug, Clone, Copy)]
pub struct Affine2D {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub tx: f64,
    pub ty: f64,
}

impl Affine2D {
    pub const IDENTITY: Self = Self {
        a: 1.0,
        b: 0.0,
        c: 0.0,
        d: 1.0,
        tx: 0.0,
        ty: 0.0,
    };

    /// GDS-II transform order: (1) X-axis reflection (y -> -y), (2) mag, (3) CCW angle, (4) translate.
    pub fn from_gds_ref(reflect_x: bool, mag: f64, angle_deg: f64, tx_pm: f64, ty_pm: f64) -> Self {
        let theta = angle_deg * PI / 180.0;
        let (sin_t, cos_t) = theta.sin_cos();
        let sy = if reflect_x { -mag } else { mag };
        Self {
            a: cos_t * mag,
            b: -sin_t * sy,
            c: sin_t * mag,
            d: cos_t * sy,
            tx: tx_pm,
            ty: ty_pm,
        }
    }

    /// Compose `self(other(p))`.
    pub fn compose(&self, other: &Self) -> Self {
        Self {
            a: self.a * other.a + self.b * other.c,
            b: self.a * other.b + self.b * other.d,
            c: self.c * other.a + self.d * other.c,
            d: self.c * other.b + self.d * other.d,
            tx: self.a * other.tx + self.b * other.ty + self.tx,
            ty: self.c * other.tx + self.d * other.ty + self.ty,
        }
    }

    /// Uniform magnitude scale factor of this transform.
    pub fn scale(&self) -> f64 {
        self.a.hypot(self.c)
    }

    pub fn apply_pm(&self, x_pm: f64, y_pm: f64) -> PointPm {
        PointPm {
            x: (self.a * x_pm + self.b * y_pm + self.tx).round() as i64,
            y: (self.c * x_pm + self.d * y_pm + self.ty).round() as i64,
        }
    }
}

#[inline]
pub fn orient(a: PointPm, b: PointPm, c: PointPm) -> i128 {
    let abx = (b.x - a.x) as i128;
    let aby = (b.y - a.y) as i128;
    let acx = (c.x - a.x) as i128;
    let acy = (c.y - a.y) as i128;
    abx * acy - aby * acx
}

fn signed_area2_i128(pts: &[PointPm]) -> i128 {
    let origin = pts[0];
    let n = pts.len();
    let mut sum: i128 = 0;
    for i in 1..(n - 1) {
        sum += orient(origin, pts[i], pts[i + 1]);
    }
    sum
}

#[inline]
fn on_segment(a: PointPm, b: PointPm, p: PointPm) -> bool {
    p.x >= a.x.min(b.x) && p.x <= a.x.max(b.x) && p.y >= a.y.min(b.y) && p.y <= a.y.max(b.y)
}

pub fn segments_intersect(a: PointPm, b: PointPm, c: PointPm, d: PointPm) -> bool {
    let o1 = orient(a, b, c);
    let o2 = orient(a, b, d);
    let o3 = orient(c, d, a);
    let o4 = orient(c, d, b);

    if ((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0)) {
        return true;
    }
    if o1 == 0 && on_segment(a, b, c) {
        return true;
    }
    if o2 == 0 && on_segment(a, b, d) {
        return true;
    }
    if o3 == 0 && on_segment(c, d, a) {
        return true;
    }
    if o4 == 0 && on_segment(c, d, b) {
        return true;
    }
    false
}

/// Exact integer point-in-or-on-polygon test (even-odd ray casting along +x).
pub fn point_in_or_on_polygon(p: PointPm, poly: &PolygonPm) -> bool {
    let vs = &poly.vertices;
    let n = vs.len();
    let mut inside = false;
    for i in 0..n {
        let mut a = vs[i];
        let mut b = vs[(i + 1) % n];
        if orient(a, b, p) == 0 && on_segment(a, b, p) {
            return true;
        }
        if a.y > b.y {
            std::mem::swap(&mut a, &mut b);
        }
        if p.y >= a.y && p.y < b.y && orient(a, b, p) > 0 {
            inside = !inside;
        }
    }
    inside
}

fn point_to_segment_dist_pm(p: PointPm, a: PointPm, b: PointPm) -> f64 {
    let abx = (b.x - a.x) as f64;
    let aby = (b.y - a.y) as f64;
    let len2 = abx * abx + aby * aby;
    if len2 <= 0.0 {
        return ((p.x - a.x) as f64).hypot((p.y - a.y) as f64);
    }
    let t = (((p.x - a.x) as f64) * abx + ((p.y - a.y) as f64) * aby) / len2;
    let tc = t.clamp(0.0, 1.0);
    let qx = a.x as f64 + tc * abx;
    let qy = a.y as f64 + tc * aby;
    (p.x as f64 - qx).hypot(p.y as f64 - qy)
}

/// Exact polygon touch/overlap test (plus optional tolerance gap in picometers).
pub fn polygons_touch_or_overlap(a: &PolygonPm, b: &PolygonPm, tol_pm: f64) -> bool {
    if a.bbox().gap_pm(b.bbox()) > tol_pm {
        return false;
    }
    let na = a.vertices.len();
    let nb = b.vertices.len();
    for i in 0..na {
        let a0 = a.vertices[i];
        let a1 = a.vertices[(i + 1) % na];
        for j in 0..nb {
            let b0 = b.vertices[j];
            let b1 = b.vertices[(j + 1) % nb];
            if segments_intersect(a0, a1, b0, b1) {
                return true;
            }
        }
    }
    if point_in_or_on_polygon(a.vertices[0], b) || point_in_or_on_polygon(b.vertices[0], a) {
        return true;
    }
    if tol_pm > 0.0 {
        for &p in &a.vertices {
            for j in 0..nb {
                if point_to_segment_dist_pm(p, b.vertices[j], b.vertices[(j + 1) % nb]) <= tol_pm {
                    return true;
                }
            }
        }
        for &p in &b.vertices {
            for i in 0..na {
                if point_to_segment_dist_pm(p, a.vertices[i], a.vertices[(i + 1) % na]) <= tol_pm {
                    return true;
                }
            }
        }
    }
    false
}

/// True if polygon `poly` touches or overlaps axis-aligned rectangle `bb` within `tol_pm`.
pub fn polygon_overlaps_bbox(poly: &PolygonPm, bb: BBoxPm, tol_pm: f64) -> bool {
    let rect = PolygonPm {
        vertices: vec![
            PointPm::new(bb.min_x, bb.min_y),
            PointPm::new(bb.max_x, bb.min_y),
            PointPm::new(bb.max_x, bb.max_y),
            PointPm::new(bb.min_x, bb.max_y),
        ],
    };
    polygons_touch_or_overlap(poly, &rect, tol_pm)
}
