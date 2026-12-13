//! Surface-Surface Intersection (`SSI`) and curve/face trimming (`F47`).

use zc_math::{BBox3, Point3, Vec3};
use zc_topo::{Brep, FaceId, SolidId};

#[inline]
pub(crate) fn sub_p(a: Point3, b: Point3) -> Vec3 {
    Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}

#[inline]
pub(crate) fn add_pv(p: Point3, v: Vec3) -> Point3 {
    Point3::new(p.x + v.x, p.y + v.y, p.z + v.z)
}

#[inline]
pub(crate) fn scale_v(v: Vec3, s: f64) -> Vec3 {
    Vec3::new(v.x * s, v.y * s, v.z * s)
}

#[inline]
pub(crate) fn neg_v(v: Vec3) -> Vec3 {
    Vec3::new(-v.x, -v.y, -v.z)
}

#[inline]
pub(crate) fn bbox_from_points(pts: &[Point3]) -> Option<BBox3> {
    let first = *pts.first()?;
    let mut min = first;
    let mut max = first;
    for &p in &pts[1..] {
        min.x = min.x.min(p.x);
        min.y = min.y.min(p.y);
        min.z = min.z.min(p.z);
        max.x = max.x.max(p.x);
        max.y = max.y.max(p.y);
        max.z = max.z.max(p.z);
    }
    Some(BBox3::new(min, max))
}

/// Plane defined by an origin point and unit normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    /// Point on the plane.
    pub origin: Point3,
    /// Unit normal vector.
    pub normal: Vec3,
}

impl Plane {
    /// Constructs a plane from a polygon's vertices (Newell's method).
    #[must_use]
    pub fn from_polygon(pts: &[Point3]) -> Option<Self> {
        if pts.len() < 3 {
            return None;
        }
        let mut nx = 0.0;
        let mut ny = 0.0;
        let mut nz = 0.0;
        let n = pts.len();
        for i in 0..n {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            nx += (a.y - b.y) * (a.z + b.z);
            ny += (a.z - b.z) * (a.x + b.x);
            nz += (a.x - b.x) * (a.y + b.y);
        }
        let normal = Vec3::new(nx, ny, nz).normalized()?;
        Some(Self {
            origin: pts[0],
            normal,
        })
    }

    /// Signed distance from `point` to this plane.
    #[must_use]
    pub fn signed_distance(&self, point: Point3) -> f64 {
        sub_p(point, self.origin).dot(self.normal)
    }
}

/// Classification of a 2D/3D surface touch or intersection.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TouchKind {
    /// No intersection or contact.
    Disjoint,
    /// Single-point 2D/3D contact.
    Point(Point3),
    /// Coplanar or collinear segment contact.
    Coplanar,
    /// Transversal line intersection.
    Transversal,
}

/// Trimmed intersection segment between two B-Rep faces.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SsiSegment {
    /// Start point of the trimmed intersection segment.
    pub start: Point3,
    /// End point of the trimmed intersection segment.
    pub end: Point3,
    /// Face from the first operand.
    pub face_a: FaceId,
    /// Face from the second operand.
    pub face_b: FaceId,
    /// `true` if the two faces are coplanar along this segment.
    pub coplanar: bool,
}

/// Result of splitting a planar polygon against a cutting plane.
#[derive(Debug, Clone, PartialEq)]
pub struct PolygonSplit {
    /// Sub-polygon on the positive side (`signed_distance >= -tol`), if any.
    pub front: Option<Vec<Point3>>,
    /// Sub-polygon on the negative side (`signed_distance <= tol`), if any.
    pub back: Option<Vec<Point3>>,
    /// Intersection segment lying on the cutting plane, if the plane cuts across the polygon.
    pub on_segment: Option<(Point3, Point3)>,
}

/// Computes the trimmed intersection segment (or point contact) between two planar faces.
#[must_use]
pub fn intersect_planar_faces(
    poly_a: &[Point3],
    face_a: FaceId,
    poly_b: &[Point3],
    face_b: FaceId,
    tol: f64,
) -> (TouchKind, Option<SsiSegment>) {
    let Some(plane_a) = Plane::from_polygon(poly_a) else {
        return (TouchKind::Disjoint, None);
    };
    let Some(plane_b) = Plane::from_polygon(poly_b) else {
        return (TouchKind::Disjoint, None);
    };

    let dir_raw = plane_a.normal.cross(plane_b.normal);
    let dir_len = dir_raw.len();

    if dir_len <= tol {
        let dist = plane_a.signed_distance(plane_b.origin).abs();
        if dist > tol {
            return (TouchKind::Disjoint, None);
        }
        for &pa in poly_a {
            for &pb in poly_b {
                if pa.dist(pb) <= tol && !polygons_overlap_area(poly_a, poly_b, plane_a.normal, tol)
                {
                    return (TouchKind::Point(pa), None);
                }
            }
        }
        return (TouchKind::Coplanar, None);
    }

    let dir = scale_v(dir_raw, 1.0 / dir_len);
    let Some(line_origin) = intersect_planes_line_point(plane_a, plane_b, dir_raw) else {
        return (TouchKind::Disjoint, None);
    };

    let Some((ta0, ta1)) = clip_line_to_polygon(line_origin, dir, poly_a, plane_a.normal, tol)
    else {
        return (TouchKind::Disjoint, None);
    };
    let Some((tb0, tb1)) = clip_line_to_polygon(line_origin, dir, poly_b, plane_b.normal, tol)
    else {
        return (TouchKind::Disjoint, None);
    };

    let t_start = ta0.max(tb0);
    let t_end = ta1.min(tb1);
    if t_end < t_start - tol {
        return (TouchKind::Disjoint, None);
    }
    if (t_end - t_start).abs() <= tol {
        let pt = add_pv(line_origin, scale_v(dir, (t_start + t_end) * 0.5));
        return (TouchKind::Point(pt), None);
    }

    let start = add_pv(line_origin, scale_v(dir, t_start));
    let end = add_pv(line_origin, scale_v(dir, t_end));
    (
        TouchKind::Transversal,
        Some(SsiSegment {
            start,
            end,
            face_a,
            face_b,
            coplanar: false,
        }),
    )
}

/// Splits a planar polygon against `plane` using exact linear edge clipping (`F47`).
#[must_use]
pub fn trim_polygon_by_plane(poly: &[Point3], plane: Plane, tol: f64) -> PolygonSplit {
    if poly.len() < 3 {
        return PolygonSplit {
            front: None,
            back: None,
            on_segment: None,
        };
    }

    let dists: Vec<f64> = poly.iter().map(|&p| plane.signed_distance(p)).collect();
    let has_pos = dists.iter().any(|&d| d > tol);
    let has_neg = dists.iter().any(|&d| d < -tol);

    if !has_neg {
        return PolygonSplit {
            front: Some(poly.to_vec()),
            back: None,
            on_segment: None,
        };
    }
    if !has_pos {
        return PolygonSplit {
            front: None,
            back: Some(poly.to_vec()),
            on_segment: None,
        };
    }

    let mut front = Vec::with_capacity(poly.len() + 2);
    let mut back = Vec::with_capacity(poly.len() + 2);
    let mut cross_pts = Vec::with_capacity(2);
    let n = poly.len();

    for i in 0..n {
        let j = (i + 1) % n;
        let a = poly[i];
        let b = poly[j];
        let da = dists[i];
        let db = dists[j];

        let a_front = da >= -tol;
        let b_front = db >= -tol;
        let a_back = da <= tol;
        let b_back = db <= tol;

        if a_front {
            push_unique(&mut front, a, tol);
        }
        if a_back {
            push_unique(&mut back, a, tol);
        }

        if (da > tol && db < -tol) || (da < -tol && db > tol) {
            let t = da / (da - db);
            let hit = add_pv(a, scale_v(sub_p(b, a), t));
            push_unique(&mut front, hit, tol);
            push_unique(&mut back, hit, tol);
            push_unique(&mut cross_pts, hit, tol);
        } else if a_front != b_front || a_back != b_back {
            if da.abs() <= tol {
                push_unique(&mut cross_pts, a, tol);
            }
            if db.abs() <= tol {
                push_unique(&mut cross_pts, b, tol);
            }
        }
    }

    let on_segment = if cross_pts.len() >= 2 {
        Some((cross_pts[0], cross_pts[1]))
    } else {
        None
    };

    PolygonSplit {
        front: (front.len() >= 3).then_some(front),
        back: (back.len() >= 3).then_some(back),
        on_segment,
    }
}

/// Runs SSI across all face pairs of two B-Rep solids, returning trimmed curves and 2D touch points.
#[must_use]
pub fn intersect_solids_ssi(
    brep: &Brep,
    solid_a: SolidId,
    solid_b: SolidId,
    tol: f64,
) -> (Vec<SsiSegment>, Vec<Point3>) {
    let faces_a = collect_solid_faces(brep, solid_a);
    let faces_b = collect_solid_faces(brep, solid_b);
    let mut segments = Vec::new();
    let mut touch_points = Vec::new();

    for (fa, poly_a, box_a) in &faces_a {
        for (fb, poly_b, box_b) in &faces_b {
            if !bboxes_overlap(*box_a, *box_b, tol) {
                continue;
            }
            match intersect_planar_faces(poly_a, *fa, poly_b, *fb, tol) {
                (TouchKind::Transversal, Some(seg)) => segments.push(seg),
                (TouchKind::Point(pt), _) => push_unique(&mut touch_points, pt, tol),
                _ => {}
            }
        }
    }

    (segments, touch_points)
}

pub(crate) fn collect_solid_faces(
    brep: &Brep,
    solid_id: SolidId,
) -> Vec<(FaceId, Vec<Point3>, BBox3)> {
    let Some(solid) = brep.solids.get(solid_id.index() as usize) else {
        return Vec::new();
    };
    let Some(shell_id) = solid.shells.first() else {
        return Vec::new();
    };
    let Some(shell) = brep.shells.get(shell_id.index() as usize) else {
        return Vec::new();
    };
    let mut out = Vec::with_capacity(shell.faces.len());
    for &fid in &shell.faces {
        let Some(face) = brep.faces.get(fid.index() as usize) else {
            continue;
        };
        let Some(loop_data) = brep.loops.get(face.outer_loop.index() as usize) else {
            continue;
        };
        let pts: Vec<Point3> = loop_data
            .vertices
            .iter()
            .filter_map(|vid| brep.vertices.get(vid.index() as usize).map(|v| v.point))
            .collect();
        if let Some(bbox) = bbox_from_points(&pts) {
            out.push((fid, pts, bbox));
        }
    }
    out
}

pub(crate) fn bboxes_overlap(a: BBox3, b: BBox3, tol: f64) -> bool {
    a.min.x <= b.max.x + tol
        && a.max.x >= b.min.x - tol
        && a.min.y <= b.max.y + tol
        && a.max.y >= b.min.y - tol
        && a.min.z <= b.max.z + tol
        && a.max.z >= b.min.z - tol
}

fn intersect_planes_line_point(a: Plane, b: Plane, n_cross: Vec3) -> Option<Point3> {
    let denom = n_cross.dot(n_cross);
    if denom <= 1e-18 {
        return None;
    }
    let da = a.normal.dot(Vec3::new(a.origin.x, a.origin.y, a.origin.z));
    let db = b.normal.dot(Vec3::new(b.origin.x, b.origin.y, b.origin.z));
    let lhs = Vec3::new(
        b.normal.x * da - a.normal.x * db,
        b.normal.y * da - a.normal.y * db,
        b.normal.z * da - a.normal.z * db,
    );
    let p = scale_v(lhs.cross(n_cross), 1.0 / denom);
    Some(Point3::new(p.x, p.y, p.z))
}

fn clip_line_to_polygon(
    line_origin: Point3,
    line_dir: Vec3,
    poly: &[Point3],
    plane_normal: Vec3,
    tol: f64,
) -> Option<(f64, f64)> {
    let mut ts = Vec::new();
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let edge = sub_p(b, a);
        let in_normal = plane_normal.cross(edge);
        let denom = line_dir.dot(in_normal);
        let num = sub_p(a, line_origin).dot(in_normal);
        if denom.abs() <= tol {
            continue;
        }
        let t = num / denom;
        let hit = add_pv(line_origin, scale_v(line_dir, t));
        let edge_len_sq = edge.dot(edge);
        if edge_len_sq > tol * tol {
            let s = sub_p(hit, a).dot(edge) / edge_len_sq;
            if s >= -tol && s <= 1.0 + tol {
                ts.push(t);
            }
        }
    }
    if ts.is_empty() {
        return None;
    }
    let min_t = ts.iter().copied().fold(f64::INFINITY, f64::min);
    let max_t = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Some((min_t, max_t))
}

fn polygons_overlap_area(poly_a: &[Point3], poly_b: &[Point3], normal: Vec3, tol: f64) -> bool {
    let ca = centroid(poly_a);
    let cb = centroid(poly_b);
    point_in_polygon_3d(ca, poly_b, normal, tol) || point_in_polygon_3d(cb, poly_a, normal, tol)
}

pub(crate) fn centroid(poly: &[Point3]) -> Point3 {
    let inv = 1.0 / poly.len().max(1) as f64;
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut sz = 0.0;
    for &p in poly {
        sx += p.x;
        sy += p.y;
        sz += p.z;
    }
    Point3::new(sx * inv, sy * inv, sz * inv)
}

pub(crate) fn point_in_polygon_3d(pt: Point3, poly: &[Point3], normal: Vec3, tol: f64) -> bool {
    if poly.len() < 3 {
        return false;
    }
    let u = if normal.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0).cross(normal)
    } else {
        Vec3::new(0.0, 1.0, 0.0).cross(normal)
    }
    .normalized()
    .unwrap_or_else(|| Vec3::new(1.0, 0.0, 0.0));
    let v = normal.cross(u);

    let px = sub_p(pt, poly[0]).dot(u);
    let py = sub_p(pt, poly[0]).dot(v);

    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let j = (i + 1) % n;
        let ax = sub_p(poly[i], poly[0]).dot(u);
        let ay = sub_p(poly[i], poly[0]).dot(v);
        let bx = sub_p(poly[j], poly[0]).dot(u);
        let by = sub_p(poly[j], poly[0]).dot(v);

        if point_on_segment_2d(px, py, ax, ay, bx, by, tol) {
            return true;
        }
        let cond = (ay > py) != (by > py);
        if cond {
            let x_int = ax + (py - ay) * (bx - ax) / (by - ay);
            if px < x_int {
                inside = !inside;
            }
        }
    }
    inside
}

fn point_on_segment_2d(px: f64, py: f64, ax: f64, ay: f64, bx: f64, by: f64, tol: f64) -> bool {
    let dx = bx - ax;
    let dy = by - ay;
    let len_sq = dx * dx + dy * dy;
    if len_sq <= tol * tol {
        return ((px - ax).powi(2) + (py - ay).powi(2)).sqrt() <= tol;
    }
    let cross = ((px - ax) * dy - (py - ay) * dx).abs();
    if cross / len_sq.sqrt() > tol {
        return false;
    }
    let dot = (px - ax) * dx + (py - ay) * dy;
    dot >= -tol && dot <= len_sq + tol
}

fn push_unique(pts: &mut Vec<Point3>, pt: Point3, tol: f64) {
    if pts.iter().all(|&existing| existing.dist(pt) > tol) {
        pts.push(pt);
    }
}
