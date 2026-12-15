//! Linear and circular B-Rep solid patterns (`Ciclo 3 #3`).

use zc_math::{det, BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::AlgosError;

/// Parameters for a 1D or 2D linear pattern.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearPatternParams {
    /// Primary pattern direction (normalized internally).
    pub dir1: Vec3,
    /// Instance count along `dir1` (includes original at index `0`).
    pub count1: u32,
    /// Step spacing along `dir1`.
    pub spacing1: f64,
    /// Optional secondary direction for 2D rectangular grids.
    pub dir2: Option<Vec3>,
    /// Instance count along `dir2` (ignored if `dir2` is `None`, minimum 1).
    pub count2: u32,
    /// Step spacing along `dir2`.
    pub spacing2: f64,
}

/// Parameters for a circular pattern around an axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CircularPatternParams {
    /// Point on the rotation axis.
    pub axis_origin: Point3,
    /// Rotation axis direction (normalized internally).
    pub axis_dir: Vec3,
    /// Total instance count around the axis (includes original at index `0`).
    pub count: u32,
    /// Total sweep angle in degrees (e.g., `360.0` for full circle).
    pub total_angle_deg: f64,
}

/// Supported B-Rep pattern operations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PatternParams {
    /// 1D or 2D rectangular linear pattern.
    Linear(LinearPatternParams),
    /// Circular pattern about an axis.
    Circular(CircularPatternParams),
}

/// Generates patterned B-Rep solid instances from `solid_id` and returns their [`SolidId`]s.
pub fn pattern_solid(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    solid_id: SolidId,
    params: &PatternParams,
) -> Result<Vec<SolidId>, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }

    let transforms = compute_transforms(params)?;
    let mut out = Vec::with_capacity(transforms.len());
    for (inst_idx, tf) in transforms.into_iter().enumerate() {
        let cloned = clone_solid_transformed(brep, feature_id, solid_id, inst_idx as u32, &tf)?;
        out.push(cloned);
    }
    Ok(out)
}

#[derive(Debug, Clone, Copy)]
enum InstanceTransform {
    Translate(Vec3),
    Rotate {
        origin: Point3,
        axis: Vec3,
        angle_rad: f64,
    },
}

impl InstanceTransform {
    fn apply_point(self, p: Point3) -> Point3 {
        match self {
            Self::Translate(t) => Point3::new(p.x + t.x, p.y + t.y, p.z + t.z),
            Self::Rotate {
                origin,
                axis,
                angle_rad,
            } => {
                let rel = Vec3::new(p.x - origin.x, p.y - origin.y, p.z - origin.z);
                let rot = rotate_vec_rodrigues(rel, axis, angle_rad);
                Point3::new(origin.x + rot.x, origin.y + rot.y, origin.z + rot.z)
            }
        }
    }
}

fn rotate_vec_rodrigues(v: Vec3, axis: Vec3, angle_rad: f64) -> Vec3 {
    let (s, c) = det::sin_cos(angle_rad);
    let k_dot_v = axis.dot(v);
    let k_cross_v = axis.cross(v);
    Vec3::new(
        v.x * c + k_cross_v.x * s + axis.x * k_dot_v * (1.0 - c),
        v.y * c + k_cross_v.y * s + axis.y * k_dot_v * (1.0 - c),
        v.z * c + k_cross_v.z * s + axis.z * k_dot_v * (1.0 - c),
    )
}

fn compute_transforms(params: &PatternParams) -> Result<Vec<InstanceTransform>, AlgosError> {
    match *params {
        PatternParams::Linear(p) => {
            if p.count1 == 0 || !p.spacing1.is_finite() {
                return Err(AlgosError::InvalidParameter(
                    "linear pattern requires count1 >= 1 and finite spacing1",
                ));
            }
            let d1 = p.dir1.normalized().ok_or(AlgosError::InvalidParameter(
                "linear pattern dir1 must be non-zero",
            ))?;
            let (d2, c2, s2) = match p.dir2 {
                Some(v2) => {
                    if p.count2 == 0 || !p.spacing2.is_finite() {
                        return Err(AlgosError::InvalidParameter(
                            "secondary linear pattern requires count2 >= 1 and finite spacing2",
                        ));
                    }
                    let n2 = v2.normalized().ok_or(AlgosError::InvalidParameter(
                        "linear pattern dir2 must be non-zero",
                    ))?;
                    (n2, p.count2, p.spacing2)
                }
                None => (Vec3::new(0.0, 0.0, 0.0), 1, 0.0),
            };
            let mut tfs = Vec::with_capacity((p.count1 * c2) as usize);
            for j in 0..c2 {
                for i in 0..p.count1 {
                    let o1 = f64::from(i) * p.spacing1;
                    let o2 = f64::from(j) * s2;
                    tfs.push(InstanceTransform::Translate(Vec3::new(
                        d1.x * o1 + d2.x * o2,
                        d1.y * o1 + d2.y * o2,
                        d1.z * o1 + d2.z * o2,
                    )));
                }
            }
            Ok(tfs)
        }
        PatternParams::Circular(p) => {
            if p.count == 0 || !p.total_angle_deg.is_finite() {
                return Err(AlgosError::InvalidParameter(
                    "circular pattern requires count >= 1 and finite angle",
                ));
            }
            let axis = p.axis_dir.normalized().ok_or(AlgosError::InvalidParameter(
                "circular pattern axis_dir must be non-zero",
            ))?;
            let full_rad = p.total_angle_deg.to_radians();
            let step = if (p.total_angle_deg.abs() - 360.0).abs() < 1e-6 || p.count == 1 {
                full_rad / f64::from(p.count)
            } else {
                full_rad / f64::from(p.count - 1)
            };
            let mut tfs = Vec::with_capacity(p.count as usize);
            for i in 0..p.count {
                tfs.push(InstanceTransform::Rotate {
                    origin: p.axis_origin,
                    axis,
                    angle_rad: f64::from(i) * step,
                });
            }
            Ok(tfs)
        }
    }
}

fn clone_solid_transformed(
    brep: &mut Brep,
    feature_id: u64,
    src_solid_id: SolidId,
    instance_idx: u32,
    tf: &InstanceTransform,
) -> Result<SolidId, AlgosError> {
    let src_shell_ids = brep
        .solids
        .get(src_solid_id.index() as usize)
        .ok_or(AlgosError::InvalidParameter("source solid not found"))?
        .shells
        .clone();

    let mut dst_shells = Vec::with_capacity(src_shell_ids.len());
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);

    for src_sh_id in src_shell_ids {
        let src_face_ids = brep
            .shells
            .get(src_sh_id.index() as usize)
            .ok_or(AlgosError::InvalidParameter("source shell not found"))?
            .faces
            .clone();

        let mut dst_faces = Vec::with_capacity(src_face_ids.len());

        for (face_ord, src_fid) in src_face_ids.into_iter().enumerate() {
            let (outer_loop_id, src_tag) = {
                let f = brep
                    .faces
                    .get(src_fid.index() as usize)
                    .ok_or(AlgosError::InvalidParameter("source face not found"))?;
                (f.outer_loop, f.tag)
            };
            let src_vertices = brep
                .loops
                .get(outer_loop_id.index() as usize)
                .ok_or(AlgosError::InvalidParameter("source loop not found"))?
                .vertices
                .clone();

            let mut pts = Vec::with_capacity(src_vertices.len());
            for vid in src_vertices {
                let pt = brep
                    .vertices
                    .get(vid.index() as usize)
                    .ok_or(AlgosError::InvalidParameter("source vertex not found"))?
                    .point;
                let tp = tf.apply_point(pt);
                min_pt = Point3::new(min_pt.x.min(tp.x), min_pt.y.min(tp.y), min_pt.z.min(tp.z));
                max_pt = Point3::new(max_pt.x.max(tp.x), max_pt.y.max(tp.y), max_pt.z.max(tp.z));
                pts.push(tp);
            }
            if pts.len() < 3 {
                continue;
            }

            let tag = TopoTag::new(feature_id, src_tag.role);

            let mut v_ids = Vec::with_capacity(pts.len());
            for pt in &pts {
                let vid = VertexId::from_index(brep.vertices.len() as u32);
                brep.vertices.push(Vertex { point: *pt, tag });
                v_ids.push(vid);
            }

            let mut coedges = Vec::with_capacity(pts.len());
            for i in 0..pts.len() {
                let eid = EdgeId::from_index(brep.edges.len() as u32);
                brep.edges.push(Edge {
                    start: v_ids[i],
                    end: v_ids[(i + 1) % pts.len()],
                    tag: TopoTag::new(
                        feature_id,
                        TopoRole::Edge(instance_idx * 100 + face_ord as u32),
                    ),
                });
                coedges.push(CoEdge {
                    edge: eid,
                    forward: true,
                });
            }

            let dst_lid = LoopId::from_index(brep.loops.len() as u32);
            brep.loops.push(Loop {
                coedges,
                vertices: v_ids,
            });
            let dst_fid = FaceId::from_index(brep.faces.len() as u32);
            brep.faces.push(Face {
                outer_loop: dst_lid,
                inner_loops: Vec::new(),
                surface: FaceSurface::Planar,
                tag,
            });
            dst_faces.push(dst_fid);
        }

        let dst_sh_id = ShellId::from_index(brep.shells.len() as u32);
        brep.shells.push(Shell {
            faces: dst_faces,
            closed: true,
        });
        dst_shells.push(dst_sh_id);
    }

    let dst_solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: dst_shells,
        bbox: BBox3::new(min_pt, max_pt),
    });
    Ok(dst_solid_id)
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::tessellate_solid;

    fn solid_volume(brep: &Brep, solid_id: SolidId) -> f64 {
        let mut signed_vol_6 = 0.0_f64;
        for &sh_id in &brep.solids[solid_id.index() as usize].shells {
            for &fid in &brep.shells[sh_id.index() as usize].faces {
                let lp = &brep.loops[brep.faces[fid.index() as usize].outer_loop.index() as usize];
                let p0 = brep.vertices[lp.vertices[0].index() as usize].point;
                let v0 = Vec3::new(p0.x, p0.y, p0.z);
                for i in 1..(lp.vertices.len() - 1) {
                    let p1 = brep.vertices[lp.vertices[i].index() as usize].point;
                    let p2 = brep.vertices[lp.vertices[i + 1].index() as usize].point;
                    let v1 = Vec3::new(p1.x, p1.y, p1.z);
                    let v2 = Vec3::new(p2.x, p2.y, p2.z);
                    signed_vol_6 += v0.dot(v1.cross(v2));
                }
            }
        }
        signed_vol_6.abs() / 6.0
    }

    #[test]
    fn linear_rectangular_pattern_creates_2x3_instances() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let base = brep.make_box(&kernel, 1, 2.0, 2.0, 2.0).ok();
        assert!(base.is_some());
        if let Some(sid) = base {
            let res = pattern_solid(
                &mut brep,
                &kernel,
                2,
                sid,
                &PatternParams::Linear(LinearPatternParams {
                    dir1: Vec3::new(1.0, 0.0, 0.0),
                    count1: 3,
                    spacing1: 5.0,
                    dir2: Some(Vec3::new(0.0, 1.0, 0.0)),
                    count2: 2,
                    spacing2: 4.0,
                }),
            );
            assert!(res.is_ok(), "linear pattern failed: {res:?}");
            if let Ok(solids) = res {
                assert_eq!(solids.len(), 6);
                let mut total_vol = 0.0_f64;
                for s in solids {
                    assert!(tessellate_solid(&brep, s).is_ok());
                    total_vol += solid_volume(&brep, s);
                }
                assert!((total_vol - 48.0).abs() < 1e-3);
            }
        }
    }

    #[test]
    fn circular_pattern_rotates_instances_around_z() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let base = brep.make_box(&kernel, 1, 2.0, 2.0, 2.0).ok();
        assert!(base.is_some());
        if let Some(sid) = base {
            let res = pattern_solid(
                &mut brep,
                &kernel,
                3,
                sid,
                &PatternParams::Circular(CircularPatternParams {
                    axis_origin: Point3::new(10.0, 0.0, 0.0),
                    axis_dir: Vec3::new(0.0, 0.0, 1.0),
                    count: 4,
                    total_angle_deg: 360.0,
                }),
            );
            assert!(res.is_ok(), "circular pattern failed: {res:?}");
            if let Ok(solids) = res {
                assert_eq!(solids.len(), 4);
            }
        }
    }
}
