use super::*;

#[test]
fn offset_mirror_patterns_and_ellipse_behave_exactly() {
    let sq = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let off = offset_polygon_2d(&sq, 2.0);
    assert!(off.is_ok());
    if let Ok(pts) = off {
        assert_eq!(pts[0], [-2.0, -2.0]);
        assert_eq!(pts[2], [12.0, 12.0]);
    }

    let segs = vec![Segment2D::new([2.0, 1.0], [5.0, 1.0])];
    let mir = mirror_segments_2d(&segs, [0.0, 0.0], [0.0, 1.0]);
    assert!((mir[0].start[0] + 2.0).abs() < 1e-9);
    assert!((mir[0].end[0] + 5.0).abs() < 1e-9);

    let lin = linear_pattern_segments_2d(&segs, 10.0, 0.0, 3);
    assert_eq!(lin.len(), 3);
    assert!((lin[2].start[0] - 22.0).abs() < 1e-9);

    let circ = circular_pattern_segments_2d(&segs, [0.0, 0.0], 4, TAU);
    assert_eq!(circ.len(), 4);

    let ell = ellipse_segments_2d([0.0, 0.0], 10.0, 5.0, 32);
    assert_eq!(ell.len(), 32);
}

#[test]
fn trim_and_extend_2d_exact_intersections() {
    let target = Segment2D::new([0.0, 0.0], [10.0, 0.0]);
    let cutter = Segment2D::new([6.0, -5.0], [6.0, 5.0]);
    let trimmed = trim_segment_2d(target, &[cutter], [8.0, 0.0]);
    assert!(trimmed.is_ok());
    if let Ok(rem) = trimmed {
        assert_eq!(rem.len(), 1);
        assert!((rem[0].start[0] - 0.0).abs() < 1e-6);
        assert!((rem[0].end[0] - 6.0).abs() < 1e-6);
    }

    let short = Segment2D::new([0.0, 0.0], [4.0, 0.0]);
    let wall = Segment2D::new([10.0, -5.0], [10.0, 5.0]);
    let extended = extend_segment_2d(short, &[wall], true, 50.0);
    assert!(extended.is_ok());
    if let Ok(ext) = extended {
        assert!((ext.end[0] - 10.0).abs() < 1e-6);
        assert!(ext.end[1].abs() < 1e-6);
    }
}

#[test]
fn fillet_and_chamfer_corner_2d_exact_oracle() {
    let seg_a = Segment2D::new([0.0, 0.0], [10.0, 0.0]);
    let seg_b = Segment2D::new([10.0, 0.0], [10.0, 10.0]);

    let filleted = fillet_corner_2d(seg_a, seg_b, 2.0, 12);
    assert!(filleted.is_ok());
    if let Ok(segs) = filleted {
        assert_eq!(segs.len(), 14);
        assert!((segs[0].end[0] - 8.0).abs() < 1e-6);
        assert!(segs[0].end[1].abs() < 1e-6);
        assert!((segs[13].start[0] - 10.0).abs() < 1e-6);
        assert!((segs[13].start[1] - 2.0).abs() < 1e-6);
        for s in &segs[1..13] {
            let r = (s.end[0] - 8.0).hypot(s.end[1] - 2.0);
            assert!((r - 2.0).abs() < 1e-6, "arc radius drift: {r}");
        }
    }

    let chamfered = chamfer_corner_2d(seg_a, seg_b, 3.0);
    assert!(chamfered.is_ok());
    if let Ok(segs) = chamfered {
        assert_eq!(segs.len(), 3);
        assert!((segs[1].start[0] - 7.0).abs() < 1e-6);
        assert!(segs[1].start[1].abs() < 1e-6);
        assert!((segs[1].end[0] - 10.0).abs() < 1e-6);
        assert!((segs[1].end[1] - 3.0).abs() < 1e-6);
    }

    assert!(fillet_corner_2d(seg_a, seg_b, 12.0, 8).is_err());
    let collinear = Segment2D::new([10.0, 0.0], [20.0, 0.0]);
    assert!(chamfer_corner_2d(seg_a, collinear, 2.0).is_err());
}
