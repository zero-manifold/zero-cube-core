//! Structural frame / weldment member profiles (`SquareTube`, `ChannelC`, `IBeam`).

use serde::{Deserialize, Serialize};
use zc_topo::{Brep, Kernel, SolidId};

use crate::extrude::{extrude_profile, ExtrudeParams};
use crate::profile::{Loop2D, Profile2D};
use crate::AlgosError;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum FrameSection {
    SquareTube {
        size: f64,
        wall: f64,
    },
    ChannelC {
        height: f64,
        width: f64,
        thickness: f64,
    },
    IBeam {
        height: f64,
        width: f64,
        thickness: f64,
    },
}

/// Extrudes a structural weldment profile of `length_mm` along `+Z`.
pub fn build_frame_member(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    section: FrameSection,
    length_mm: f64,
) -> Result<SolidId, AlgosError> {
    if !length_mm.is_finite() || length_mm <= 1e-3 {
        return Err(AlgosError::InvalidParameter(
            "frame length must be positive",
        ));
    }
    let (outer, holes) = match section {
        FrameSection::SquareTube { size, wall } => {
            if size <= 2.0 * wall || wall <= 1e-4 {
                return Err(AlgosError::InvalidParameter("invalid square tube section"));
            }
            let h = size * 0.5;
            let hi = h - wall;
            let o = vec![[-h, -h], [h, -h], [h, h], [-h, h]];
            let hole = vec![[-hi, -hi], [-hi, hi], [hi, hi], [hi, -hi]];
            (o, vec![hole])
        }
        FrameSection::ChannelC {
            height,
            width,
            thickness,
        } => {
            let hh = height * 0.5;
            let hw = width * 0.5;
            let t = thickness.min(hw * 0.45).min(hh * 0.45);
            let o = vec![
                [-hw, -hh],
                [hw, -hh],
                [hw, -hh + t],
                [-hw + t, -hh + t],
                [-hw + t, hh - t],
                [hw, hh - t],
                [hw, hh],
                [-hw, hh],
            ];
            (o, Vec::new())
        }
        FrameSection::IBeam {
            height,
            width,
            thickness,
        } => {
            let hh = height * 0.5;
            let hw = width * 0.5;
            let t = thickness.min(hw * 0.4).min(hh * 0.4);
            let wt = t * 0.5;
            let o = vec![
                [-hw, -hh],
                [hw, -hh],
                [hw, -hh + t],
                [wt, -hh + t],
                [wt, hh - t],
                [hw, hh - t],
                [hw, hh],
                [-hw, hh],
                [-hw, hh - t],
                [-wt, hh - t],
                [-wt, -hh + t],
                [-hw, -hh + t],
            ];
            (o, Vec::new())
        }
    };
    let prof = Profile2D {
        outer: Loop2D {
            points: outer,
            area: 1.0,
        },
        holes: holes
            .into_iter()
            .map(|h| Loop2D {
                points: h,
                area: -0.5,
            })
            .collect(),
    };
    extrude_profile(
        brep,
        kernel,
        feature_id,
        &prof,
        ExtrudeParams {
            distance: length_mm,
            symmetric: false,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builds_square_tube_and_ibeam_members() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let tube = build_frame_member(
            &mut brep,
            &kernel,
            1,
            FrameSection::SquareTube {
                size: 40.0,
                wall: 3.0,
            },
            200.0,
        );
        let ibeam = build_frame_member(
            &mut brep,
            &kernel,
            2,
            FrameSection::IBeam {
                height: 60.0,
                width: 30.0,
                thickness: 4.0,
            },
            200.0,
        );
        assert!(tube.is_ok());
        assert!(ibeam.is_ok());
    }
}
