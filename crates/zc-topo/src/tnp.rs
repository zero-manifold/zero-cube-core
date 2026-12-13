//! Semantic Topological Naming (TNP) tags inspired by `solidcraft::persistent_name`.

use core::fmt;

/// Identifier of a parametric feature in the timeline (`F1`, `F2`, ...).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FeatureId(pub u64);

/// Semantic role of a topological entity within its creating feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TopoRole {
    /// Top cap face (`+Z`).
    Top,
    /// Bottom cap face (`-Z`).
    Bottom,
    /// Side face or edge indexed deterministically from a profile segment.
    Side(u32),
    /// Vertex indexed deterministically within a feature.
    Vertex(u32),
    /// Edge indexed deterministically within a feature.
    Edge(u32),
    /// Blend/fillet/chamfer entity.
    Blend(u32),
    /// Shell offset entity.
    Inner(u32),
    /// Split fragment generated from a parent face during a boolean operation (`F50`).
    Split(u32),
}

/// Persistent semantic tag attached to B-Rep entities so downstream features survive history edits.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TopoTag {
    /// Originating feature in the parametric timeline.
    pub feature: FeatureId,
    /// Deterministic role within that feature.
    pub role: TopoRole,
}

impl TopoTag {
    /// Creates a new semantic tag.
    pub const fn new(feature_id: u64, role: TopoRole) -> Self {
        Self {
            feature: FeatureId(feature_id),
            role,
        }
    }
}

impl fmt::Display for TopoTag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.role {
            TopoRole::Top => write!(f, "F{}:top", self.feature.0),
            TopoRole::Bottom => write!(f, "F{}:bottom", self.feature.0),
            TopoRole::Side(i) => write!(f, "F{}:side:{i}", self.feature.0),
            TopoRole::Vertex(i) => write!(f, "F{}:v:{i}", self.feature.0),
            TopoRole::Edge(i) => write!(f, "F{}:e:{i}", self.feature.0),
            TopoRole::Blend(i) => write!(f, "F{}:blend:{i}", self.feature.0),
            TopoRole::Inner(i) => write!(f, "F{}:inner:{i}", self.feature.0),
            TopoRole::Split(i) => write!(f, "F{}:split:{i}", self.feature.0),
        }
    }
}
