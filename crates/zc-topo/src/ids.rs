//! Typed `u32` arena handles for B-Rep entities.

/// Implemented by every typed B-Rep arena identifier.
pub trait ArenaId: Copy + Eq + core::fmt::Debug {
    /// Builds an id from a dense arena index.
    fn from_index(index: u32) -> Self;
    /// Returns the underlying `u32` arena index.
    fn index(self) -> u32;
}

macro_rules! typed_id {
    ($name:ident) => {
        impl $name {
            /// Creates an id from a raw `u32` arena index.
            pub const fn from_index(index: u32) -> Self {
                Self(index)
            }

            /// Returns the raw `u32` arena index.
            pub const fn index(self) -> u32 {
                self.0
            }

            /// Returns the index as `usize` for slice lookup.
            pub const fn as_usize(self) -> usize {
                self.0 as usize
            }
        }

        impl ArenaId for $name {
            fn from_index(index: u32) -> Self {
                Self(index)
            }

            fn index(self) -> u32 {
                self.0
            }
        }
    };
}

/// Handle to a vertex in a `Brep` arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct VertexId(pub u32);
typed_id!(VertexId);

/// Handle to an edge in a `Brep` arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeId(pub u32);
typed_id!(EdgeId);

/// Handle to a boundary loop in a `Brep` arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LoopId(pub u32);
typed_id!(LoopId);

/// Handle to a face in a `Brep` arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FaceId(pub u32);
typed_id!(FaceId);

/// Handle to a closed or open shell in a `Brep` arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ShellId(pub u32);
typed_id!(ShellId);

/// Handle to a solid in a `Brep` arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SolidId(pub u32);
typed_id!(SolidId);
