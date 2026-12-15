//! Compound TNP (`TopoTag`) persistence ledger across chained feature operations (`K05`).

use std::collections::HashMap;

use crate::tnp::{TopoRole, TopoTag};

/// Records ancestor-to-descendant `TopoTag` mappings across chained modeling operations.
#[derive(Debug, Clone, Default)]
pub struct TnpHistoryLedger {
    lineage: HashMap<TopoTag, Vec<TopoTag>>,
}

impl TnpHistoryLedger {
    pub fn new() -> Self {
        Self::default()
    }

    /// Registers that `parent` evolved into `children` (split, fillet, chamfer, boolean).
    pub fn record_evolution(&mut self, parent: TopoTag, children: Vec<TopoTag>) {
        self.lineage.entry(parent).or_default().extend(children);
    }

    /// Resolves all surviving descendant tags of `root` in the latest feature step.
    pub fn resolve_descendants(&self, root: TopoTag) -> Vec<TopoTag> {
        let Some(direct) = self.lineage.get(&root) else {
            return vec![root];
        };
        let mut out = Vec::new();
        for &child in direct {
            if self.lineage.contains_key(&child) {
                out.extend(self.resolve_descendants(child));
            } else {
                out.push(child);
            }
        }
        if out.is_empty() {
            vec![root]
        } else {
            out
        }
    }

    /// Filters resolved tags by expected [`TopoRole`].
    pub fn resolve_by_role(&self, root: TopoTag, role: TopoRole) -> Vec<TopoTag> {
        self.resolve_descendants(root)
            .into_iter()
            .filter(|t| t.role == role)
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_chained_split_and_fillet_lineage() {
        let mut ledger = TnpHistoryLedger::new();
        let base_top = TopoTag::new(1, TopoRole::Top);
        let split_a = TopoTag::new(2, TopoRole::Blend(0));
        let split_b = TopoTag::new(2, TopoRole::Blend(1));
        let final_a = TopoTag::new(3, TopoRole::Side(0));

        ledger.record_evolution(base_top, vec![split_a, split_b]);
        ledger.record_evolution(split_a, vec![final_a]);

        let resolved = ledger.resolve_descendants(base_top);
        assert_eq!(resolved, vec![final_a, split_b]);
    }
}
