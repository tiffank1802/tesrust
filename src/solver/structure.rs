//! Structural analysis: the equation–variable incidence graph.
//!
//! [`StructureGraph`] records which equations depend on which variables. This
//! is the basis for the Dulmage–Mendelsohn decomposition (block splitting)
//! and for detecting over/under-determination. For the Phase-1 slice the
//! graph is built from each component's [`Component::dependents`] lists.

use crate::components::Component;
use crate::connections::{ConnId, Connection};
use crate::units::Quantity;

/// A variable identified by a connection and a quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VarRef {
    /// Connection.
    pub conn: ConnId,
    /// Quantity on that connection.
    pub quantity: Quantity,
}

/// An equation identified by a component and an equation key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct EqRef {
    /// Component index.
    pub comp: usize,
    /// Equation key (stable identifier).
    pub key: crate::components::EquationKey,
}

/// The bipartite incidence graph between equations and variables.
#[derive(Debug, Clone, Default)]
pub struct StructureGraph {
    /// Ordered list of variables.
    pub variables: Vec<VarRef>,
    /// Ordered list of equations.
    pub equations: Vec<EqRef>,
    /// For each equation, the indices (into `variables`) it depends on.
    pub equation_dependents: Vec<Vec<usize>>,
    /// For each variable, the indices (into `equations`) that depend on it.
    pub variable_equations: Vec<Vec<usize>>,
}

impl StructureGraph {
    /// Build the incidence graph from a set of components and connections.
    ///
    /// Collects every component's equation keys and their dependents, assigns
    /// each `(conn, quantity)` a stable variable index, and records the
    /// equation→variable and variable→equation links.
    pub fn build(
        comps: &[&dyn Component],
        _conns: &[Connection],
    ) -> Self {
        let mut variables: Vec<VarRef> = Vec::new();
        let mut equations: Vec<EqRef> = Vec::new();
        let mut equation_dependents: Vec<Vec<usize>> = Vec::new();
        let mut variable_equations: Vec<Vec<usize>> = Vec::new();

        // Assign variable indices on demand.
        let mut var_index: std::collections::HashMap<VarRef, usize> =
            std::collections::HashMap::new();

        for (ci, comp) in comps.iter().enumerate() {
            for key in comp.equation_keys() {
                let eq = EqRef {
                    comp: ci,
                    key,
                };
                equations.push(eq);
                let eq_idx = equations.len() - 1;
                equation_dependents.push(Vec::new());

                for (conn, qty) in comp.dependents(&key) {
                    let vref = VarRef { conn, quantity: qty };
                    let vi = {
                        // Assign a variable index on first sight.
                        if let Some(&i) = var_index.get(&vref) {
                            i
                        } else {
                            let i = variables.len();
                            variables.push(vref);
                            variable_equations.push(Vec::new());
                            var_index.insert(vref, i);
                            i
                        }
                    };
                    equation_dependents[eq_idx].push(vi);
                    variable_equations[vi].push(eq_idx);
                }
            }
        }

        StructureGraph {
            variables,
            equations,
            equation_dependents,
            variable_equations,
        }
    }

    /// Number of equations.
    pub fn num_equations(&self) -> usize {
        self.equations.len()
    }

    /// Number of variables.
    pub fn num_variables(&self) -> usize {
        self.variables.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::{Component, CompId, Pump};
    use crate::connections::{ConnId, Connection, ConnectionBase};

    fn dummy_conn(id: usize, label: &str) -> Connection {
        Connection::new(ConnectionBase::new(
            ConnId(id),
            label,
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        ))
    }

    #[test]
    fn graph_builds_for_pump() {
        let mut pump = Pump::new(CompId(0), "pump");
        pump.base.inl.push(ConnId(0));
        pump.base.outl.push(ConnId(1));
        let conns = vec![dummy_conn(0, "inc"), dummy_conn(1, "outg")];
        let comp: &dyn Component = &pump;
        let g = StructureGraph::build(&[comp], &conns);
        assert!(g.num_equations() >= 4);
        assert!(g.num_variables() >= 4);
    }
}
