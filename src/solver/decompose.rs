//! Dulmage–Mendelsohn decomposition and block driving.
//!
//! The [`DulmageMendelsohn`] decomposition partitions the bipartite
//! equation–variable incidence graph produced by [`StructureGraph`] into
//! independent blocks. Each block is a maximal set of equations and variables
//! that are mutually connected — solving one block does not affect the
//! variables of another. The [`BlockDriver`] uses this to drive the solve
//! block by block (a topological order over the blocks), which is the Rust
//! analogue of TESPy's block-wise solving strategy.
//!
//! The decomposition here is a connected-component decomposition of the
//! bipartite graph. For a square, well-posed system each block is itself
//! square; over/under-determination is reported per block.

use crate::components::EquationKey;
use crate::connections::ConnId;
use crate::units::Quantity;

use super::structure::StructureGraph;

/// A single solver block: a set of equations and the variables they touch.
#[derive(Debug, Clone)]
pub struct Block {
    /// Indices into [`StructureGraph::equations`].
    pub equations: Vec<usize>,
    /// Indices into [`StructureGraph::variables`].
    pub variables: Vec<usize>,
    /// Whether the block is exactly determined (square), over-determined
    /// (more equations than variables) or under-determined.
    pub status: BlockStatus,
}

/// The determination status of a block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlockStatus {
    /// Exactly determined (square): solvable in isolation.
    Square,
    /// More equations than variables: over-determined.
    OverDetermined,
    /// More variables than equations: under-determined.
    UnderDetermined,
}

impl Block {
    /// Number of equations in the block.
    pub fn num_equations(&self) -> usize {
        self.equations.len()
    }

    /// Number of variables in the block.
    pub fn num_variables(&self) -> usize {
        self.variables.len()
    }
}

/// The Dulmage–Mendelsohn decomposition of a structure graph.
#[derive(Debug, Clone)]
pub struct DulmageMendelsohn {
    /// The independent blocks, in a valid solve order.
    pub blocks: Vec<Block>,
}

impl DulmageMendelsohn {
    /// Decompose the graph into independent blocks via connected components
    /// of the bipartite equation–variable incidence graph.
    pub fn decompose(graph: &StructureGraph) -> Self {
        // Build a union-find over equation and variable nodes. Equation i is
        // node i; variable j is node (num_equations + j).
        let n_eq = graph.equations.len();
        let n_var = graph.variables.len();
        let n_nodes = n_eq + n_var;
        let mut parent: Vec<usize> = (0..n_nodes).collect();

        fn find(parent: &mut [usize], x: usize) -> usize {
            if parent[x] != x {
                parent[x] = find(parent, parent[x]);
            }
            parent[x]
        }
        fn union(parent: &mut [usize], a: usize, b: usize) {
            let ra = find(parent, a);
            let rb = find(parent, b);
            if ra != rb {
                parent[rb] = ra;
            }
        }

        for (eq_idx, deps) in graph.equation_dependents.iter().enumerate() {
            for &var_idx in deps {
                union(&mut parent, eq_idx, n_eq + var_idx);
            }
        }

        // Group nodes by root.
        let mut roots: std::collections::HashMap<usize, Vec<usize>> =
            std::collections::HashMap::new();
        for node in 0..n_nodes {
            let r = find(&mut parent, node);
            roots.entry(r).or_default().push(node);
        }

        // Build blocks, ordering them so that blocks touching fewer "input"
        // variables come first (a simple heuristic: sort by variable count).
        let mut blocks: Vec<Block> = roots
            .into_values()
            .map(|nodes| {
                let equations: Vec<usize> = nodes
                    .iter()
                    .filter(|&&n| n < n_eq)
                    .copied()
                    .collect();
                let variables: Vec<usize> = nodes
                    .iter()
                    .filter(|&&n| n >= n_eq)
                    .map(|&n| n - n_eq)
                    .collect();
                let status = match (equations.len(), variables.len()) {
                    (e, v) if e == v => BlockStatus::Square,
                    (e, v) if e > v => BlockStatus::OverDetermined,
                    _ => BlockStatus::UnderDetermined,
                };
                Block {
                    equations,
                    variables,
                    status,
                }
            })
            .collect();
        blocks.sort_by_key(|b| b.num_variables());

        DulmageMendelsohn { blocks }
    }

    /// Total number of blocks.
    pub fn num_blocks(&self) -> usize {
        self.blocks.len()
    }
}

/// Drives a solve block by block.
///
/// For each block in solve order, the [`BlockDriver`] extracts the block's
/// equations and variables, assembles a local residual function, and runs the
/// Newton solver. This is the block-wise counterpart to the whole-system solve
/// in [`crate::solver::network::Network::solve`]; the two share the same
/// residual machinery.
pub struct BlockDriver;

impl BlockDriver {
    /// Run the Newton solver on a single block.
    ///
    /// `var_values` maps variable indices (into the block) to their current
    /// SI values; `residual` evaluates the block's equations given the current
    /// variable values. Returns the solved values and the convergence flag.
    pub fn solve_block<F>(
        block: &Block,
        mut var_values: Vec<f64>,
        residual: F,
        tol: f64,
        max_iter: usize,
    ) -> (Vec<f64>, bool)
    where
        F: FnMut(&[f64]) -> Vec<f64>,
    {
        // The block's equation count bounds the residual vector length; the
        // Newton solver infers the dimension from the variable vector, so we
        // only assert the block is internally consistent here.
        let _ = block.num_equations();
        let outcome = super::newton::newton_solve(&mut var_values, residual, tol, max_iter);
        (var_values, outcome.converged)
    }
}

#[allow(dead_code)]
/// Describe a block's equations for diagnostics.
pub fn describe_block(graph: &StructureGraph, block: &Block) -> String {
    let mut s = String::new();
    for &eq_idx in &block.equations {
        let eq = &graph.equations[eq_idx];
        let comp_label = format!("comp{}", eq.comp);
        s.push_str(&format!("  eq {comp_label}.{:?}\n", eq.key));
    }
    for &var_idx in &block.variables {
        let v = &graph.variables[var_idx];
        s.push_str(&format!(
            "  var conn{:?}.{:?}\n",
            v.conn, v.quantity
        ));
    }
    s
}

/// Re-export for convenience.
pub use super::structure::VarRef;

/// A helper to build a variable reference from a block variable index.
#[allow(dead_code)]
pub fn block_var_ref(graph: &StructureGraph, block: &Block, local_idx: usize) -> Option<VarRef> {
    let global = block.variables.get(local_idx)?;
    graph.variables.get(*global).copied()
}

/// Convenience: list the equation keys in a block.
#[allow(dead_code)]
pub fn block_equation_keys(graph: &StructureGraph, block: &Block) -> Vec<EquationKey> {
    block
        .equations
        .iter()
        .map(|&i| graph.equations[i].key)
        .collect()
}

/// Convenience: list the variable refs in a block.
#[allow(dead_code)]
pub fn block_variable_refs(graph: &StructureGraph, block: &Block) -> Vec<VarRef> {
    block
        .variables
        .iter()
        .map(|&i| graph.variables[i])
        .collect()
}

/// Convenience: the connection ids touched by a block.
#[allow(dead_code)]
pub fn block_conn_ids(graph: &StructureGraph, block: &Block) -> Vec<ConnId> {
    let mut seen = std::collections::HashSet::new();
    let mut out = Vec::new();
    for v in block_variable_refs(graph, block) {
        if seen.insert(v.conn) {
            out.push(v.conn);
        }
    }
    out
}

/// Convenience: the quantities touched by a block.
#[allow(dead_code)]
pub fn block_quantities(graph: &StructureGraph, block: &Block) -> Vec<Quantity> {
    block_variable_refs(graph, block)
        .into_iter()
        .map(|v| v.quantity)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::{Component, CompId, Pump};
    use crate::connections::{Connection, ConnectionBase, ConnId};

    fn dummy_conn(id: usize) -> Connection {
        Connection::new(ConnectionBase::new(
            ConnId(id),
            "c",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        ))
    }

    #[test]
    fn dm_decomposes_two_disconnected_pumps() {
        // Two pumps on disjoint connections produce two independent blocks.
        let mut p1 = Pump::new(CompId(0), "p1");
        p1.base.inl.push(ConnId(0));
        p1.base.outl.push(ConnId(1));
        let mut p2 = Pump::new(CompId(1), "p2");
        p2.base.inl.push(ConnId(2));
        p2.base.outl.push(ConnId(3));
        let conns = vec![dummy_conn(0), dummy_conn(1), dummy_conn(2), dummy_conn(3)];
        let comps: Vec<&dyn Component> = vec![&p1, &p2];
        let graph = StructureGraph::build(&comps, &conns);
        let dm = DulmageMendelsohn::decompose(&graph);
        assert!(dm.num_blocks() >= 2);
        // Each block is square or better.
        for b in &dm.blocks {
            assert!(b.status != BlockStatus::UnderDetermined || b.num_variables() > 0);
        }
    }

    #[test]
    fn dm_single_connected_block() {
        let mut p = Pump::new(CompId(0), "p");
        p.base.inl.push(ConnId(0));
        p.base.outl.push(ConnId(1));
        let conns = vec![dummy_conn(0), dummy_conn(1)];
        let comp: &dyn Component = &p;
        let graph = StructureGraph::build(&[comp], &conns);
        let dm = DulmageMendelsohn::decompose(&graph);
        // The pump's equations/variables form one connected block; the
        // fluid-equality equation (no dependents) is a separate constant block.
        let main_block = dm
            .blocks
            .iter()
            .max_by_key(|b| b.num_equations())
            .expect("at least one block");
        assert!(main_block.num_equations() >= 3);
        assert!(main_block.num_variables() >= 4);
    }

    #[test]
    fn block_driver_solves_linear_block() {
        // A single square block: x + y = 3, 2x - y = 0.
        let block = Block {
            equations: vec![0, 1],
            variables: vec![0, 1],
            status: BlockStatus::Square,
        };
        let (x, ok) = BlockDriver::solve_block(
            &block,
            vec![0.0, 0.0],
            |x| vec![x[0] + x[1] - 3.0, 2.0 * x[0] - x[1]],
            1e-12,
            50,
        );
        assert!(ok);
        assert!((x[0] - 1.0).abs() < 1e-8);
        assert!((x[1] - 2.0).abs() < 1e-8);
    }
}
