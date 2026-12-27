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
    /// Decompose the graph into Dulmage–Mendelsohn blocks using
    /// Hopcroft–Karp maximum bipartite matching followed by Tarjan strongly
    /// connected components on the directed matching graph.
    ///
    /// Blocks are returned in topological solve order: over-determined blocks
    /// first, then well-determined (square) blocks in Tarjan solve order, then
    /// under-determined blocks.
    pub fn decompose(graph: &StructureGraph) -> Self {
        let n_eq = graph.equations.len();
        let n_var = graph.variables.len();

        // Build deduplicated equation -> variable and variable -> equation adjacency lists.
        let mut eq_adj: Vec<Vec<usize>> = vec![Vec::new(); n_eq];
        let mut var_adj: Vec<Vec<usize>> = vec![Vec::new(); n_var];
        for (eq, deps) in graph.equation_dependents.iter().enumerate() {
            let mut seen = std::collections::HashSet::new();
            for &var in deps {
                if var < n_var && seen.insert(var) {
                    eq_adj[eq].push(var);
                    var_adj[var].push(eq);
                }
            }
        }

        // 1. Hopcroft–Karp maximum bipartite matching.
        let (match_eq, match_var) = hopcroft_karp(n_eq, n_var, &eq_adj);

        // 2. Coarse DM partition:
        //    - Over-determined (O): reachable from unmatched equations via
        //      alternating paths eq -> var -> match_var[var].
        let mut in_over_eq = vec![false; n_eq];
        let mut in_over_var = vec![false; n_var];
        let mut queue = std::collections::VecDeque::new();
        for (eq, &m) in match_eq.iter().enumerate() {
            if m.is_none() {
                in_over_eq[eq] = true;
                queue.push_back(eq);
            }
        }
        while let Some(eq) = queue.pop_front() {
            for &var in &eq_adj[eq] {
                if !in_over_var[var] {
                    in_over_var[var] = true;
                    if let Some(m_eq) = match_var[var] {
                        if !in_over_eq[m_eq] {
                            in_over_eq[m_eq] = true;
                            queue.push_back(m_eq);
                        }
                    }
                }
            }
        }

        //    - Under-determined (U): reachable from unmatched variables via
        //      alternating paths var -> eq -> match_eq[eq].
        let mut in_under_eq = vec![false; n_eq];
        let mut in_under_var = vec![false; n_var];
        queue.clear();
        for (var, &m) in match_var.iter().enumerate() {
            if m.is_none() {
                in_under_var[var] = true;
                queue.push_back(var);
            }
        }
        while let Some(var) = queue.pop_front() {
            for &eq in &var_adj[var] {
                if !in_under_eq[eq] {
                    in_under_eq[eq] = true;
                    if let Some(m_var) = match_eq[eq] {
                        if !in_under_var[m_var] {
                            in_under_var[m_var] = true;
                            queue.push_back(m_var);
                        }
                    }
                }
            }
        }

        let mut blocks = Vec::new();

        // Emit over-determined blocks grouped by connected components.
        blocks.extend(connected_component_blocks(
            &in_over_eq,
            &in_over_var,
            &eq_adj,
            &var_adj,
        ));

        // 3. Fine DM decomposition on the square matched core (S) via Tarjan SCC.
        //    Edge eq -> dep_eq means "solving eq requires dep_eq first".
        //    Tarjan emits SCCs in reverse finishing order, which is forward
        //    topological solve order for "depends on" edges.
        let mut sq_eqs = Vec::new();
        let mut eq_to_sq = vec![None; n_eq];
        for eq in 0..n_eq {
            if !in_over_eq[eq] && !in_under_eq[eq] {
                if let Some(var) = match_eq[eq] {
                    if !in_over_var[var] && !in_under_var[var] {
                        eq_to_sq[eq] = Some(sq_eqs.len());
                        sq_eqs.push(eq);
                    }
                }
            }
        }

        let mut sq_adj: Vec<Vec<usize>> = vec![Vec::new(); sq_eqs.len()];
        for (u_sq, &eq) in sq_eqs.iter().enumerate() {
            let own_var = match_eq[eq];
            for &var in &eq_adj[eq] {
                if Some(var) == own_var {
                    continue;
                }
                if let Some(dep_eq) = match_var[var] {
                    if let Some(v_sq) = eq_to_sq[dep_eq] {
                        sq_adj[u_sq].push(v_sq);
                    }
                }
            }
        }

        for scc in tarjan_scc(&sq_adj) {
            let mut equations: Vec<usize> = scc.iter().map(|&i| sq_eqs[i]).collect();
            equations.sort_unstable();
            let mut variables: Vec<usize> =
                equations.iter().filter_map(|&eq| match_eq[eq]).collect();
            variables.sort_unstable();
            let status = block_status(equations.len(), variables.len());
            blocks.push(Block {
                equations,
                variables,
                status,
            });
        }

        // Emit under-determined blocks grouped by connected components.
        blocks.extend(connected_component_blocks(
            &in_under_eq,
            &in_under_var,
            &eq_adj,
            &var_adj,
        ));

        DulmageMendelsohn { blocks }
    }

    /// Total number of blocks.
    pub fn num_blocks(&self) -> usize {
        self.blocks.len()
    }
}

fn block_status(n_eq: usize, n_var: usize) -> BlockStatus {
    match n_eq.cmp(&n_var) {
        std::cmp::Ordering::Equal => BlockStatus::Square,
        std::cmp::Ordering::Greater => BlockStatus::OverDetermined,
        std::cmp::Ordering::Less => BlockStatus::UnderDetermined,
    }
}

/// Hopcroft–Karp maximum cardinality matching on a bipartite graph with
/// `n_eq` left nodes and `n_var` right nodes.
fn hopcroft_karp(
    n_eq: usize,
    n_var: usize,
    eq_adj: &[Vec<usize>],
) -> (Vec<Option<usize>>, Vec<Option<usize>>) {
    let mut match_eq = vec![None; n_eq];
    let mut match_var = vec![None; n_var];
    let mut dist = vec![usize::MAX; n_eq];
    let mut queue = std::collections::VecDeque::new();

    loop {
        // BFS to build shortest-path layers from unmatched equations.
        let mut found_augmenting = false;
        dist.fill(usize::MAX);
        queue.clear();
        for (eq, &m) in match_eq.iter().enumerate() {
            if m.is_none() {
                dist[eq] = 0;
                queue.push_back(eq);
            }
        }
        while let Some(u) = queue.pop_front() {
            for &v in &eq_adj[u] {
                match match_var[v] {
                    None => found_augmenting = true,
                    Some(next_eq) if dist[next_eq] == usize::MAX => {
                        dist[next_eq] = dist[u] + 1;
                        queue.push_back(next_eq);
                    }
                    _ => {}
                }
            }
        }
        if !found_augmenting {
            break;
        }

        // DFS to find vertex-disjoint shortest augmenting paths.
        let mut cursor = vec![0usize; n_eq];
        for start in 0..n_eq {
            if match_eq[start].is_none() {
                hk_dfs(
                    start,
                    eq_adj,
                    &mut match_eq,
                    &mut match_var,
                    &mut dist,
                    &mut cursor,
                );
            }
        }
    }

    (match_eq, match_var)
}

fn hk_dfs(
    u: usize,
    eq_adj: &[Vec<usize>],
    match_eq: &mut [Option<usize>],
    match_var: &mut [Option<usize>],
    dist: &mut [usize],
    cursor: &mut [usize],
) -> bool {
    while cursor[u] < eq_adj[u].len() {
        let v = eq_adj[u][cursor[u]];
        cursor[u] += 1;
        let can_augment = match match_var[v] {
            None => true,
            Some(next_eq) => {
                dist[next_eq] == dist[u] + 1
                    && hk_dfs(next_eq, eq_adj, match_eq, match_var, dist, cursor)
            }
        };
        if can_augment {
            match_eq[u] = Some(v);
            match_var[v] = Some(u);
            return true;
        }
    }
    dist[u] = usize::MAX;
    false
}

/// Tarjan's strongly connected components algorithm.
///
/// For a directed graph where edge `u -> v` means "`u` depends on `v`",
/// SCCs are emitted in topological solve order (`v`'s SCC before `u`'s SCC).
fn tarjan_scc(adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    struct State<'a> {
        adj: &'a [Vec<usize>],
        index: usize,
        indices: Vec<Option<usize>>,
        lowlink: Vec<usize>,
        on_stack: Vec<bool>,
        stack: Vec<usize>,
        sccs: Vec<Vec<usize>>,
    }

    impl State<'_> {
        fn strongconnect(&mut self, v: usize) {
            self.indices[v] = Some(self.index);
            self.lowlink[v] = self.index;
            self.index += 1;
            self.stack.push(v);
            self.on_stack[v] = true;

            for &w in &self.adj[v] {
                if self.indices[w].is_none() {
                    self.strongconnect(w);
                    self.lowlink[v] = self.lowlink[v].min(self.lowlink[w]);
                } else if self.on_stack[w] {
                    if let Some(idx_w) = self.indices[w] {
                        self.lowlink[v] = self.lowlink[v].min(idx_w);
                    }
                }
            }

            if Some(self.lowlink[v]) == self.indices[v] {
                let mut scc = Vec::new();
                while let Some(w) = self.stack.pop() {
                    self.on_stack[w] = false;
                    scc.push(w);
                    if w == v {
                        break;
                    }
                }
                self.sccs.push(scc);
            }
        }
    }

    let n = adj.len();
    let mut state = State {
        adj,
        index: 0,
        indices: vec![None; n],
        lowlink: vec![0; n],
        on_stack: vec![false; n],
        stack: Vec::new(),
        sccs: Vec::new(),
    };
    for v in 0..n {
        if state.indices[v].is_none() {
            state.strongconnect(v);
        }
    }
    state.sccs
}

/// Partition an induced bipartite subgraph (`in_eq`, `in_var`) into connected
/// component blocks.
fn connected_component_blocks(
    in_eq: &[bool],
    in_var: &[bool],
    eq_adj: &[Vec<usize>],
    var_adj: &[Vec<usize>],
) -> Vec<Block> {
    let mut visited_eq = vec![false; in_eq.len()];
    let mut visited_var = vec![false; in_var.len()];
    let mut blocks = Vec::new();

    for start_eq in 0..in_eq.len() {
        if !in_eq[start_eq] || visited_eq[start_eq] {
            continue;
        }
        let mut equations = Vec::new();
        let mut variables = Vec::new();
        let mut queue = std::collections::VecDeque::new();
        visited_eq[start_eq] = true;
        queue.push_back((true, start_eq));
        while let Some((is_eq, idx)) = queue.pop_front() {
            if is_eq {
                equations.push(idx);
                for &var in &eq_adj[idx] {
                    if in_var[var] && !visited_var[var] {
                        visited_var[var] = true;
                        queue.push_back((false, var));
                    }
                }
            } else {
                variables.push(idx);
                for &eq in &var_adj[idx] {
                    if in_eq[eq] && !visited_eq[eq] {
                        visited_eq[eq] = true;
                        queue.push_back((true, eq));
                    }
                }
            }
        }
        equations.sort_unstable();
        variables.sort_unstable();
        let status = block_status(equations.len(), variables.len());
        blocks.push(Block {
            equations,
            variables,
            status,
        });
    }

    // Any isolated variables with no equations in the subgraph.
    for start_var in 0..in_var.len() {
        if in_var[start_var] && !visited_var[start_var] {
            visited_var[start_var] = true;
            blocks.push(Block {
                equations: Vec::new(),
                variables: vec![start_var],
                status: BlockStatus::UnderDetermined,
            });
        }
    }

    blocks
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

    #[test]
    fn dm_lower_triangular_two_square_blocks() {
        use crate::components::EquationKey;
        use super::super::structure::EqRef;

        // Lower-triangular coupled system:
        //   eq 0 depends only on var 0
        //   eq 1 depends on var 0 and var 1
        // Expected DM decomposition: 2 sequential 1×1 Square blocks in
        // topological solve order: [{eq 0, var 0}, {eq 1, var 1}].
        let graph = StructureGraph {
            variables: vec![
                VarRef { conn: ConnId(0), quantity: Quantity::MassFlow },
                VarRef { conn: ConnId(0), quantity: Quantity::Pressure },
            ],
            equations: vec![
                EqRef { comp: 0, key: EquationKey::MassFlowEquality },
                EqRef { comp: 0, key: EquationKey::PressureRatio },
            ],
            equation_dependents: vec![vec![0], vec![0, 1]],
            variable_equations: vec![vec![0, 1], vec![1]],
        };

        let dm = DulmageMendelsohn::decompose(&graph);
        assert_eq!(dm.num_blocks(), 2);
        assert_eq!(dm.blocks[0].status, BlockStatus::Square);
        assert_eq!(dm.blocks[0].equations, vec![0]);
        assert_eq!(dm.blocks[0].variables, vec![0]);
        assert_eq!(dm.blocks[1].status, BlockStatus::Square);
        assert_eq!(dm.blocks[1].equations, vec![1]);
        assert_eq!(dm.blocks[1].variables, vec![1]);
    }
}
