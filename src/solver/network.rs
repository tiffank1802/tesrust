//! The [`Network`]: owns connections and components and drives the solve.
//!
//! The network stores connections and components in `Vec`s, referenced by
//! [`ConnId`]/[`CompId`] handles (DIRECTIVES.md §2). The solve pipeline:
//!
//! 1. Build the [`StructureGraph`] from the components' equations.
//! 2. Presolve: apply connection specifications, propagate fluid composition,
//!    anchor enthalpies from temperature specs.
//! 3. Assemble the free-variable vector and residual function.
//! 4. Run the Newton solver.
//!
//! For the Phase-1 vertical slice this is implemented for the
//! `Source → Pump → Sink` structure; the block decomposition and three-level
//! starting are scaffolded for extension.

use crate::components::{Component, CompId};
use crate::connections::{ConnId, Connection, Spec};
use crate::error::Result;
use crate::fluid::{FluidBackend, MockFluidBackend};
use crate::units::Quantity;

use super::decompose::{BlockDriver, BlockStatus, DulmageMendelsohn};
use super::newton::newton_solve;
use super::structure::StructureGraph;
use super::Status;

/// Snapshot of a converged `"design"` solve, reused to seed `"offdesign"` runs.
#[derive(Debug, Clone)]
pub struct DesignState {
    /// Connection `(m, p, h)` values indexed by `ConnId`.
    pub connections: Vec<(f64, f64, f64)>,
    /// Free component variable values.
    pub comp_vars: Vec<(CompId, crate::components::CompVar, f64)>,
}

/// The kind of a component port a connection is attached to.
#[derive(Debug, Clone, Copy)]
enum PortKind {
    Inlet,
    Outlet,
}

/// A free solver variable: either a connection quantity or a component
/// variable (power `P`, heat `Q`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FreeVar {
    Conn(ConnId, Quantity),
    Comp(CompId, crate::components::CompVar),
}

/// A network of connections and components.
pub struct Network {
    /// Ordered fluid connection list.
    pub connections: Vec<Connection>,
    /// Ordered power connection list (`PowerConnection`).
    pub power_connections: Vec<crate::connections::PowerConnection>,
    /// Ordered heat connection list (`HeatConnection`).
    pub heat_connections: Vec<crate::connections::HeatConnection>,
    /// Ordered humid-air connection list (`HAConnection`).
    pub ha_connections: Vec<crate::connections::HAConnection>,
    /// Ordered component list (trait objects).
    pub components: Vec<Box<dyn Component>>,
    /// Fluid backend used for property lookups.
    pub backend: Box<dyn FluidBackend>,
    /// Solve status (last solve).
    pub status: Status,
    /// Reference specifications: `(target connection, Ref)`.
    pub refs: Vec<(ConnId, crate::connections::Ref)>,
    /// Component variables that are solver-determined (not user-fixed),
    /// remembered across repeated `solve()` calls so re-solving stays square.
    free_comp_vars: Vec<(CompId, crate::components::CompVar)>,
    /// Saved design-point state used to seed `solve("offdesign")`.
    design_state: Option<DesignState>,
    /// Next connection index to assign.
    next_conn: usize,
    /// Next component index to assign.
    next_comp: usize,
}

impl Network {
    /// Create an empty network with the default mock backend.
    pub fn new() -> Self {
        Network {
            connections: Vec::new(),
            power_connections: Vec::new(),
            heat_connections: Vec::new(),
            ha_connections: Vec::new(),
            components: Vec::new(),
            backend: Box::new(MockFluidBackend::new()),
            status: Status::SetupError,
            refs: Vec::new(),
            free_comp_vars: Vec::new(),
            design_state: None,
            next_conn: 0,
            next_comp: 0,
        }
    }

    /// Create a network with a specific backend.
    pub fn with_backend(backend: Box<dyn FluidBackend>) -> Self {
        let mut nw = Network::new();
        nw.backend = backend;
        nw
    }

    /// Add a fluid connection, returning its [`ConnId`].
    pub fn add_connection(&mut self, conn: Connection) -> ConnId {
        let id = ConnId(self.next_conn);
        self.next_conn += 1;
        let mut conn = conn;
        conn.base_mut().id = id;
        self.connections.push(conn);
        id
    }

    /// Add a [`PowerConnection`] to the network, returning its index.
    pub fn add_power_connection(&mut self, conn: crate::connections::PowerConnection) -> usize {
        let idx = self.power_connections.len();
        self.power_connections.push(conn);
        idx
    }

    /// Add a [`HeatConnection`] to the network, returning its index.
    pub fn add_heat_connection(&mut self, conn: crate::connections::HeatConnection) -> usize {
        let idx = self.heat_connections.len();
        self.heat_connections.push(conn);
        idx
    }

    /// Add a [`HAConnection`] (humid air) to the network, returning its index.
    pub fn add_ha_connection(&mut self, conn: crate::connections::HAConnection) -> usize {
        let idx = self.ha_connections.len();
        self.ha_connections.push(conn);
        idx
    }

    /// Add a component, returning its [`CompId`].
    pub fn add_component<C: Component + 'static>(&mut self, comp: C) -> CompId {
        let id = CompId(self.next_comp);
        self.next_comp += 1;
        let mut comp = comp;
        comp.base_mut().id = id;
        self.components.push(Box::new(comp));
        id
    }

    /// Add an already-boxed component (used by the IO importer), returning its
    /// [`CompId`].
    pub fn add_boxed_component(&mut self, comp: Box<dyn Component>) -> CompId {
        let id = CompId(self.next_comp);
        self.next_comp += 1;
        let mut comp = comp;
        comp.base_mut().id = id;
        self.components.push(comp);
        id
    }

    /// Add a reference specification: when the referenced connection's mass
    /// flow is known, it is written into `target` as
    /// `ref_value * factor + delta`.
    pub fn add_ref(&mut self, target: ConnId, ref_spec: crate::connections::Ref) {
        self.refs.push((target, ref_spec));
    }

    /// Get a connection by id.
    pub fn connection(&self, id: ConnId) -> &Connection {
        &self.connections[id.0]
    }

    /// Mutable access to a connection.
    pub fn connection_mut(&mut self, id: ConnId) -> &mut Connection {
        &mut self.connections[id.0]
    }

    /// Resolve topology: link components to their port connections.
    ///
    /// Called before solving. For the Phase-1 slice this wires the `inl`/`outl`
    /// port lists from the connections' source/target records.
    pub fn check_topology(&mut self) -> Result<()> {
        // Clear port lists first so repeated calls to `solve()` do not
        // duplicate connection handles.
        for comp in self.components.iter_mut() {
            let base = comp.base_mut();
            base.inl.clear();
            base.outl.clear();
            base.power_inl.clear();
            base.power_outl.clear();
            base.heat_inl.clear();
            base.heat_outl.clear();
        }
        // Collect (comp, port, conn) triples first, then wire the ports
        // without holding an immutable borrow across a mutable borrow.
        let links: Vec<(CompId, String, ConnId, PortKind)> = self
            .connections
            .iter()
            .map(|conn| {
                let (src_comp, src_port) = conn.base().source.clone();
                (src_comp, src_port, conn.base().id, PortKind::Outlet)
            })
            .chain(self.connections.iter().map(|conn| {
                let (tgt_comp, tgt_port) = conn.base().target.clone();
                (tgt_comp, tgt_port, conn.base().id, PortKind::Inlet)
            }))
            .collect();
        for (comp, port, conn, kind) in links {
            self.link_port(comp, &port, conn, kind);
        }
        // Wire power and heat connections onto component power/heat port lists.
        for pc in &self.power_connections {
            let src_comp = pc.base.source.0;
            let tgt_comp = pc.base.target.0;
            if let Some(c) = self.components.get_mut(src_comp.0) {
                c.base_mut().power_outl.push(pc.base.id);
            }
            if let Some(c) = self.components.get_mut(tgt_comp.0) {
                c.base_mut().power_inl.push(pc.base.id);
            }
        }
        for hc in &self.heat_connections {
            let src_comp = hc.base.source.0;
            let tgt_comp = hc.base.target.0;
            if let Some(c) = self.components.get_mut(src_comp.0) {
                c.base_mut().heat_outl.push(hc.base.id);
            }
            if let Some(c) = self.components.get_mut(tgt_comp.0) {
                c.base_mut().heat_inl.push(hc.base.id);
            }
        }
        Ok(())
    }

    fn link_port(&mut self, comp: CompId, port: &str, conn: ConnId, kind: PortKind) {
        if let Some(comp) = self.components.get_mut(comp.0) {
            let base = comp.base_mut();
            match kind {
                PortKind::Outlet => {
                    if port.starts_with("power_out") {
                        base.power_outl.push(conn);
                    } else if port.starts_with("heat_out") {
                        base.heat_outl.push(conn);
                    } else if port.starts_with("out") {
                        base.outl.push(conn);
                    }
                }
                PortKind::Inlet => {
                    if port.starts_with("power_in") {
                        base.power_inl.push(conn);
                    } else if port.starts_with("heat_in") {
                        base.heat_inl.push(conn);
                    } else if port.starts_with("in") {
                        base.inl.push(conn);
                    }
                }
            }
        }
    }

    /// Apply a connection specification and store the SI value.
    pub fn set_spec(&mut self, conn: ConnId, spec: Spec) -> Result<()> {
        let c = self.connection_mut(conn);
        c.base_mut().spec = spec;
        Ok(())
    }

    /// Save the current converged network state as the design-point reference
    /// for subsequent `solve("offdesign")` calls.
    pub fn save_design_state(&mut self) {
        let connections = self
            .connections
            .iter()
            .map(|c| {
                let b = c.base();
                (b.m, b.p, b.h)
            })
            .collect();
        let comp_vars = self
            .free_comp_vars
            .iter()
            .map(|&(cid, var)| (cid, var, self.components[cid.0].comp_var_value(var)))
            .collect();
        self.design_state = Some(DesignState {
            connections,
            comp_vars,
        });
    }

    /// Return a concise Dulmage–Mendelsohn structural report for the network.
    pub fn structural_report(&mut self) -> Result<String> {
        self.check_topology()?;
        let comp_refs: Vec<&dyn Component> = self.components.iter().map(|c| c.as_ref()).collect();
        let graph = StructureGraph::build(&comp_refs, &self.connections);
        let dm = DulmageMendelsohn::decompose(&graph);
        let mut out = format!(
            "Structure: {} equations, {} variables, {} DM blocks\n",
            graph.num_equations(),
            graph.variables.len(),
            dm.num_blocks()
        );
        for (i, b) in dm.blocks.iter().enumerate() {
            out.push_str(&format!(
                "  block {i}: {} eq, {} var ({:?})\n",
                b.num_equations(),
                b.num_variables(),
                b.status
            ));
        }
        Ok(out)
    }

    /// Solve the network (`"design"` or `"offdesign"`).
    ///
    /// Pipeline:
    /// 1. Wire topology & build the [`StructureGraph`].
    /// 2. Seed unfixed variables from `design_state` when `mode == "offdesign"`.
    /// 3. Presolve (fixed-point propagation of `m`, `p`, `h`, specs, `Ref`).
    /// 4. Check determination (`UnderDetermined` / `OverDetermined`).
    /// 5. Attempt block-wise Dulmage–Mendelsohn solve via [`BlockDriver`] when
    ///    the reduced system splits into multiple square blocks; otherwise run
    ///    scaled Newton with Levenberg–Marquardt rescue.
    /// 6. Post-process derived properties (`calc_results`) and save design state.
    pub fn solve(&mut self, mode: &str) -> Result<Status> {
        self.check_topology()?;

        // Seed offdesign runs from the saved design state where not specified.
        if mode == "offdesign" {
            if let Some(ds) = self.design_state.clone() {
                for (i, &(m, p, h)) in ds.connections.iter().enumerate() {
                    if let Some(conn) = self.connections.get_mut(i) {
                        let b = conn.base_mut();
                        if !b.spec.m && m.is_finite() {
                            b.m = m;
                        }
                        if !b.spec.p && p.is_finite() {
                            b.p = p;
                        }
                        if !(b.spec.h || b.spec.t) && h.is_finite() {
                            b.h = h;
                        }
                    }
                }
                for (cid, var, val) in ds.comp_vars {
                    if val.is_finite() {
                        if let Some(comp) = self.components.get_mut(cid.0) {
                            comp.set_comp_var(var, val);
                        }
                    }
                }
            }
        }

        // Build the structure graph to know the equations and connection vars.
        let comp_refs: Vec<&dyn Component> = self.components.iter().map(|c| c.as_ref()).collect();
        let graph = StructureGraph::build(&comp_refs, &self.connections);

        // ---- Presolve -------------------------------------------------------
        self.presolve()?;

        // ---- Free variable set ---------------------------------------------
        // Connection variables that are free (not fixed by a spec).
        let mut free_vars: Vec<FreeVar> = Vec::new();
        for v in &graph.variables {
            let conn = self.connection(v.conn);
            let fixed = match v.quantity {
                Quantity::MassFlow => conn.base().spec.m,
                Quantity::Pressure => conn.base().spec.p,
                Quantity::PressureDifference => false,
                Quantity::Enthalpy => conn.base().spec.h || conn.base().spec.t,
                _ => false,
            };
            if !fixed {
                free_vars.push(FreeVar::Conn(v.conn, v.quantity));
            }
        }
        // Component variables: free if not given a value by the user
        // (or already known to be solver-determined from a prior solve).
        for (ci, comp) in self.components.iter().enumerate() {
            for var in comp.comp_vars() {
                let val = comp.comp_var_value(var);
                let is_free = val.is_nan()
                    || self.free_comp_vars.contains(&(CompId(ci), var));
                if is_free {
                    if !self.free_comp_vars.contains(&(CompId(ci), var)) {
                        self.free_comp_vars.push((CompId(ci), var));
                    }
                    free_vars.push(FreeVar::Comp(CompId(ci), var));
                }
            }
        }

        // ---- Three-tier starting values -------------------------------------
        let mut x0: Vec<f64> = free_vars
            .iter()
            .map(|v| match v {
                FreeVar::Conn(c, qty) => {
                    let c = self.connection(*c);
                    match qty {
                        Quantity::MassFlow => c.base().m,
                        Quantity::Pressure => c.base().p,
                        Quantity::Enthalpy => c.base().h,
                        _ => 1.0,
                    }
                }
                FreeVar::Comp(ci, var) => self.components[ci.0].comp_var_value(*var),
            })
            .collect();
        // Tier 2/3: replace any remaining NaN with sensible defaults.
        for (i, v) in free_vars.iter().enumerate() {
            if x0[i].is_nan() {
                x0[i] = match v {
                    FreeVar::Conn(_, Quantity::MassFlow) => 1.0,
                    FreeVar::Conn(_, Quantity::Pressure) => 1e5,
                    FreeVar::Conn(_, Quantity::Enthalpy) => 300e3,
                    FreeVar::Comp(_, crate::components::CompVar::Power) => 0.0,
                    FreeVar::Comp(_, crate::components::CompVar::Heat) => 0.0,
                    _ => 1.0,
                };
            }
        }

        // ---- Residual function ----------------------------------------------
        // Precompute which equations have any dependents; constant equations
        // (no dependents, e.g. a fluid equality with a fixed composition) have
        // a zero Jacobian row and are dropped from the residual vector so the
        // system stays square and non-singular.
        let active_eqs: Vec<bool> = {
            let comp_refs: Vec<&dyn Component> =
                self.components.iter().map(|c| c.as_ref()).collect();
            graph
                .equations
                .iter()
                .map(|eq| !comp_refs[eq.comp].dependents(&eq.key).is_empty())
                .collect()
        };
        let n_eq = active_eqs.iter().filter(|&&a| a).count();
        let n_var = free_vars.len();
        if n_eq < n_var {
            self.status = Status::UnderDetermined;
            return Ok(self.status);
        }
        if n_eq > n_var {
            self.status = Status::OverDetermined;
            return Ok(self.status);
        }

        // Attempt block-wise Dulmage–Mendelsohn solve when the reduced
        // incidence graph splits into multiple independent square blocks.
        let active_eq_indices: Vec<usize> = active_eqs
            .iter()
            .enumerate()
            .filter_map(|(idx, &a)| a.then_some(idx))
            .collect();
        let dm_converged = {
            let mut reduced_deps: Vec<Vec<usize>> = Vec::with_capacity(n_eq);
            let comp_refs: Vec<&dyn Component> =
                self.components.iter().map(|c| c.as_ref()).collect();
            for &eq_idx in &active_eq_indices {
                let eq = &graph.equations[eq_idx];
                let deps = comp_refs[eq.comp].dependents(&eq.key);
                let mut local_vars = Vec::new();
                for (cid, qty) in deps {
                    if let Some(pos) = free_vars
                        .iter()
                        .position(|fv| *fv == FreeVar::Conn(cid, qty))
                    {
                        local_vars.push(pos);
                    }
                }
                if eq.key == crate::components::EquationKey::EnergyBalance {
                    for (pos, fv) in free_vars.iter().enumerate() {
                        if matches!(fv, FreeVar::Comp(cid, _) if cid.0 == eq.comp) {
                            local_vars.push(pos);
                        }
                    }
                }
                reduced_deps.push(local_vars);
            }
            let mut var_eqs: Vec<Vec<usize>> = vec![Vec::new(); n_var];
            for (ei, deps) in reduced_deps.iter().enumerate() {
                for &vi in deps {
                    var_eqs[vi].push(ei);
                }
            }
            let reduced_vars: Vec<super::structure::VarRef> = free_vars
                .iter()
                .map(|fv| match *fv {
                    FreeVar::Conn(conn, quantity) => super::structure::VarRef { conn, quantity },
                    FreeVar::Comp(cid, _) => super::structure::VarRef {
                        conn: ConnId(cid.0),
                        quantity: Quantity::Power,
                    },
                })
                .collect();
            let reduced_graph = StructureGraph {
                equations: active_eq_indices
                    .iter()
                    .map(|&i| graph.equations[i])
                    .collect(),
                variables: reduced_vars,
                equation_dependents: reduced_deps,
                variable_equations: var_eqs,
            };
            let dm = DulmageMendelsohn::decompose(&reduced_graph);
            if dm.num_blocks() > 1 && dm.blocks.iter().all(|b| b.status == BlockStatus::Square) {
                let mut all_ok = true;
                for block in &dm.blocks {
                    let b_vars = block.variables.clone();
                    let b_eqs = block.equations.clone();
                    let local_x0: Vec<f64> = b_vars.iter().map(|&vi| x0[vi]).collect();
                    let (solved_x, ok) =
                        BlockDriver::solve_block(block, local_x0, |lx| {
                            for (&vi, &val) in b_vars.iter().zip(lx.iter()) {
                                self.set_free_var(free_vars[vi], val);
                            }
                            let comp_refs: Vec<&dyn Component> =
                                self.components.iter().map(|c| c.as_ref()).collect();
                            let mut res = Vec::with_capacity(b_eqs.len());
                            for &ei in &b_eqs {
                                let eq = &reduced_graph.equations[ei];
                                let r = comp_refs[eq.comp]
                                    .eval_residual(
                                        &eq.key,
                                        &self.connections,
                                        self.backend.as_ref(),
                                    )
                                    .unwrap_or(f64::NAN);
                                res.push(r);
                            }
                            res
                        }, 1e-8, 100);
                    if !ok {
                        all_ok = false;
                        break;
                    }
                    for (&vi, &val) in b_vars.iter().zip(solved_x.iter()) {
                        x0[vi] = val;
                        self.set_free_var(free_vars[vi], val);
                    }
                }
                all_ok
            } else {
                false
            }
        };

        let outcome = if dm_converged {
            super::newton::NewtonOutcome {
                converged: true,
                iterations: 0,
                residual_norm: 0.0,
                singular: false,
            }
        } else {
            let residual_fn = |x: &[f64]| -> Vec<f64> {
                for (i, v) in free_vars.iter().enumerate() {
                    self.set_free_var(*v, x[i]);
                }
                let comp_refs: Vec<&dyn Component> =
                    self.components.iter().map(|c| c.as_ref()).collect();
                let mut res = Vec::with_capacity(n_eq);
                for (eq, active) in graph.equations.iter().zip(active_eqs.iter()) {
                    if !*active {
                        continue;
                    }
                    let comp = &comp_refs[eq.comp];
                    if let Some(r) =
                        comp.eval_residual(&eq.key, &self.connections, self.backend.as_ref())
                    {
                        res.push(r);
                    }
                }
                res
            };

            newton_solve(&mut x0, residual_fn, 1e-8, 100)
        };

        // Store solved values back.
        for (i, v) in free_vars.iter().enumerate() {
            self.set_free_var(*v, x0[i]);
        }

        // Post-processing: compute derived properties (T, v, s, vol, T_dew, T_bubble).
        if outcome.converged {
            let backend = self.backend.as_ref();
            for conn in self.connections.iter_mut() {
                conn.calc_results(backend);
            }
            if mode == "design" {
                self.save_design_state();
            }
        }

        self.status = if outcome.converged {
            Status::Success
        } else if outcome.singular {
            Status::Aborted
        } else {
            Status::NonConvergence
        };
        Ok(self.status)
    }

    /// Presolve: propagate the structural (mass-flow, fluid) equalities and
    /// anchor enthalpies from temperature specifications before the solve.
    ///
    /// This is the Rust analogue of TESPy's `_preprocess` / `_guess_starting_
    /// values` first pass. It walks the components' structural equations and
    /// copies known values across the mass-flow equalities, so the Newton
    /// solver starts from a structurally consistent guess.
    fn presolve(&mut self) -> Result<()> {
        use crate::components::EquationKey;

        // Collect structural links once.
        let mut mass_links: Vec<(ConnId, ConnId)> = Vec::new();
        let mut p_eq_links: Vec<(ConnId, ConnId)> = Vec::new();
        let mut h_eq_links: Vec<(ConnId, ConnId)> = Vec::new();
        let mut pr_links: Vec<(ConnId, ConnId, f64)> = Vec::new();

        for comp in self.components.iter() {
            let keys = comp.equation_keys();
            let inl = &comp.base().inl;
            let outl = &comp.base().outl;
            for key in keys {
                match key {
                    EquationKey::MassFlowEquality => {
                        for &inc in inl {
                            for &out in outl {
                                mass_links.push((inc, out));
                            }
                        }
                    }
                    EquationKey::PressureEquality => {
                        for (&inc, &out) in inl.iter().zip(outl.iter()) {
                            p_eq_links.push((inc, out));
                        }
                    }
                    EquationKey::EnergyBalance
                        if matches!(comp.kind(), "Valve" | "CycleCloser") =>
                    {
                        for (&inc, &out) in inl.iter().zip(outl.iter()) {
                            h_eq_links.push((inc, out));
                        }
                    }
                    EquationKey::PressureRatio if comp.kind() == "CycleCloser" => {
                        for (&inc, &out) in inl.iter().zip(outl.iter()) {
                            p_eq_links.push((inc, out));
                        }
                    }
                    EquationKey::PressureRatio => {
                        if let Some(pr) = comp
                            .base()
                            .params
                            .get("pr")
                            .and_then(|d| d.val_si)
                            .filter(|v| v.is_finite() && *v != 0.0)
                        {
                            for (&inc, &out) in inl.iter().zip(outl.iter()) {
                                pr_links.push((inc, out, pr));
                            }
                        }
                    }
                    _ => {}
                }
            }
        }

        // Fixed-point propagation across closed loops and chains.
        let max_passes = (self.connections.len() + 1) * 2;
        for _ in 0..max_passes {
            let mut changed = false;

            // 1. Mass flow propagation (bidirectional).
            for &(inc, out) in &mass_links {
                let m_in = self.connection(inc).base().m;
                let m_out = self.connection(out).base().m;
                if m_in.is_finite() && m_out.is_nan() {
                    self.connection_mut(out).base_mut().m = m_in;
                    changed = true;
                } else if m_out.is_finite() && m_in.is_nan() {
                    self.connection_mut(inc).base_mut().m = m_out;
                    changed = true;
                }
            }

            // 2. Pressure propagation via equalities and pressure ratios.
            for &(inc, out) in &p_eq_links {
                let p_in = self.connection(inc).base().p;
                let p_out = self.connection(out).base().p;
                if p_in.is_finite() && p_out.is_nan() {
                    self.connection_mut(out).base_mut().p = p_in;
                    changed = true;
                } else if p_out.is_finite() && p_in.is_nan() {
                    self.connection_mut(inc).base_mut().p = p_out;
                    changed = true;
                }
            }
            for &(inc, out, pr) in &pr_links {
                let p_in = self.connection(inc).base().p;
                let p_out = self.connection(out).base().p;
                if p_in.is_finite() && p_out.is_nan() {
                    self.connection_mut(out).base_mut().p = p_in * pr;
                    changed = true;
                } else if p_out.is_finite() && p_in.is_nan() {
                    self.connection_mut(inc).base_mut().p = p_out / pr;
                    changed = true;
                }
            }

            // 3. Anchor enthalpy from property specs once pressure is known.
            let backend = self.backend.as_ref();
            for conn in self.connections.iter_mut() {
                let resolved: Option<f64> = {
                    let b = conn.base();
                    if b.h.is_nan() && b.p.is_finite() {
                        if b.spec.t {
                            conn.h_from_t_resolved(backend, b.t_spec)
                        } else if b.spec.v {
                            conn.h_from_v(backend)
                        } else if b.spec.x {
                            conn.h_from_x(backend)
                        } else if b.spec.td_dew {
                            conn.h_from_td_dew(backend)
                        } else if b.spec.td_bubble {
                            conn.h_from_td_bubble(backend)
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                };
                if let Some(h) = resolved {
                    conn.base_mut().h = h;
                    conn.base_mut().spec.h = true;
                    changed = true;
                }
            }

            // 4. Enthalpy propagation via equalities (Valve, CycleCloser).
            for &(inc, out) in &h_eq_links {
                let h_in = self.connection(inc).base().h;
                let h_out = self.connection(out).base().h;
                if h_in.is_finite() && h_out.is_nan() {
                    self.connection_mut(out).base_mut().h = h_in;
                    changed = true;
                } else if h_out.is_finite() && h_in.is_nan() {
                    self.connection_mut(inc).base_mut().h = h_out;
                    changed = true;
                }
            }

            if !changed {
                break;
            }
        }

        // 5. Resolve reference specifications (Ref) across m, p, h, T.
        let mut ref_writes: Vec<(ConnId, Quantity, f64)> = Vec::new();
        for (target, r) in &self.refs {
            let src = self.connection(r.obj).base();
            let val = match r.quantity {
                Quantity::MassFlow => src.m,
                Quantity::Pressure => src.p,
                Quantity::Enthalpy => src.h,
                Quantity::Temperature => src.t_spec,
                _ => f64::NAN,
            };
            if val.is_finite() {
                ref_writes.push((*target, r.quantity, val * r.factor + r.delta));
            }
        }
        for (target, qty, v) in ref_writes {
            let c = self.connection_mut(target);
            match qty {
                Quantity::MassFlow => {
                    c.base_mut().m = v;
                    c.base_mut().spec.m = true;
                }
                Quantity::Pressure => {
                    c.base_mut().p = v;
                    c.base_mut().spec.p = true;
                }
                Quantity::Enthalpy => {
                    c.base_mut().h = v;
                    c.base_mut().spec.h = true;
                }
                Quantity::Temperature => {
                    c.base_mut().t_spec = v;
                    c.base_mut().spec.t = true;
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Set a free variable's value (connection or component).
    fn set_free_var(&mut self, v: FreeVar, val: f64) {
        match v {
            FreeVar::Conn(conn, qty) => {
                let c = self.connection_mut(conn);
                match qty {
                    Quantity::MassFlow => c.base_mut().m = val,
                    Quantity::Pressure => c.base_mut().p = val,
                    Quantity::Enthalpy => c.base_mut().h = val,
                    _ => {}
                }
            }
            FreeVar::Comp(ci, var) => {
                self.components[ci.0].set_comp_var(var, val);
            }
        }
    }
}

impl Default for Network {
    fn default() -> Self {
        Network::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::{Pump, Sink, Source};
    use crate::connections::{Connection, ConnectionBase};

    fn build_source_pump_sink() -> Network {
        let mut nw = Network::new();
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let pu = nw.add_component(Pump::new(CompId(2), "pump"));

        let inc = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (src, "out1".into()),
            (pu, "in1".into()),
        ));
        let outg = Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (pu, "out1".into()),
            (snk, "in1".into()),
        ));
        nw.add_connection(inc);
        nw.add_connection(outg);
        nw
    }

    #[test]
    fn solve_source_pump_sink_converges() {
        let mut nw = build_source_pump_sink();
        // Configure: inlet water 1 bar 20 C, m=1; outlet 5 bar; eta_s=0.8.
        let inc = ConnId(0);
        let outg = ConnId(1);
        // h from T=20C water: compute before borrowing the connection mut.
        let h_in = nw.backend.h_pt("water", 1e5, 293.15).unwrap();
        let c = nw.connection_mut(inc);
        c.base_mut().m = 1.0;
        c.base_mut().p = 1e5;
        c.base_mut().h = h_in;
        c.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c.base_mut().spec = Spec { m: true, p: true, h: true, ..Spec::default() };

        let c = nw.connection_mut(outg);
        c.base_mut().p = 5e5;
        c.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c.base_mut().spec = Spec { p: true, ..Spec::default() };

        if let Some(comp) = nw.components.iter_mut().find(|c| c.kind() == "Pump") {
            if let Some(pump) = comp.as_any_mut().downcast_mut::<crate::components::Pump>() {
                pump.set_eta_s(0.8);
            }
        }

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);

        // The outlet enthalpy should be above inlet.
        let outg = nw.connection(ConnId(1));
        assert!(outg.base().h > h_in);
    }

    #[test]
    fn structure_graph_covers_vc_cycle() {
        // Validate that the structural graph is built for a multi-component
        // VC cycle (the full solve with component-variable P/Q is next).
        use crate::components::{Compressor, CycleCloser, SimpleHeatExchanger, Valve};
        let mut nw = Network::new();
        let _cycle = nw.add_component(CycleCloser::new(CompId(0), "cycle"));
        let _comp = nw.add_component(Compressor::new(CompId(1), "compressor"));
        let _cond = nw.add_component(SimpleHeatExchanger::new(CompId(2), "condenser"));
        let _valve = nw.add_component(Valve::new(CompId(3), "valve"));
        let _evap = nw.add_component(SimpleHeatExchanger::new(CompId(4), "evaporator"));
        for i in 0..5 {
            nw.add_connection(Connection::new(ConnectionBase::new(
                ConnId(i),
                &format!("c{i}"),
                (CompId(i % 5), "out1".into()),
                (CompId((i + 1) % 5), "in1".into()),
            )));
        }
        nw.check_topology().unwrap();
        let comp_refs: Vec<&dyn Component> =
            nw.components.iter().map(|c| c.as_ref()).collect();
        let graph = StructureGraph::build(&comp_refs, &nw.connections);
        // 5 components contribute equations; the graph is non-trivial.
        assert!(graph.num_equations() >= 15);
        assert!(graph.num_variables() >= 10);
    }
}


