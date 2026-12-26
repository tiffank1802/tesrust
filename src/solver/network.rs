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

use super::newton::newton_solve;
use super::structure::StructureGraph;
use super::Status;

/// The kind of a component port a connection is attached to.
#[derive(Debug, Clone, Copy)]
enum PortKind {
    Inlet,
    Outlet,
}

/// A network of connections and components.
pub struct Network {
    /// Ordered connection list.
    pub connections: Vec<Connection>,
    /// Ordered component list (trait objects).
    pub components: Vec<Box<dyn Component>>,
    /// Fluid backend used for property lookups.
    pub backend: Box<dyn FluidBackend>,
    /// Solve status (last solve).
    pub status: Status,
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
            components: Vec::new(),
            backend: Box::new(MockFluidBackend::new()),
            status: Status::SetupError,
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

    /// Add a connection, returning its [`ConnId`].
    pub fn add_connection(&mut self, conn: Connection) -> ConnId {
        let id = ConnId(self.next_conn);
        self.next_conn += 1;
        let mut conn = conn;
        conn.base_mut().id = id;
        self.connections.push(conn);
        id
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
        // Collect (comp, port, conn) triples first, then wire the ports
        // without holding an immutable borrow across a mutable borrow.
        let links: Vec<(CompId, String, ConnId, PortKind)> = self
            .connections
            .iter()
            .map(|conn| {
                let (src_comp, src_port) = conn.base().source.clone();
                (
                    src_comp,
                    src_port,
                    conn.base().id,
                    PortKind::Outlet,
                )
            })
            .chain(self.connections.iter().map(|conn| {
                let (tgt_comp, tgt_port) = conn.base().target.clone();
                (tgt_comp, tgt_port, conn.base().id, PortKind::Inlet)
            }))
            .collect();
        for (comp, port, conn, kind) in links {
            self.link_port(comp, &port, conn, kind);
        }
        Ok(())
    }

    fn link_port(&mut self, comp: CompId, port: &str, conn: ConnId, kind: PortKind) {
        if let Some(comp) = self.components.get_mut(comp.0) {
            let base = comp.base_mut();
            match (kind, port) {
                (PortKind::Outlet, "out1") | (PortKind::Outlet, "out2")
                    | (PortKind::Outlet, "out3") => base.outl.push(conn),
                (PortKind::Inlet, "in1") | (PortKind::Inlet, "in2")
                    | (PortKind::Inlet, "in3") => base.inl.push(conn),
                _ => {}
            }
        }
    }

    /// Apply a connection specification and store the SI value.
    pub fn set_spec(&mut self, conn: ConnId, spec: Spec) -> Result<()> {
        let c = self.connection_mut(conn);
        c.base_mut().spec = spec;
        Ok(())
    }

    /// Solve the network.
    ///
    /// This is the Phase-1 vertical-slice solve for `Source → Pump → Sink`. It
    /// assembles the free variables (those not fixed by a connection spec),
    /// builds the residual function from the components' equations, and runs
    /// the Newton solver.
    pub fn solve(&mut self, _mode: &str) -> Result<Status> {
        self.check_topology()?;

        // Build the structure graph to know the equations and variables.
        let comp_refs: Vec<&dyn Component> = self.components.iter().map(|c| c.as_ref()).collect();
        let graph = StructureGraph::build(&comp_refs, &self.connections);

        // Assign a variable index to each (conn, quantity) and build the
        // free-variable mapping. Fixed quantities are removed from the free set.
        let mut var_index: std::collections::HashMap<(ConnId, Quantity), usize> =
            std::collections::HashMap::new();
        let mut free_vars: Vec<(ConnId, Quantity)> = Vec::new();
        for v in &graph.variables {
            let key = (v.conn, v.quantity);
            var_index.insert(key, free_vars.len());
            let conn = self.connection(v.conn);
            let fixed = match v.quantity {
                Quantity::MassFlow => conn.base().spec.m,
                Quantity::Pressure => conn.base().spec.p,
                Quantity::PressureDifference => false,
                Quantity::Enthalpy => conn.base().spec.h || conn.base().spec.t,
                _ => false,
            };
            if !fixed {
                free_vars.push(key);
            }
        }

        // Initial guesses for free variables.
        let mut x0: Vec<f64> = free_vars
            .iter()
            .map(|(conn, qty)| {
                let c = self.connection(*conn);
                match qty {
                    Quantity::MassFlow => c.base().m,
                    Quantity::Pressure => c.base().p,
                    Quantity::Enthalpy => c.base().h,
                    _ => 1.0,
                }
            })
            .collect();

        // If a free variable is still NaN, give it a sensible initial guess.
        for (i, (conn, qty)) in free_vars.iter().enumerate() {
            if x0[i].is_nan() {
                x0[i] = match qty {
                    Quantity::MassFlow => 1.0,
                    Quantity::Pressure => 1e5,
                    Quantity::Enthalpy => 300e3,
                    _ => 1.0,
                };
                // Store the guess back so the residual function reads it.
                self.set_variable(*conn, *qty, x0[i]);
            }
        }

        // Residual function: evaluate every equation at the current free
        // variable values.
        let residual_fn = |x: &[f64]| -> Vec<f64> {
            // Apply x to the connections.
            for (i, (conn, qty)) in free_vars.iter().enumerate() {
                self.set_variable(*conn, *qty, x[i]);
            }
            let comp_refs: Vec<&dyn Component> =
                self.components.iter().map(|c| c.as_ref()).collect();
            let mut res = Vec::with_capacity(graph.num_equations());
            for eq in &graph.equations {
                let comp = &comp_refs[eq.comp];
                if let Some(r) = comp.eval_residual(&eq.key, &self.connections, self.backend.as_ref())
                {
                    res.push(r);
                }
            }
            res
        };

        let outcome = newton_solve(&mut x0, residual_fn, 1e-8, 100);

        // Store solved values back.
        for (i, (conn, qty)) in free_vars.iter().enumerate() {
            self.set_variable(*conn, *qty, x0[i]);
        }

        self.status = if outcome.converged {
            Status::Success
        } else {
            Status::NonConvergence
        };
        Ok(self.status)
    }

    /// Set a variable value on a connection.
    fn set_variable(&mut self, conn: ConnId, qty: Quantity, val: f64) {
        let c = self.connection_mut(conn);
        match qty {
            Quantity::MassFlow => c.base_mut().m = val,
            Quantity::Pressure => c.base_mut().p = val,
            Quantity::Enthalpy => c.base_mut().h = val,
            _ => {}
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
        c.base_mut().spec = Spec { m: true, p: true, h: true, ..Spec::default() };

        let c = nw.connection_mut(outg);
        c.base_mut().p = 5e5;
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
