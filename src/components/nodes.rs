//! Nodes: merges, splitters, separators and drums.
//!
//! Mirrors `tespy.components.nodes`. These components have dynamic numbers of
//! inlets/outlets; the equations are fluid-balance vectors (§6.1) and
//! energy/temperature balances. Because the solver's equation interface returns
//! a single scalar residual, a vector balance is scalarized as the maximum
//! absolute component residual (satisfied iff every component is satisfied).

use super::base::{Component, ComponentBase, CompId, EquationKey};
use crate::connections::{Connection, ConnId};
use crate::fluid::FluidBackend;
use crate::units::Quantity;

/// Collect the union of fluid names present in the given connections.
fn union_fluids(conns: &[Connection], ids: &[ConnId]) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    for id in ids {
        for f in &conns[id.0].base().fluid.fluids {
            if !names.iter().any(|n| n == f) {
                names.push(f.clone());
            }
        }
    }
    names
}

/// Per-fluid signed composition balance residuals: `Σ_in m·x_in − Σ_out m·x_out`
/// for each fluid in the union of attached connections.
fn fluid_balance_residuals(conns: &[Connection], inls: &[ConnId], outls: &[ConnId]) -> Vec<f64> {
    if inls.is_empty() || outls.is_empty() {
        return Vec::new();
    }
    let fluids = union_fluids(conns, &inls.iter().chain(outls.iter()).copied().collect::<Vec<_>>());
    let mut out = Vec::with_capacity(fluids.len());
    for f in &fluids {
        let mut res = 0.0;
        for id in inls {
            if let Some(x) = fraction_of(&conns[id.0].base().fluid, f) {
                res += conns[id.0].base().m * x;
            }
        }
        for id in outls {
            if let Some(x) = fraction_of(&conns[id.0].base().fluid, f) {
                res -= conns[id.0].base().m * x;
            }
        }
        out.push(res);
    }
    out
}

/// Per-fluid composition balance residual: signed when a single fluid is
/// present (smooth for Newton), otherwise max absolute residual across fluids.
fn fluid_balance_residual(conns: &[Connection], inls: &[ConnId], outls: &[ConnId]) -> Option<f64> {
    let vals = fluid_balance_residuals(conns, inls, outls);
    if vals.is_empty() {
        return None;
    }
    if vals.len() == 1 {
        Some(vals[0])
    } else {
        Some(vals.into_iter().fold(0.0_f64, |acc, v| acc.max(v.abs())))
    }
}

/// Mass fraction of `fluid` in a composition, 0.0 if absent.
fn fraction_of(comp: &crate::data::FluidComposition, fluid: &str) -> Option<f64> {
    comp.index_of(fluid).and_then(|i| comp.get(i))
}

/// A component that merges several inlets into one outlet.
#[derive(Debug, Clone)]
pub struct Merge {
    pub base: ComponentBase,
}

impl Merge {
    /// Create a merge.
    pub fn new(id: CompId, label: &str) -> Self {
        Merge { base: ComponentBase::new(id, label) }
    }
}

impl Component for Merge {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Merge"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![EquationKey::FluidBalance, EquationKey::EnergyBalanceConstraints]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inls: Vec<ConnId> = self.base.inl.clone();
        let outls: Vec<ConnId> = self.base.outl.clone();
        match key {
            EquationKey::FluidBalance => fluid_balance_residual(conns, &inls, &outls),
            EquationKey::EnergyBalanceConstraints => {
                if outls.is_empty() {
                    return None;
                }
                let total_out_m: f64 = outls.iter().map(|o| conns[o.0].base().m).sum();
                let mut res = -total_out_m * conns[outls[0].0].base().h;
                for i in &inls {
                    res += conns[i.0].base().m * conns[i.0].base().h;
                }
                Some(res)
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::FluidBalance {
            return fluid_balance_residuals(conns, &self.base.inl, &self.base.outl);
        }
        self.eval_residual(key, conns, backend).into_iter().collect()
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        match key {
            EquationKey::FluidBalance => {
                // Only provide analytic mass-flow partials for single-fluid
                // merges (multi-fluid balances may depend on free mass fractions).
                let all_single_fixed = self
                    .base
                    .inl
                    .iter()
                    .chain(self.base.outl.iter())
                    .all(|id| {
                        let f = &conns[id.0].base().fluid;
                        f.fluids.len() <= 1
                            && f.mass_fractions.first().copied().unwrap_or(1.0).is_finite()
                    });
                if !all_single_fixed {
                    return None;
                }
                let mut partials = Vec::with_capacity(self.base.inl.len() + self.base.outl.len());
                for &i in &self.base.inl {
                    let x = conns[i.0]
                        .base()
                        .fluid
                        .mass_fractions
                        .first()
                        .copied()
                        .unwrap_or(1.0);
                    partials.push((i, Quantity::MassFlow, x));
                }
                for &o in &self.base.outl {
                    let x = conns[o.0]
                        .base()
                        .fluid
                        .mass_fractions
                        .first()
                        .copied()
                        .unwrap_or(1.0);
                    partials.push((o, Quantity::MassFlow, -x));
                }
                Some((partials, None))
            }
            EquationKey::EnergyBalanceConstraints => {
                let o0 = *self.base.outl.first()?;
                let h_out = conns[o0.0].base().h;
                let total_out_m: f64 = self.base.outl.iter().map(|o| conns[o.0].base().m).sum();
                let mut partials = Vec::new();
                for &i in &self.base.inl {
                    let ci = conns[i.0].base();
                    partials.push((i, Quantity::MassFlow, ci.h));
                    partials.push((i, Quantity::Enthalpy, ci.m));
                }
                for &o in &self.base.outl {
                    partials.push((o, Quantity::MassFlow, -h_out));
                }
                partials.push((o0, Quantity::Enthalpy, -total_out_m));
                Some((partials, None))
            }
            _ => None,
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let inls = self.base.inl.clone();
        let outls = self.base.outl.clone();
        let mut v = Vec::new();
        for id in inls.iter().chain(outls.iter()) {
            match key {
                EquationKey::FluidBalance => {
                    v.push((*id, Quantity::MassFlow));
                }
                EquationKey::EnergyBalanceConstraints => {
                    v.push((*id, Quantity::MassFlow));
                    v.push((*id, Quantity::Enthalpy));
                }
                _ => {}
            }
        }
        v
    }
}

/// A component that splits one inlet into several outlets.
#[derive(Debug, Clone)]
pub struct Splitter {
    pub base: ComponentBase,
    /// Number of outlets.
    pub num_out: usize,
}

impl Splitter {
    /// Create a splitter with `num_out` outlets.
    pub fn new(id: CompId, label: &str, num_out: usize) -> Self {
        Splitter { base: ComponentBase::new(id, label), num_out }
    }
}

impl Component for Splitter {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Splitter"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidBalance,
            EquationKey::EnergyBalance,
            EquationKey::PressureEquality,
        ]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i = self.base.inl.first()?;
        let outls: Vec<ConnId> = self.base.outl.clone();
        match key {
            EquationKey::MassFlowEquality => {
                let mut res = conns[i.0].base().m;
                for o in &outls {
                    res -= conns[o.0].base().m;
                }
                Some(res)
            }
            EquationKey::FluidBalance => fluid_balance_residual(conns, &[*i], &outls),
            // Equal enthalpy at all outlets: h_in - h_out, max abs.
            EquationKey::EnergyBalance => {
                let h_in = conns[i.0].base().h;
                let mut max_abs = 0.0_f64;
                for o in &outls {
                    max_abs = max_abs.max((h_in - conns[o.0].base().h).abs());
                }
                Some(max_abs)
            }
            // Equal pressure at all outlets: p_out - p_in, max abs.
            EquationKey::PressureEquality => {
                let p_in = conns[i.0].base().p;
                let mut max_abs = 0.0_f64;
                for o in &outls {
                    max_abs = max_abs.max((conns[o.0].base().p - p_in).abs());
                }
                Some(max_abs)
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        let Some(i) = self.base.inl.first() else {
            return Vec::new();
        };
        let outls = &self.base.outl;
        match key {
            EquationKey::FluidBalance => Vec::new(),
            EquationKey::EnergyBalance => {
                let h_in = conns[i.0].base().h;
                outls.iter().map(|o| h_in - conns[o.0].base().h).collect()
            }
            EquationKey::PressureEquality => {
                let p_in = conns[i.0].base().p;
                outls.iter().map(|o| conns[o.0].base().p - p_in).collect()
            }
            _ => self.eval_residual(key, conns, backend).into_iter().collect(),
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        _conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::MassFlowEquality {
            let i = *self.base.inl.first()?;
            let mut partials = vec![(i, Quantity::MassFlow, 1.0)];
            for &o in &self.base.outl {
                partials.push((o, Quantity::MassFlow, -1.0));
            }
            Some((partials, None))
        } else {
            None
        }
    }
    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<Vec<super::base::AnalyticJacobianRow>> {
        let i = *self.base.inl.first()?;
        match key {
            EquationKey::EnergyBalance => Some(
                self.base
                    .outl
                    .iter()
                    .map(|&o| {
                        (
                            vec![(i, Quantity::Enthalpy, 1.0), (o, Quantity::Enthalpy, -1.0)],
                            None,
                        )
                    })
                    .collect(),
            ),
            EquationKey::PressureEquality => Some(
                self.base
                    .outl
                    .iter()
                    .map(|&o| {
                        (
                            vec![(i, Quantity::Pressure, -1.0), (o, Quantity::Pressure, 1.0)],
                            None,
                        )
                    })
                    .collect(),
            ),
            _ => self.eval_jacobian_row(key, conns, backend).map(|r| vec![r]),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let i = self.base.inl.first().copied();
        let outls = self.base.outl.clone();
        let mut v = Vec::new();
        if let Some(c) = i {
            match key {
                EquationKey::MassFlowEquality => v.push((c, Quantity::MassFlow)),
                EquationKey::FluidBalance => v.push((c, Quantity::MassFlow)),
                EquationKey::EnergyBalance => v.push((c, Quantity::Enthalpy)),
                EquationKey::PressureEquality => v.push((c, Quantity::Pressure)),
                _ => {}
            }
        }
        for o in outls.iter() {
            match key {
                EquationKey::MassFlowEquality => v.push((*o, Quantity::MassFlow)),
                EquationKey::FluidBalance => v.push((*o, Quantity::MassFlow)),
                EquationKey::EnergyBalance => v.push((*o, Quantity::Enthalpy)),
                EquationKey::PressureEquality => v.push((*o, Quantity::Pressure)),
                _ => {}
            }
        }
        v
    }
}

/// A component that splits an inlet into two outlets (e.g. liquid/gas), with
/// equal temperature at the outlets.
#[derive(Debug, Clone)]
pub struct Separator {
    pub base: ComponentBase,
}

impl Separator {
    /// Create a separator.
    pub fn new(id: CompId, label: &str) -> Self {
        Separator { base: ComponentBase::new(id, label) }
    }
}

impl Component for Separator {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Separator"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidBalance,
            EquationKey::EnergyBalance,
            EquationKey::PressureEquality,
        ]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let i = self.base.inl.first()?;
        let outls: Vec<ConnId> = self.base.outl.clone();
        match key {
            EquationKey::MassFlowEquality => {
                let mut res = conns[i.0].base().m;
                for o in &outls {
                    res -= conns[o.0].base().m;
                }
                Some(res)
            }
            EquationKey::FluidBalance => fluid_balance_residual(conns, &[*i], &outls),
            // Equal temperature at all outlets: T_in - T_out, max abs.
            EquationKey::EnergyBalance => {
                let t_in = conns[i.0].temperature(backend)?;
                let mut max_abs = 0.0_f64;
                for o in &outls {
                    let t_o = conns[o.0].temperature(backend)?;
                    max_abs = max_abs.max((t_in - t_o).abs());
                }
                Some(max_abs)
            }
            EquationKey::PressureEquality => {
                let p_in = conns[i.0].base().p;
                let mut max_abs = 0.0_f64;
                for o in &outls {
                    max_abs = max_abs.max((conns[o.0].base().p - p_in).abs());
                }
                Some(max_abs)
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        let Some(i) = self.base.inl.first() else {
            return Vec::new();
        };
        let outls = &self.base.outl;
        match key {
            EquationKey::FluidBalance => Vec::new(),
            EquationKey::EnergyBalance => {
                let h_in = conns[i.0].base().h;
                outls.iter().map(|o| h_in - conns[o.0].base().h).collect()
            }
            EquationKey::PressureEquality => {
                let p_in = conns[i.0].base().p;
                outls.iter().map(|o| conns[o.0].base().p - p_in).collect()
            }
            _ => self.eval_residual(key, conns, backend).into_iter().collect(),
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        _conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::MassFlowEquality {
            let i = *self.base.inl.first()?;
            let mut partials = vec![(i, Quantity::MassFlow, 1.0)];
            for &o in &self.base.outl {
                partials.push((o, Quantity::MassFlow, -1.0));
            }
            Some((partials, None))
        } else {
            None
        }
    }
    fn eval_jacobian_rows(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<Vec<super::base::AnalyticJacobianRow>> {
        let i = *self.base.inl.first()?;
        match key {
            EquationKey::EnergyBalance => Some(
                self.base
                    .outl
                    .iter()
                    .map(|&o| {
                        (
                            vec![(i, Quantity::Enthalpy, 1.0), (o, Quantity::Enthalpy, -1.0)],
                            None,
                        )
                    })
                    .collect(),
            ),
            EquationKey::PressureEquality => Some(
                self.base
                    .outl
                    .iter()
                    .map(|&o| {
                        (
                            vec![(i, Quantity::Pressure, -1.0), (o, Quantity::Pressure, 1.0)],
                            None,
                        )
                    })
                    .collect(),
            ),
            _ => self.eval_jacobian_row(key, conns, backend).map(|r| vec![r]),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let i = self.base.inl.first().copied();
        let outls = self.base.outl.clone();
        let mut v = Vec::new();
        if let Some(c) = i {
            match key {
                EquationKey::MassFlowEquality => v.push((c, Quantity::MassFlow)),
                EquationKey::FluidBalance => v.push((c, Quantity::MassFlow)),
                EquationKey::EnergyBalance => v.push((c, Quantity::Temperature)),
                EquationKey::PressureEquality => v.push((c, Quantity::Pressure)),
                _ => {}
            }
        }
        for o in outls.iter() {
            match key {
                EquationKey::MassFlowEquality => v.push((*o, Quantity::MassFlow)),
                EquationKey::FluidBalance => v.push((*o, Quantity::MassFlow)),
                EquationKey::EnergyBalance => v.push((*o, Quantity::Temperature)),
                EquationKey::PressureEquality => v.push((*o, Quantity::Pressure)),
                _ => {}
            }
        }
        v
    }
}

/// A separator that forces its outlets to saturated states (liquid at `out1`,
/// vapor at `out2`). Parent of [`Drum`].
#[derive(Debug, Clone)]
pub struct DropletSeparator {
    pub base: ComponentBase,
}

impl DropletSeparator {
    /// Create a droplet separator.
    pub fn new(id: CompId, label: &str) -> Self {
        DropletSeparator { base: ComponentBase::new(id, label) }
    }

    fn saturated_outlet_residual(
        conns: &[Connection],
        backend: &dyn FluidBackend,
        o: ConnId,
        quality: f64,
    ) -> Option<f64> {
        let c = &conns[o.0];
        let fluid = c.base().fluid.fluids.first()?;
        let h_sat = backend.h_pq(fluid, c.base().p, quality).ok()?;
        Some(h_sat - c.base().h)
    }
}

impl Component for DropletSeparator {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "DropletSeparator"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![
            EquationKey::EnergyBalance,
            EquationKey::FluidBalance,
            EquationKey::SaturatedOutlet,
            EquationKey::PressureEquality,
        ]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inls: Vec<ConnId> = self.base.inl.clone();
        let outls: Vec<ConnId> = self.base.outl.clone();
        match key {
            EquationKey::EnergyBalance => {
                let mut res = 0.0;
                for i in &inls {
                    res += conns[i.0].base().m * conns[i.0].base().h;
                }
                for o in &outls {
                    res -= conns[o.0].base().m * conns[o.0].base().h;
                }
                Some(res)
            }
            EquationKey::FluidBalance => fluid_balance_residual(conns, &inls, &outls),
            EquationKey::SaturatedOutlet => {
                // out1 liquid (x=0), out2 vapor (x=1), max abs.
                let mut max_abs = 0.0_f64;
                if let Some(o1) = outls.first() {
                    if let Some(r) = Self::saturated_outlet_residual(conns, backend, *o1, 0.0) {
                        max_abs = max_abs.max(r.abs());
                    }
                }
                if let Some(o2) = outls.get(1) {
                    if let Some(r) = Self::saturated_outlet_residual(conns, backend, *o2, 1.0) {
                        max_abs = max_abs.max(r.abs());
                    }
                }
                Some(max_abs)
            }
            EquationKey::PressureEquality => {
                let p0 = conns[inls.first()?.0].base().p;
                let mut max_abs = 0.0_f64;
                for c in inls.iter().chain(outls.iter()) {
                    max_abs = max_abs.max((conns[c.0].base().p - p0).abs());
                }
                Some(max_abs)
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        let inls = &self.base.inl;
        let outls = &self.base.outl;
        match key {
            EquationKey::FluidBalance => fluid_balance_residuals(conns, inls, outls),
            EquationKey::SaturatedOutlet => {
                let mut out = Vec::new();
                if let Some(o1) = outls.first() {
                    if let Some(r) = Self::saturated_outlet_residual(conns, backend, *o1, 0.0) {
                        out.push(r);
                    }
                }
                if let Some(o2) = outls.get(1) {
                    if let Some(r) = Self::saturated_outlet_residual(conns, backend, *o2, 1.0) {
                        out.push(r);
                    }
                }
                out
            }
            EquationKey::PressureEquality => {
                let Some(first) = inls.first() else {
                    return Vec::new();
                };
                let p0 = conns[first.0].base().p;
                inls.iter()
                    .skip(1)
                    .chain(outls.iter())
                    .map(|c| conns[c.0].base().p - p0)
                    .collect()
            }
            _ => self.eval_residual(key, conns, backend).into_iter().collect(),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let inls = self.base.inl.clone();
        let outls = self.base.outl.clone();
        let mut v = Vec::new();
        for id in inls.iter().chain(outls.iter()) {
            match key {
                EquationKey::EnergyBalance => {
                    v.push((*id, Quantity::MassFlow));
                    v.push((*id, Quantity::Enthalpy));
                }
                EquationKey::FluidBalance => v.push((*id, Quantity::MassFlow)),
                EquationKey::SaturatedOutlet => {
                    v.push((*id, Quantity::Pressure));
                    v.push((*id, Quantity::Enthalpy));
                }
                EquationKey::PressureEquality => v.push((*id, Quantity::Pressure)),
                _ => {}
            }
        }
        v
    }
}

/// A drum: a droplet separator with liquid (`out1`) and vapor (`out2`) outlets.
#[derive(Debug, Clone)]
pub struct Drum {
    pub base: DropletSeparator,
}

impl Drum {
    /// Create a drum.
    pub fn new(id: CompId, label: &str) -> Self {
        Drum { base: DropletSeparator::new(id, label) }
    }
}

impl Component for Drum {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "Drum"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        self.base.equation_keys()
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        self.base.eval_residual(key, conns, backend)
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        self.base.eval_residuals(key, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        self.base.dependents(key)
    }
}

/// A separator that brings its outlets to equilibrium (saturated) states.
#[derive(Debug, Clone)]
pub struct EquilibriumSeparator {
    pub base: DropletSeparator,
}

impl EquilibriumSeparator {
    /// Create an equilibrium separator.
    pub fn new(id: CompId, label: &str) -> Self {
        EquilibriumSeparator { base: DropletSeparator::new(id, label) }
    }
}

impl Component for EquilibriumSeparator {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "EquilibriumSeparator"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![
            EquationKey::EnergyBalance,
            EquationKey::FluidBalance,
            EquationKey::OutletState,
            EquationKey::PressureEquality,
        ]
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inls: Vec<ConnId> = self.base.base.inl.clone();
        let outls: Vec<ConnId> = self.base.base.outl.clone();
        match key {
            EquationKey::EnergyBalance => {
                if inls.is_empty() {
                    return None;
                }
                // For a two-phase inlet this is the enthalpy balance; for a
                // single-phase inlet TESPy uses a zero-mass-flow condition on
                // the opposite outlet. We apply the enthalpy balance uniformly.
                let mut res = 0.0;
                for c in inls.iter() {
                    res += conns[c.0].base().m * conns[c.0].base().h;
                }
                for o in outls.iter() {
                    res -= conns[o.0].base().m * conns[o.0].base().h;
                }
                Some(res)
            }
            EquationKey::FluidBalance => fluid_balance_residual(conns, &inls, &outls),
            EquationKey::OutletState => {
                // out1 liquid (x=0), out2 vapor (x=1), max abs.
                let mut max_abs = 0.0_f64;
                if let Some(o1) = outls.first() {
                    if let Some(r) = DropletSeparator::saturated_outlet_residual(conns, backend, *o1, 0.0) {
                        max_abs = max_abs.max(r.abs());
                    }
                }
                if let Some(o2) = outls.get(1) {
                    if let Some(r) = DropletSeparator::saturated_outlet_residual(conns, backend, *o2, 1.0) {
                        max_abs = max_abs.max(r.abs());
                    }
                }
                Some(max_abs)
            }
            EquationKey::PressureEquality => {
                let p0 = conns[inls.first()?.0].base().p;
                let mut max_abs = 0.0_f64;
                for c in inls.iter().chain(outls.iter()) {
                    max_abs = max_abs.max((conns[c.0].base().p - p0).abs());
                }
                Some(max_abs)
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        let mapped = if *key == EquationKey::OutletState {
            EquationKey::SaturatedOutlet
        } else {
            *key
        };
        self.base.eval_residuals(&mapped, conns, backend)
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        self.base.dependents(key)
    }
}

/// A generic node: combines a merge and a splitter behaviour.
#[derive(Debug, Clone)]
pub struct Node {
    pub merge: Merge,
    pub splitter: Splitter,
}

impl Node {
    /// Create a node with `num_out` outlets.
    pub fn new(id: CompId, label: &str, num_out: usize) -> Self {
        let mut merge = Merge::new(id, label);
        let splitter = Splitter::new(id, label, num_out);
        merge.base = splitter.base.clone();
        Node { merge, splitter }
    }
}

impl Component for Node {
    fn base(&self) -> &ComponentBase {
        &self.merge.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.merge.base
    }
    fn kind(&self) -> &str {
        "Node"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = self.merge.equation_keys();
        for k in self.splitter.equation_keys() {
            if !keys.contains(&k) {
                keys.push(k);
            }
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        self.merge.eval_residual(key, conns, backend).or_else(|| {
            self.splitter.eval_residual(key, conns, backend)
        })
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = self.merge.dependents(key);
        for d in self.splitter.dependents(key) {
            if !v.contains(&d) {
                v.push(d);
            }
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;
    use crate::connections::{Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    fn conn(id: usize, m: f64, p: f64, h: f64) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id), "c", (CompId(0), "out1".into()), (CompId(1), "in1".into()),
        ));
        c.base_mut().m = m;
        c.base_mut().p = p;
        c.base_mut().h = h;
        c.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c
    }

    #[test]
    fn merge_energy_balance() {
        let mut merge = Merge::new(CompId(0), "merge");
        merge.base.inl.push(ConnId(0));
        merge.base.inl.push(ConnId(1));
        merge.base.outl.push(ConnId(2));
        let conns = vec![conn(0, 1.0, 1e5, 800e3), conn(1, 2.0, 1e5, 400e3), conn(2, 3.0, 1e5, 533333.3333)];
        let b = MockFluidBackend::new();
        // 1*800000 + 2*400000 - 3*533333.3333 = 1600000 - 1600000 = 0
        let r = merge.eval_residual(&EquationKey::EnergyBalanceConstraints, &conns, &b).unwrap();
        assert!(r.abs() < 1.0);
    }

    #[test]
    fn splitter_mass_balance() {
        let mut sp = Splitter::new(CompId(0), "sp", 2);
        sp.base.inl.push(ConnId(0));
        sp.base.outl.push(ConnId(1));
        sp.base.outl.push(ConnId(2));
        let conns = vec![conn(0, 3.0, 1e5, 800e3), conn(1, 1.5, 1e5, 800e3), conn(2, 1.5, 1e5, 800e3)];
        let b = MockFluidBackend::new();
        let r = sp.eval_residual(&EquationKey::MassFlowEquality, &conns, &b).unwrap();
        assert!(r.abs() < 1e-9);
    }

    #[test]
    fn drum_saturated_outlet() {
        let mut drum = Drum::new(CompId(0), "drum");
        drum.base.base.inl.push(ConnId(0));
        drum.base.base.outl.push(ConnId(1));
        drum.base.base.outl.push(ConnId(2));
        let conns = vec![conn(0, 1.0, 1e5, 800e3), conn(1, 0.5, 1e5, 417e3), conn(2, 0.5, 1e5, 2675e3)];
        let b = MockFluidBackend::new();
        let r = drum.eval_residual(&EquationKey::SaturatedOutlet, &conns, &b);
        assert!(r.is_some());
    }
}
