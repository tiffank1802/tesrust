//! Exergy analysis (equivalent to `exerpy`).
//!
//! Computes specific physical exergy and exergy flow rates on every network
//! connection relative to a [`ReferenceState`], and evaluates exergy
//! destruction and exergetic efficiency for every component.

use crate::components::CompVar;
use crate::solver::Network;

/// Thermodynamic dead-state (reference environment) used for exergy analysis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReferenceState {
    /// Reference temperature, K.
    pub t0: f64,
    /// Reference pressure, Pa.
    pub p0: f64,
}

impl ReferenceState {
    /// Create a new reference state from temperature (K) and pressure (Pa).
    pub fn new(t0: f64, p0: f64) -> Self {
        Self { t0, p0 }
    }
}

impl Default for ReferenceState {
    fn default() -> Self {
        Self {
            t0: 298.15,
            p0: 101_325.0,
        }
    }
}

/// Physical exergy results for a single fluid connection.
#[derive(Debug, Clone, PartialEq)]
pub struct ConnectionExergy {
    /// Connection label.
    pub label: String,
    /// Specific physical exergy, J/kg: `e_ph = (h - h0) - T0 * (s - s0)`.
    pub e_ph: f64,
    /// Physical exergy flow rate, W: `E_dot_ph = m * e_ph`.
    pub e_dot_ph: f64,
}

/// Exergy destruction and efficiency for a single component.
#[derive(Debug, Clone, PartialEq)]
pub struct ComponentExergy {
    /// Component label.
    pub label: String,
    /// Component type name (e.g. `"Pump"`, `"Source"`, `"Sink"`).
    pub kind: String,
    /// Exergy destruction rate, W (`E_D = sum(E_in) - sum(E_out) + E_work_in`).
    pub e_d: f64,
    /// Exergetic (second-law) efficiency (dimensionless).
    pub epsilon: f64,
}

/// Complete exergy analysis report for a solved [`Network`].
#[derive(Debug, Clone, PartialEq)]
pub struct ExergyReport {
    /// Per-connection physical exergy results, in network connection order.
    pub connections: Vec<ConnectionExergy>,
    /// Per-component exergy destruction and efficiency, in network order.
    pub components: Vec<ComponentExergy>,
    /// Total exergy destruction across all internal components, W.
    pub total_destruction: f64,
}

/// Analyze physical exergy across all connections and components of `nw`.
///
/// For each connection, specific physical exergy is computed as
/// `e_ph = (h - h0) - T0 * (s - s0)` and the exergy flow rate as
/// `e_dot_ph = m * e_ph`, where `h0` and `s0` are evaluated at `ref_state`
/// via `nw.backend` (`h_pt`, `s_ph`, `t_ph`).
///
/// For each internal component, exergy destruction is evaluated as
/// `E_D = sum(E_in) - sum(E_out) + E_work_in`, where `E_work_in` is
/// [`CompVar::Power`] (`P > 0` entering the component, `P < 0` exiting).
/// Boundary components (`Source`, `Sink`) are reported with `e_d = 0.0` and
/// `epsilon = 1.0`.
pub fn analyze_exergy(nw: &Network, ref_state: ReferenceState) -> ExergyReport {
    let mut connections = Vec::with_capacity(nw.connections.len());

    for conn in &nw.connections {
        let base = conn.base();
        let m = base.m;
        let p = base.p;
        let h = base.h;

        let e_ph = if m.is_finite()
            && p.is_finite()
            && h.is_finite()
            && !base.fluid.is_empty()
        {
            let mut total_w = 0.0;
            let mut weighted_e = 0.0;
            let mut valid = true;

            for (fluid, &w) in base
                .fluid
                .fluids
                .iter()
                .zip(base.fluid.mass_fractions.iter())
            {
                if w <= 0.0 {
                    continue;
                }
                let Ok(_bundle) = nw.backend.t_ph(fluid, p, h) else {
                    valid = false;
                    break;
                };
                let Ok(h0) = nw.backend.h_pt(fluid, ref_state.p0, ref_state.t0) else {
                    valid = false;
                    break;
                };
                let Ok(s0) = nw.backend.s_ph(fluid, ref_state.p0, h0) else {
                    valid = false;
                    break;
                };
                let Ok(s) = nw.backend.s_ph(fluid, p, h) else {
                    valid = false;
                    break;
                };
                let e_i = (h - h0) - ref_state.t0 * (s - s0);
                weighted_e += w * e_i;
                total_w += w;
            }

            if valid && total_w > 0.0 {
                weighted_e / total_w
            } else {
                f64::NAN
            }
        } else {
            f64::NAN
        };

        let e_dot_ph = if e_ph.is_finite() && m.is_finite() {
            m * e_ph
        } else {
            f64::NAN
        };

        connections.push(ConnectionExergy {
            label: base.label.clone(),
            e_ph,
            e_dot_ph,
        });
    }

    let mut components = Vec::with_capacity(nw.components.len());
    let mut total_destruction = 0.0;

    for comp in &nw.components {
        let base = comp.base();
        let kind = comp.kind();

        if kind == "Source" || kind == "Sink" {
            components.push(ComponentExergy {
                label: base.label.clone(),
                kind: kind.to_string(),
                e_d: 0.0,
                epsilon: 1.0,
            });
            continue;
        }

        let e_in: f64 = base
            .inl
            .iter()
            .filter_map(|id| connections.get(id.0))
            .map(|c| c.e_dot_ph)
            .filter(|v| v.is_finite())
            .sum();

        let e_out: f64 = base
            .outl
            .iter()
            .filter_map(|id| connections.get(id.0))
            .map(|c| c.e_dot_ph)
            .filter(|v| v.is_finite())
            .sum();

        let p_val = comp.comp_var_value(CompVar::Power);
        let e_work_in = if p_val.is_finite() { p_val } else { 0.0 };

        let e_d = e_in - e_out + e_work_in;
        let epsilon = if e_work_in > 0.0 {
            if e_work_in.abs() > 1e-12 {
                (e_out - e_in) / e_work_in
            } else {
                0.0
            }
        } else if e_work_in < 0.0 {
            let fuel = e_in - e_out;
            if fuel.abs() > 1e-12 {
                (-e_work_in) / fuel
            } else {
                0.0
            }
        } else if e_in.abs() > 1e-12 {
            e_out / e_in
        } else {
            0.0
        };

        if e_d.is_finite() {
            total_destruction += e_d;
        }

        components.push(ComponentExergy {
            label: base.label.clone(),
            kind: kind.to_string(),
            e_d,
            epsilon,
        });
    }

    ExergyReport {
        connections,
        components,
        total_destruction,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::{CompId, Pump, Sink, Source};
    use crate::connections::{ConnId, Connection, ConnectionBase, Spec};
    use crate::data::FluidComposition;
    use crate::solver::Status;

    fn solved_source_pump_sink() -> Network {
        let mut nw = Network::new();
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let pu = nw.add_component(Pump::new(CompId(2), "pump"));

        nw.add_connection(Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (src, "out1".into()),
            (pu, "in1".into()),
        )));
        nw.add_connection(Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (pu, "out1".into()),
            (snk, "in1".into()),
        )));

        let h_in = nw.backend.h_pt("water", 1e5, 293.15).unwrap();
        let c = nw.connection_mut(ConnId(0));
        c.base_mut().m = 1.0;
        c.base_mut().p = 1e5;
        c.base_mut().h = h_in;
        c.base_mut().fluid = FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c.base_mut().spec = Spec {
            m: true,
            p: true,
            h: true,
            ..Spec::default()
        };

        let c = nw.connection_mut(ConnId(1));
        c.base_mut().p = 5e5;
        c.base_mut().fluid = FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        c.base_mut().spec = Spec {
            p: true,
            ..Spec::default()
        };

        if let Some(comp) = nw.components.iter_mut().find(|c| c.kind() == "Pump") {
            if let Some(pump) = comp.as_any_mut().downcast_mut::<Pump>() {
                pump.set_eta_s(0.8);
            }
        }

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);
        nw
    }

    #[test]
    fn source_pump_sink_exergy_flows_and_destruction() {
        let nw = solved_source_pump_sink();
        let report = analyze_exergy(&nw, ReferenceState::default());

        assert_eq!(report.connections.len(), 2);
        for conn in &report.connections {
            assert!(
                conn.e_ph.is_finite(),
                "specific exergy on {} must be finite",
                conn.label
            );
            assert!(
                conn.e_dot_ph.is_finite(),
                "exergy flow on {} must be finite",
                conn.label
            );
        }

        let pump = report
            .components
            .iter()
            .find(|c| c.kind == "Pump")
            .expect("pump component must be present");
        assert!(pump.e_d.is_finite());
        assert!(
            pump.e_d >= 0.0,
            "pump exergy destruction must be non-negative, got {}",
            pump.e_d
        );
        assert!(pump.epsilon > 0.0 && pump.epsilon <= 1.0);
        assert!((report.total_destruction - pump.e_d).abs() < 1e-9);
    }
}
