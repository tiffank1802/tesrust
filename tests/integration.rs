//! Integration tests loading the TESPy reference fixtures from
//! `tools/fixtures/*.json`.
//!
//! These tests exercise the full fixture-loading path:
//! 1. Every fixture parses and has the expected structural shape.
//! 2. Equation-unit fixtures drive each component's structural residuals.
//! 3. The `source_pump_sink` network is built from its fixture and solved.
//! 4. Value comparison against the CoolProp reference (1e-6 relative) runs
//!    only when the `coolprop` feature is enabled and the library is linked.

mod common;
use common::{load_fixture, Json};

use tesrust::components::{
    Component, CompId, Compressor, CycleCloser, Pipe, Pump, SimpleHeatExchanger, Sink, Source,
    Turbine, Valve,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::MockFluidBackend;
use tesrust::solver::Network;
use tesrust::solver::Status;

/// All fixture file names.
const NETWORK_FIXTURES: &[&str] = &["source_pump_sink", "vc_design", "vc_offdesign"];
const EQUATION_FIXTURES: &[&str] = &[
    "equation_pump",
    "equation_compressor",
    "equation_turbine",
    "equation_valve",
    "equation_simple_heat_exchanger",
    "equation_pipe",
    "equation_cycle_closer",
];

// ---------------------------------------------------------------------------
// 1. Fixture loading / structural shape
// ---------------------------------------------------------------------------

#[test]
fn all_network_fixtures_load_and_are_well_formed() {
    for name in NETWORK_FIXTURES {
        let fx = load_fixture(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(fx.get("reference").unwrap().as_str(), Some("tespy-0.11.4"));
        assert_eq!(fx.get("name").unwrap().as_str(), Some(*name));
        assert_eq!(fx.get("status").unwrap().as_f64(), Some(0.0));
        let net = fx.get("network").expect("network key");
        let conns = net.get("connections").expect("connections key");
        assert!(!conns.as_obj().unwrap().is_empty());
        let comps = net.get("components").expect("components key");
        assert!(!comps.as_obj().unwrap().is_empty());
    }
}

#[test]
fn all_equation_fixtures_load_and_are_well_formed() {
    for name in EQUATION_FIXTURES {
        let fx = load_fixture(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(fx.get("type").unwrap().as_str(), Some("equation_unit"));
        let comp = fx.get("component").expect("component key");
        assert!(comp.get("type").is_some());
        let conns = fx.get("connections").expect("connections key");
        assert!(!conns.as_arr().unwrap().is_empty());
        assert!(fx.get("equations").is_some());
    }
}

// ---------------------------------------------------------------------------
// 2. Equation-unit fixtures: structural residuals (backend-independent)
// ---------------------------------------------------------------------------

/// Build a single component with the fixture's connections wired in, returning
/// the component and the connection list.
fn build_equation_component(fx: &Json) -> (Box<dyn Component>, Vec<Connection>, CompId) {
    let comp_json = fx.get("component").unwrap();
    let label = comp_json.get("label").unwrap().as_str().unwrap();
    let ctype = comp_json.get("type").unwrap().as_str().unwrap();
    let id = CompId(0);

    let comp: Box<dyn Component> = match ctype {
        "Pump" => Box::new(Pump::new(id, label)),
        "Compressor" => Box::new(Compressor::new(id, label)),
        "Turbine" => Box::new(Turbine::new(id, label)),
        "Valve" => Box::new(Valve::new(id, label)),
        "SimpleHeatExchanger" => Box::new(SimpleHeatExchanger::new(id, label)),
        "Pipe" => Box::new(Pipe::new(id, label)),
        "CycleCloser" => Box::new(CycleCloser::new(id, label)),
        other => panic!("unknown component type {other}"),
    };

    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let cid = ConnId(i);
        let mut c = Connection::new(ConnectionBase::new(
            cid,
            cj.get("label").unwrap().as_str().unwrap(),
            (id, "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        if let Some(fluid_obj) = cj.get("fluid") {
            c.base_mut().fluid = fluid_from_json(fluid_obj);
        }
        conns.push(c);
    }

    // Wire the component's inlet/outlet to the connections.
    let mut comp = comp;
    let n_in = comp.base().inl.len();
    let n_out = comp.base().outl.len();
    let _ = (n_in, n_out);
    // For a single-inlet/single-outlet component, wire inl[0]=conn0, outl[0]=conn1.
    if !conns.is_empty() {
        comp.base_mut().inl.push(ConnId(0));
    }
    if conns.len() > 1 {
        comp.base_mut().outl.push(ConnId(1));
    }
    (comp, conns, id)
}

fn fluid_from_json(obj: &Json) -> FluidComposition {
    let map = obj.as_obj().unwrap();
    let mut v: Vec<(String, f64)> = map
        .iter()
        .map(|(k, val)| (k.clone(), val.as_f64().unwrap_or(0.0)))
        .collect();
    v.sort_by(|a, b| a.0.cmp(&b.0));
    FluidComposition::from_map(&v)
}

#[test]
fn equation_fixtures_mass_flow_residual_is_zero() {
    // The mass-flow equality is a structural residual independent of the fluid
    // backend: with equal inlet/outlet mass flows it must be exactly zero.
    for name in EQUATION_FIXTURES {
        let fx = load_fixture(name).unwrap();
        let (comp, conns, _id) = build_equation_component(&fx);
        let backend = MockFluidBackend::new();
        let r = comp
            .eval_residual(&tesrust::components::EquationKey::MassFlowEquality, &conns, &backend);
        assert_eq!(r, Some(0.0), "mass-flow residual for {name} should be 0");
    }
}

#[test]
fn equation_fixtures_fluid_equality_is_zero() {
    // With identical fluid compositions on inlet and outlet, the fluid
    // equality residual is zero (backend-independent).
    for name in EQUATION_FIXTURES {
        let fx = load_fixture(name).unwrap();
        let (comp, conns, _id) = build_equation_component(&fx);
        let backend = MockFluidBackend::new();
        let r = comp
            .eval_residual(&tesrust::components::EquationKey::FluidEquality, &conns, &backend);
        assert_eq!(r, Some(0.0), "fluid residual for {name} should be 0");
    }
}

// ---------------------------------------------------------------------------
// 3. Network build + solve from source_pump_sink fixture
// ---------------------------------------------------------------------------

fn fluid_from_map(map: &std::collections::BTreeMap<String, Json>) -> FluidComposition {
    let mut v: Vec<(String, f64)> = map
        .iter()
        .map(|(k, val)| (k.clone(), val.as_f64().unwrap_or(0.0)))
        .collect();
    v.sort_by(|a, b| a.0.cmp(&b.0));
    FluidComposition::from_map(&v)
}

fn apply_spec(c: &mut Connection, specs: &std::collections::BTreeMap<String, Json>) {
    for (key, sj) in specs.iter() {
        let val_si = sj.get("val_SI").and_then(|v| v.as_f64()).unwrap_or(f64::NAN);
        match key.as_str() {
            "m" => c.set_m(val_si),
            "p" => c.set_p(val_si),
            "h" => c.set_h(val_si),
            "T" => c.set_t(val_si),
            "v" => c.set_v(val_si),
            "x" => c.set_x(val_si),
            _ => {}
        }
    }
}

#[test]
fn source_pump_sink_fixture_builds_and_solves() {
    let fx = load_fixture("source_pump_sink").unwrap();
    let net = fx.get("network").unwrap();
    let conns = net.get("connections").unwrap().as_obj().unwrap();
    let comps = net.get("components").unwrap().as_obj().unwrap();

    let mut nw = Network::new();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let snk = nw.add_component(Sink::new(CompId(1), "snk"));
    let pu_id = nw.add_component(Pump::new(CompId(2), "pump"));

    // inc: src.out1 -> pump.in1 ; outg: pump.out1 -> snk.in1
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "inc", (src, "out1".into()), (pu_id, "in1".into()),
    ));
    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "outg", (pu_id, "out1".into()), (snk, "in1".into()),
    ));

    // Apply fixture connection states + specs.
    let inc_json = conns.get("inc").unwrap();
    inc.base_mut().m = inc_json.get("m").unwrap().as_f64().unwrap();
    inc.base_mut().p = inc_json.get("p").unwrap().as_f64().unwrap();
    inc.base_mut().h = inc_json.get("h").unwrap().as_f64().unwrap();
    inc.base_mut().fluid = fluid_from_map(inc_json.get("fluid").unwrap().as_obj().unwrap());
    apply_spec(&mut inc, inc_json.get("specifications").unwrap().as_obj().unwrap());

    let outg_json = conns.get("outg").unwrap();
    outg.base_mut().m = outg_json.get("m").unwrap().as_f64().unwrap();
    outg.base_mut().p = outg_json.get("p").unwrap().as_f64().unwrap();
    outg.base_mut().h = outg_json.get("h").unwrap().as_f64().unwrap();
    outg.base_mut().fluid = fluid_from_map(outg_json.get("fluid").unwrap().as_obj().unwrap());
    apply_spec(&mut outg, outg_json.get("specifications").unwrap().as_obj().unwrap());

    nw.add_connection(inc);
    nw.add_connection(outg);

    // Apply the pump's eta_s from the fixture.
    let pump_json = comps.get("pump").unwrap();
    let params = pump_json.get("parameters").unwrap().as_obj().unwrap();
    if let Some(eta_s) = params.get("eta_s").and_then(|p| p.get("val_SI")).and_then(|v| v.as_f64()) {
        if let Some(comp) = nw.components.iter_mut().find(|c| c.kind() == "Pump") {
            if let Some(pump) = comp.as_any_mut().downcast_mut::<Pump>() {
                pump.set_eta_s(eta_s);
            }
        }
    }

    let status = nw.solve("design").unwrap();
    assert_eq!(status, Status::Success);

    // The outlet enthalpy must be above the inlet (pump adds energy).
    let out = nw.connection(ConnId(1));
    let in_h = nw.connection(ConnId(0)).base().h;
    assert!(out.base().h > in_h);
}

// ---------------------------------------------------------------------------
// 4. CoolProp value comparison (gated behind the coolprop feature)
// ---------------------------------------------------------------------------

/// Compare a solved connection value against the fixture reference at 1e-6
/// relative tolerance.
#[cfg(feature = "coolprop")]
fn assert_close(name: &str, got: f64, want: f64) {
    let rel = ((got - want).abs() / want.abs().max(1.0)).abs();
    assert!(
        rel < 1e-6,
        "{name}: got {got}, want {want} (rel {rel})"
    );
}

#[cfg(feature = "coolprop")]
#[test]
fn source_pump_sink_matches_coolprop_reference() {
    use tesrust::fluid::CoolPropBackend;

    let fx = load_fixture("source_pump_sink").unwrap();
    let net = fx.get("network").unwrap();
    let conns = net.get("connections").unwrap().as_obj().unwrap();
    let comps = net.get("components").unwrap().as_obj().unwrap();

    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let snk = nw.add_component(Sink::new(CompId(1), "snk"));
    let pu_id = nw.add_component(Pump::new(CompId(2), "pump"));

    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "inc", (src, "out1".into()), (pu_id, "in1".into()),
    ));
    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "outg", (pu_id, "out1".into()), (snk, "in1".into()),
    ));
    let inc_json = conns.get("inc").unwrap();
    inc.base_mut().m = inc_json.get("m").unwrap().as_f64().unwrap();
    inc.base_mut().p = inc_json.get("p").unwrap().as_f64().unwrap();
    inc.base_mut().fluid = fluid_from_map(inc_json.get("fluid").unwrap().as_obj().unwrap());
    apply_spec(&mut inc, inc_json.get("specifications").unwrap().as_obj().unwrap());
    let outg_json = conns.get("outg").unwrap();
    outg.base_mut().p = outg_json.get("p").unwrap().as_f64().unwrap();
    outg.base_mut().fluid = fluid_from_map(outg_json.get("fluid").unwrap().as_obj().unwrap());
    apply_spec(&mut outg, outg_json.get("specifications").unwrap().as_obj().unwrap());
    nw.add_connection(inc);
    nw.add_connection(outg);

    let pump_json = comps.get("pump").unwrap();
    let params = pump_json.get("parameters").unwrap().as_obj().unwrap();
    if let Some(eta_s) = params.get("eta_s").and_then(|p| p.get("val_SI")).and_then(|v| v.as_f64()) {
        if let Some(comp) = nw.components.iter_mut().find(|c| c.kind() == "Pump") {
            if let Some(pump) = comp.as_any_mut().downcast_mut::<Pump>() {
                pump.set_eta_s(eta_s);
            }
        }
    }

    let status = nw.solve("design").unwrap();
    assert_eq!(status, Status::Success);

    let out = nw.connection(ConnId(1));
    assert_close("outlet h", out.base().h, outg_json.get("h").unwrap().as_f64().unwrap());
    assert_close("outlet p", out.base().p, outg_json.get("p").unwrap().as_f64().unwrap());
}
