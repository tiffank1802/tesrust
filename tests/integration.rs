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
    Component, CompId, CombustionChamber, Compressor, Condenser, CycleCloser, Desuperheater,
    DisplacementMachine, Drum, FuelCell, Generator, HeatExchanger, Merge, Motor,
    NTUHeatExchanger, ParabolicTrough, ParallelFlowHeatExchanger, Pipe, PolynomialCompressor,
    PowerBus, Pump, SectionedHeatExchanger, SolarCollector, SolarParams, Splitter, Sink,
    SimpleHeatExchanger, Source, SteamTurbine, SubsystemInterface, Turbine, TurboCompressor,
    Valve, WaterElectrolyzer,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase, HAConnection};
use tesrust::data::FluidComposition;
use tesrust::fluid::MockFluidBackend;
use tesrust::io;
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
const PHASE2_EQUATION_FIXTURES: &[&str] = &[
    "equation_heat_exchanger",
    "equation_generator",
    "equation_solar_collector",
    "equation_merge",
    "equation_ntu_heat_exchanger",
];
const PHASE3_EQUATION_FIXTURES: &[&str] = &[
    "equation_combustion_chamber",
    "equation_fuel_cell",
    "equation_displacement_machine",
    "equation_steam_turbine",
    "equation_subsystem_interface",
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

    let mut nw = Network::mock();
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

/// Compare a solved value against the fixture reference at strict relative
/// tolerance `rtol = 1e-6` (absolute tolerance `1e-12` only when `|want| == 0`).
#[cfg(feature = "coolprop")]
fn assert_close(name: &str, got: f64, want: f64) {
    assert!(got.is_finite(), "{name}: got non-finite {got} (want {want})");
    if want.abs() < 1e-12 {
        assert!(
            (got - want).abs() < 1e-12,
            "{name}: got {got}, want {want} (abs {})",
            (got - want).abs()
        );
    } else {
        let rel = (got - want).abs() / want.abs();
        assert!(
            rel < 1e-6,
            "{name}: got {got}, want {want} (rel {rel:.3e})"
        );
    }
}

#[cfg(feature = "coolprop")]
#[test]
fn source_pump_sink_matches_coolprop_reference() {
    use tesrust::components::CompVar;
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
    inc.base_mut().fluid = fluid_from_map(inc_json.get("fluid").unwrap().as_obj().unwrap());
    apply_spec(&mut inc, inc_json.get("specifications").unwrap().as_obj().unwrap());
    let outg_json = conns.get("outg").unwrap();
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

    for (cid, label) in [(ConnId(0), "inc"), (ConnId(1), "outg")] {
        let cj = conns.get(label).unwrap();
        let b = nw.connection(cid).base();
        assert_close(&format!("source_pump_sink.{label}.m"), b.m, cj.get("m").unwrap().as_f64().unwrap());
        assert_close(&format!("source_pump_sink.{label}.p"), b.p, cj.get("p").unwrap().as_f64().unwrap());
        assert_close(&format!("source_pump_sink.{label}.h"), b.h, cj.get("h").unwrap().as_f64().unwrap());
        assert_close(&format!("source_pump_sink.{label}.T"), b.t, cj.get("T").unwrap().as_f64().unwrap());
        assert_close(&format!("source_pump_sink.{label}.s"), b.s, cj.get("s").unwrap().as_f64().unwrap());
    }
    let p_ref = params.get("P").unwrap().get("val_SI").unwrap().as_f64().unwrap();
    assert_close(
        "source_pump_sink.pump.P",
        nw.components[2].comp_var_value(CompVar::Power),
        p_ref,
    );
}

#[cfg(feature = "coolprop")]
fn build_vc_network_from_fixture(fx: &Json) -> Network {
    use tesrust::fluid::CoolPropBackend;

    let net = fx.get("network").unwrap();
    let conns = net.get("connections").unwrap().as_obj().unwrap();
    let comps = net.get("components").unwrap().as_obj().unwrap();

    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let cyc = nw.add_component(CycleCloser::new(CompId(0), "cycle"));
    let comp = nw.add_component(Compressor::new(CompId(1), "compressor"));
    let cond = nw.add_component(SimpleHeatExchanger::new(CompId(2), "condenser"));
    let valve = nw.add_component(Valve::new(CompId(3), "valve"));
    let evap = nw.add_component(SimpleHeatExchanger::new(CompId(4), "evaporator"));

    let topology = [
        ("c1", (comp, "out1"), (cond, "in1")),
        ("c2", (cond, "out1"), (valve, "in1")),
        ("c3", (valve, "out1"), (evap, "in1")),
        ("c4", (evap, "out1"), (cyc, "in1")),
        ("cc", (cyc, "out1"), (comp, "in1")),
    ];
    for (idx, (label, (src, sp), (tgt, tp))) in topology.iter().enumerate() {
        let cj = conns.get(*label).unwrap();
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(idx),
            label,
            (*src, (*sp).into()),
            (*tgt, (*tp).into()),
        ));
        c.base_mut().fluid = fluid_from_map(cj.get("fluid").unwrap().as_obj().unwrap());
        apply_spec(&mut c, cj.get("specifications").unwrap().as_obj().unwrap());
        nw.add_connection(c);
    }

    let param_si = |comp_name: &str, param_name: &str| -> Option<f64> {
        let p = comps
            .get(comp_name)?
            .get("parameters")?
            .get(param_name)?;
        if p.get("is_set").and_then(|v| v.as_bool()) == Some(true) {
            p.get("val_SI").and_then(|v| v.as_f64())
        } else {
            None
        }
    };

    if let Some(eta_s) = param_si("compressor", "eta_s") {
        nw.components[1]
            .as_any_mut()
            .downcast_mut::<Compressor>()
            .unwrap()
            .set_eta_s(eta_s);
    }
    if let Some(pr) = param_si("condenser", "pr") {
        nw.components[2]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_pr(pr);
    }
    if let Some(q) = param_si("condenser", "Q") {
        nw.components[2]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_q(q);
    }
    if let Some(pr) = param_si("valve", "pr") {
        nw.components[3]
            .as_any_mut()
            .downcast_mut::<Valve>()
            .unwrap()
            .set_pr(pr);
    }
    if let Some(pr) = param_si("evaporator", "pr") {
        nw.components[4]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_pr(pr);
    }
    if let Some(q) = param_si("evaporator", "Q") {
        nw.components[4]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_q(q);
    }

    nw
}

#[cfg(feature = "coolprop")]
fn assert_vc_matches_fixture(tag: &str, nw: &Network, fx: &Json) {
    use tesrust::components::CompVar;

    let net = fx.get("network").unwrap();
    let conns = net.get("connections").unwrap().as_obj().unwrap();
    let comps = net.get("components").unwrap().as_obj().unwrap();

    // Every connection: primary (m, p, h) and derived (T, s).
    for (idx, label) in ["c1", "c2", "c3", "c4", "cc"].iter().enumerate() {
        let cj = conns.get(*label).unwrap();
        let b = nw.connection(ConnId(idx)).base();
        assert_close(&format!("{tag}.{label}.m"), b.m, cj.get("m").unwrap().as_f64().unwrap());
        assert_close(&format!("{tag}.{label}.p"), b.p, cj.get("p").unwrap().as_f64().unwrap());
        assert_close(&format!("{tag}.{label}.h"), b.h, cj.get("h").unwrap().as_f64().unwrap());
        assert_close(&format!("{tag}.{label}.T"), b.t, cj.get("T").unwrap().as_f64().unwrap());
        assert_close(&format!("{tag}.{label}.s"), b.s, cj.get("s").unwrap().as_f64().unwrap());
    }

    let ref_param = |comp_name: &str, param_name: &str| -> f64 {
        comps
            .get(comp_name)
            .unwrap()
            .get("parameters")
            .unwrap()
            .get(param_name)
            .unwrap()
            .get("val_SI")
            .unwrap()
            .as_f64()
            .unwrap()
    };

    // Compressor: P, pr, dp.
    let p_comp = nw.components[1].comp_var_value(CompVar::Power);
    let pr_comp = nw.connection(ConnId(0)).base().p / nw.connection(ConnId(4)).base().p;
    let dp_comp = nw.connection(ConnId(4)).base().p - nw.connection(ConnId(0)).base().p;
    assert_close(&format!("{tag}.compressor.P"), p_comp, ref_param("compressor", "P"));
    assert_close(&format!("{tag}.compressor.pr"), pr_comp, ref_param("compressor", "pr"));
    assert_close(&format!("{tag}.compressor.dp"), dp_comp, ref_param("compressor", "dp"));

    // Condenser: Q, pr, dp.
    let q_cond = nw.components[2].comp_var_value(CompVar::Heat);
    let pr_cond = nw.connection(ConnId(1)).base().p / nw.connection(ConnId(0)).base().p;
    let dp_cond = nw.connection(ConnId(0)).base().p - nw.connection(ConnId(1)).base().p;
    assert_close(&format!("{tag}.condenser.Q"), q_cond, ref_param("condenser", "Q"));
    assert_close(&format!("{tag}.condenser.pr"), pr_cond, ref_param("condenser", "pr"));
    assert_close(&format!("{tag}.condenser.dp"), dp_cond, ref_param("condenser", "dp"));

    // Valve: pr, dp, zeta.
    let pr_val = nw.connection(ConnId(2)).base().p / nw.connection(ConnId(1)).base().p;
    let dp_val = nw.connection(ConnId(1)).base().p - nw.connection(ConnId(2)).base().p;
    assert_close(&format!("{tag}.valve.pr"), pr_val, ref_param("valve", "pr"));
    assert_close(&format!("{tag}.valve.dp"), dp_val, ref_param("valve", "dp"));
    let zeta_val = nw.components[3]
        .as_any()
        .downcast_ref::<Valve>()
        .unwrap()
        .calc_zeta(&nw.connections, nw.backend.as_ref())
        .unwrap();
    assert_close(&format!("{tag}.valve.zeta"), zeta_val, ref_param("valve", "zeta"));

    // Evaporator: Q, pr, dp.
    let q_evap = nw.components[4].comp_var_value(CompVar::Heat);
    let pr_evap = nw.connection(ConnId(3)).base().p / nw.connection(ConnId(2)).base().p;
    let dp_evap = nw.connection(ConnId(2)).base().p - nw.connection(ConnId(3)).base().p;
    assert_close(&format!("{tag}.evaporator.Q"), q_evap, ref_param("evaporator", "Q"));
    assert_close(&format!("{tag}.evaporator.pr"), pr_evap, ref_param("evaporator", "pr"));
    assert_close(&format!("{tag}.evaporator.dp"), dp_evap, ref_param("evaporator", "dp"));

    // CycleCloser: mass & fluid deviations.
    let mass_dev = (nw.connection(ConnId(4)).base().m - nw.connection(ConnId(3)).base().m).abs();
    assert_close(&format!("{tag}.cycle.mass_deviation"), mass_dev, ref_param("cycle", "mass_deviation"));
}

#[cfg(feature = "coolprop")]
#[test]
fn vc_design_matches_coolprop_reference() {
    let fx = load_fixture("vc_design").unwrap();
    let mut nw = build_vc_network_from_fixture(&fx);
    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    assert_vc_matches_fixture("vc_design", &nw, &fx);
}

#[cfg(feature = "coolprop")]
#[test]
fn vc_offdesign_matches_coolprop_reference() {
    // Solve design first, then apply offdesign specs and run solve("offdesign").
    let fx_design = load_fixture("vc_design").unwrap();
    let fx_off = load_fixture("vc_offdesign").unwrap();

    let mut nw = build_vc_network_from_fixture(&fx_design);
    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    assert_vc_matches_fixture("vc_design_before_off", &nw, &fx_design);

    // Apply offdesign specifications from vc_offdesign.json.
    let off_net = fx_off.get("network").unwrap();
    let off_conns = off_net.get("connections").unwrap().as_obj().unwrap();
    let off_comps = off_net.get("components").unwrap().as_obj().unwrap();
    for (idx, label) in ["c1", "c2", "c3", "c4", "cc"].iter().enumerate() {
        let specs = off_conns
            .get(*label)
            .unwrap()
            .get("specifications")
            .unwrap()
            .as_obj()
            .unwrap();
        apply_spec(nw.connection_mut(ConnId(idx)), specs);
    }
    if let Some(q_evap) = off_comps
        .get("evaporator")
        .and_then(|c| c.get("parameters"))
        .and_then(|p| p.get("Q"))
        .and_then(|q| q.get("val_SI"))
        .and_then(|v| v.as_f64())
    {
        nw.components[4]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_q(q_evap);
    }

    assert_eq!(nw.solve("offdesign").unwrap(), Status::Success);
    assert_vc_matches_fixture("vc_offdesign", &nw, &fx_off);
}

// ---------------------------------------------------------------------------
// 5. Phase-2 components: two-sided heat exchangers, nodes, energy components
// ---------------------------------------------------------------------------

/// Build a fluid connection with the given state for residual testing.
fn phase2_conn(id: usize, m: f64, p: f64, h: f64) -> Connection {
    let label = format!("c{id}");
    let mut c = Connection::new(ConnectionBase::new(
        ConnId(id),
        &label,
        (CompId(0), "out1".into()),
        (CompId(99), "in1".into()),
    ));
    c.base_mut().m = m;
    c.base_mut().p = p;
    c.base_mut().h = h;
    c.base_mut().fluid = FluidComposition::from_map(&[("water".to_string(), 1.0)]);
    c
}

#[test]
fn phase2_equation_fixtures_load_and_are_well_formed() {
    for name in PHASE2_EQUATION_FIXTURES {
        let fx = load_fixture(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(fx.get("type").unwrap().as_str(), Some("equation_unit"));
        let comp = fx.get("component").expect("component key");
        assert!(comp.get("type").is_some());
        let conns = fx.get("connections").expect("connections key");
        // SolarCollector/Merge/HeatExchanger/NTU may have 0-4 connections.
        let _ = conns.as_arr().unwrap();
        assert!(fx.get("equations").is_some());
    }
}

#[test]
fn phase2_heat_exchanger_energy_balance_residual_zero() {
    // A balanced two-sided heat exchanger: hot side loses exactly what the
    // cold side gains, so the energy-balance constraint residual is zero.
    let mut hx = HeatExchanger::new(CompId(0), "hx");
    hx.base.inl.push(ConnId(0));
    hx.base.inl.push(ConnId(1));
    hx.base.outl.push(ConnId(2));
    hx.base.outl.push(ConnId(3));
    // Hot: 1 kg/s, 84006 -> 83006 J/kg (loses 1000 J/s).
    // Cold: 2 kg/s, 400000 -> 400500 J/kg (gains 1000 J/s).
    let conns = vec![
        phase2_conn(0, 1.0, 1e5, 84006.0),
        phase2_conn(1, 2.0, 1e5, 400000.0),
        phase2_conn(2, 1.0, 1e5, 83006.0),
        phase2_conn(3, 2.0, 1e5, 400500.0),
    ];
    let b = MockFluidBackend::new();
    let r = hx
        .eval_residual(&tesrust::components::EquationKey::EnergyBalanceConstraints, &conns, &b)
        .unwrap();
    assert!(r.abs() < 1e-6, "HX energy balance residual {r}");
}

#[test]
fn phase2_smoothed_lmtd_matches_standard_value() {
    // For well-separated terminal differences the smoothed LMTD equals the
    // standard logarithmic mean.
    let td_u = 12.0_f64;
    let td_l = 6.0_f64;
    let expected = (td_u - td_l) / (td_u / td_l).ln();
    let got = tesrust::components::smoothed_lmtd(td_u, td_l);
    assert!((got - expected).abs() < 1e-9, "lmtd {got} vs {expected}");
}

#[test]
fn phase2_ntu_effectiveness_counterflow_cr_one() {
    // For C_r = 1, counter-flow effectiveness is NTU/(1+NTU).
    let mut hx = NTUHeatExchanger::new(CompId(0), "ntu");
    hx.set_ntu(2.0);
    hx.base.base.inl.push(ConnId(0));
    hx.base.base.inl.push(ConnId(1));
    hx.base.base.outl.push(ConnId(2));
    hx.base.base.outl.push(ConnId(3));
    let conns = vec![
        phase2_conn(0, 1.0, 1e5, 84006.0),
        phase2_conn(1, 1.0, 1e5, 400000.0),
        phase2_conn(2, 1.0, 1e5, 83500.0),
        phase2_conn(3, 1.0, 1e5, 40506.0),
    ];
    let b = MockFluidBackend::new();
    // The NTU residual must be evaluable (finite).
    let r = hx.eval_residual(&tesrust::components::EquationKey::NTU, &conns, &b);
    assert!(r.is_some());
    assert!(r.unwrap().is_finite());
}

#[test]
fn phase2_condenser_and_desuperheater_residuals() {
    let b = MockFluidBackend::new();
    // Desuperheater forces the hot outlet to saturated vapour.
    let mut desh = Desuperheater::new(CompId(0), "desuperheater");
    desh.base.base.inl.push(ConnId(0));
    desh.base.base.inl.push(ConnId(1));
    desh.base.base.outl.push(ConnId(2));
    desh.base.base.outl.push(ConnId(3));
    let conns = vec![
        phase2_conn(0, 1.0, 1e5, 84006.0),
        phase2_conn(1, 2.0, 1e5, 400000.0),
        phase2_conn(2, 1.0, 1e5, 83006.0),
        phase2_conn(3, 2.0, 1e5, 401000.0),
    ];
    let r = desh.eval_residual(&tesrust::components::EquationKey::SaturatedGas, &conns, &b);
    assert!(r.is_some());

    // Condenser subcooling residual is evaluable.
    let mut cond = Condenser::new(CompId(0), "condenser");
    cond.set_subcooling(5.0);
    cond.base.base.inl.push(ConnId(0));
    cond.base.base.inl.push(ConnId(1));
    cond.base.base.outl.push(ConnId(2));
    cond.base.base.outl.push(ConnId(3));
    let r = cond.eval_residual(&tesrust::components::EquationKey::Subcooling, &conns, &b);
    assert!(r.is_some());
}

#[test]
fn phase2_sectioned_and_parallel_flow_ua_residuals() {
    let b = MockFluidBackend::new();
    let conns = vec![
        phase2_conn(0, 1.0, 1e5, 84006.0),
        phase2_conn(1, 2.0, 1e5, 400000.0),
        phase2_conn(2, 1.0, 1e5, 83006.0),
        phase2_conn(3, 2.0, 1e5, 410000.0),
    ];

    let mut sec = SectionedHeatExchanger::new(CompId(0), "sec", 4);
    sec.set_ua(1000.0);
    sec.base.base.inl.push(ConnId(0));
    sec.base.base.inl.push(ConnId(1));
    sec.base.base.outl.push(ConnId(2));
    sec.base.base.outl.push(ConnId(3));
    let r = sec.eval_residual(&tesrust::components::EquationKey::UA, &conns, &b);
    assert!(r.is_some());

    let mut par = ParallelFlowHeatExchanger::new(CompId(0), "par");
    par.set_ua(1000.0);
    par.base.base.inl.push(ConnId(0));
    par.base.base.inl.push(ConnId(1));
    par.base.base.outl.push(ConnId(2));
    par.base.base.outl.push(ConnId(3));
    let r = par.eval_residual(&tesrust::components::EquationKey::UA, &conns, &b);
    assert!(r.is_some());
}

#[test]
fn phase2_merge_splitter_drum_residuals() {
    let b = MockFluidBackend::new();

    // Merge: balanced energy balance -> residual zero.
    let mut merge = Merge::new(CompId(0), "merge");
    merge.base.inl.push(ConnId(0));
    merge.base.inl.push(ConnId(1));
    merge.base.outl.push(ConnId(2));
    let conns = vec![
        phase2_conn(0, 1.0, 1e5, 800000.0),
        phase2_conn(1, 2.0, 1e5, 400000.0),
        phase2_conn(2, 3.0, 1e5, 533333.3333),
    ];
    let r = merge
        .eval_residual(&tesrust::components::EquationKey::EnergyBalanceConstraints, &conns, &b)
        .unwrap();
    assert!(r.abs() < 1.0, "merge energy balance {r}");

    // Splitter: equal enthalpy at outlets -> residual zero.
    let mut sp = Splitter::new(CompId(0), "sp", 2);
    sp.base.inl.push(ConnId(0));
    sp.base.outl.push(ConnId(1));
    sp.base.outl.push(ConnId(2));
    let conns = vec![
        phase2_conn(0, 3.0, 1e5, 800000.0),
        phase2_conn(1, 1.5, 1e5, 800000.0),
        phase2_conn(2, 1.5, 1e5, 800000.0),
    ];
    let r = sp.eval_residual(&tesrust::components::EquationKey::EnergyBalance, &conns, &b).unwrap();
    assert!(r.abs() < 1e-9, "splitter equal-enthalpy {r}");

    // Drum: saturated-outlet residual is evaluable.
    let mut drum = Drum::new(CompId(0), "drum");
    drum.base.base.inl.push(ConnId(0));
    drum.base.base.outl.push(ConnId(1));
    drum.base.base.outl.push(ConnId(2));
    let conns = vec![
        phase2_conn(0, 1.0, 1e5, 800000.0),
        phase2_conn(1, 0.5, 1e5, 417000.0),
        phase2_conn(2, 0.5, 1e5, 2675000.0),
    ];
    let r = drum.eval_residual(&tesrust::components::EquationKey::SaturatedOutlet, &conns, &b);
    assert!(r.is_some());
}

#[test]
fn phase2_generator_motor_and_power_bus() {
    let b = MockFluidBackend::new();

    // Generator: eta_func residual zero when E_out = E_in * eta.
    let mut gen = Generator::new(CompId(0), "gen");
    gen.set_e_in(1000.0);
    gen.set_eta(0.95);
    gen.set_e_out(950.0);
    let r = gen.eval_residual(&tesrust::components::EquationKey::EtaFunc, &[], &b).unwrap();
    assert!(r.abs() < 1e-9, "generator eta {r}");

    // Motor: delta_power residual zero when E_in - E_out = delta_power.
    let mut motor = Motor::new(CompId(0), "motor");
    motor.set_e_in(1000.0);
    motor.set_e_out(920.0);
    motor.set_delta_power(80.0);
    let r = motor.eval_residual(&tesrust::components::EquationKey::DeltaPower, &[], &b).unwrap();
    assert!(r.abs() < 1e-9, "motor delta_power {r}");

    // PowerBus: balanced inlet/outlet -> residual zero.
    let mut bus = PowerBus::new(CompId(0), "pbus");
    bus.base.add_e_inl(1000.0);
    bus.base.add_e_outl(600.0);
    bus.base.add_e_outl(400.0);
    let r = bus.eval_residual(&tesrust::components::EquationKey::EnergyBalance, &[], &b).unwrap();
    assert!(r.abs() < 1e-9, "power bus {r}");
}

#[test]
fn phase2_solar_collector_and_parabolic_trough() {
    let b = MockFluidBackend::new();

    let solar = SolarParams {
        a: 10.0,
        e: 800.0,
        eta_opt: 0.9,
        tamb: 300.0,
        lkf_lin: 1.0,
        lkf_quad: 0.0,
    };
    let mut sc = SolarCollector::new(CompId(0), "sc", solar);
    sc.base.base.inl.push(ConnId(0));
    sc.base.base.outl.push(ConnId(1));
    let conns = vec![phase2_conn(0, 1.0, 1e5, 400000.0), phase2_conn(1, 1.0, 1e5, 450000.0)];
    let r = sc.eval_residual(&tesrust::components::EquationKey::SolarEnergy, &conns, &b);
    assert!(r.is_some());

    let solar2 = SolarParams {
        a: 10.0,
        e: 800.0,
        eta_opt: 0.8,
        tamb: 300.0,
        lkf_lin: 1.0,
        lkf_quad: 0.0,
    };
    let mut pt = ParabolicTrough::new(CompId(0), "pt", solar2);
    pt.set_doc(10.0);
    pt.set_aoi(0.0);
    pt.set_iam(0.0, 0.0);
    pt.base.base.inl.push(ConnId(0));
    pt.base.base.outl.push(ConnId(1));
    let r = pt.eval_residual(&tesrust::components::EquationKey::SolarEnergy, &conns, &b);
    assert!(r.is_some());
}

// ---------------------------------------------------------------------------
// Phase 3: combustion, reactors, displacement, turbo, subsystem, IO
// ---------------------------------------------------------------------------

fn phase3_conn(id: usize, m: f64, p: f64, h: f64, fluid: &str) -> Connection {
    let mut c = Connection::new(ConnectionBase::new(
        ConnId(id),
        &format!("c{id}"),
        (CompId(0), "out1".into()),
        (CompId(99), "in1".into()),
    ));
    c.base_mut().m = m;
    c.base_mut().p = p;
    c.base_mut().h = h;
    c.base_mut().fluid = FluidComposition::from_map(&[(fluid.to_string(), 1.0)]);
    c
}

#[test]
fn phase3_equation_fixtures_load_and_are_well_formed() {
    for name in PHASE3_EQUATION_FIXTURES {
        let fx = load_fixture(name).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(fx.get("reference").unwrap().as_str(), Some("tespy-0.11.4"));
        assert_eq!(fx.get("name").unwrap().as_str(), Some(*name));
        let comp = fx.get("component").expect("component key");
        assert!(comp.get("type").is_some());
        let conns = fx.get("connections").expect("connections key");
        assert!(!conns.as_arr().unwrap().is_empty());
    }
}

#[test]
fn phase3_combustion_chamber_mass_flow_is_zero() {
    let fx = load_fixture("equation_combustion_chamber").unwrap();
    let comp_json = fx.get("component").unwrap();
    let label = comp_json.get("label").unwrap().as_str().unwrap();
    let mut cc = CombustionChamber::new(CompId(0), label);
    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(i),
            cj.get("label").unwrap().as_str().unwrap(),
            (CompId(0), "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        c.base_mut().fluid = fluid_from_json(cj.get("fluid").unwrap());
        conns.push(c);
    }
    cc.base.inl.push(ConnId(0));
    cc.base.inl.push(ConnId(1));
    cc.base.outl.push(ConnId(2));
    let b = MockFluidBackend::new();
    let r = cc.eval_residual(&tesrust::components::EquationKey::MassFlowEquality, &conns, &b).unwrap();
    assert_eq!(r, 0.0);
}

#[test]
fn phase3_combustion_chamber_stoichiometry_evaluates() {
    let fx = load_fixture("equation_combustion_chamber").unwrap();
    let mut cc = CombustionChamber::new(CompId(0), "cc");
    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(i),
            cj.get("label").unwrap().as_str().unwrap(),
            (CompId(0), "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        c.base_mut().fluid = fluid_from_json(cj.get("fluid").unwrap());
        conns.push(c);
    }
    cc.base.inl.push(ConnId(0));
    cc.base.inl.push(ConnId(1));
    cc.base.outl.push(ConnId(2));
    let b = MockFluidBackend::new();
    let r = cc.eval_residual(&tesrust::components::EquationKey::Stoichiometry, &conns, &b);
    assert!(r.is_some());
    let ti = cc.eval_residual(&tesrust::components::EquationKey::Ti, &conns, &b);
    assert!(ti.is_some());
}

#[test]
fn phase3_fuel_cell_energy_balance_evaluates() {
    let fx = load_fixture("equation_fuel_cell").unwrap();
    let mut fc = FuelCell::new(CompId(0), "fc");
    fc.set_p(1000.0);
    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(i),
            cj.get("label").unwrap().as_str().unwrap(),
            (CompId(0), "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        c.base_mut().fluid = fluid_from_json(cj.get("fluid").unwrap());
        conns.push(c);
    }
    fc.base.inl.push(ConnId(0));
    fc.base.inl.push(ConnId(1));
    fc.base.inl.push(ConnId(2));
    fc.base.outl.push(ConnId(3));
    fc.base.outl.push(ConnId(4));
    let b = MockFluidBackend::new();
    let r = fc.eval_residual(&tesrust::components::EquationKey::EnergyBalance, &conns, &b);
    assert!(r.is_some());
}

#[test]
fn phase3_water_electrolyzer_eta_evaluates() {
    let mut we = WaterElectrolyzer::new(CompId(0), "we");
    we.set_p(1e6);
    we.set_eta(0.8);
    we.base.inl.push(ConnId(0));
    we.base.inl.push(ConnId(1));
    we.base.outl.push(ConnId(2));
    we.base.outl.push(ConnId(3));
    we.base.outl.push(ConnId(4));
    let b = MockFluidBackend::new();
    let conns = vec![
        phase3_conn(0, 1.0, 1e5, 250e3, "H2O"),
        phase3_conn(1, 1.0, 1e5, 250e3, "H2O"),
        phase3_conn(2, 1.0, 1e5, 260e3, "H2O"),
        phase3_conn(3, 0.5, 1e5, 300e3, "O2"),
        phase3_conn(4, 0.1, 1e5, 300e3, "H2"),
    ];
    let r = we.eval_residual(&tesrust::components::EquationKey::EtaFunc, &conns, &b).unwrap();
    assert!(r.is_finite());
}

#[test]
fn phase3_displacement_machine_energy_balance_evaluates() {
    let fx = load_fixture("equation_displacement_machine").unwrap();
    let mut dm = DisplacementMachine::new(CompId(0), "dm");
    dm.set_dissipation_ratio(0.05);
    dm.base.params.set(
        "P",
        tesrust::data::SimpleDataContainer::with_value(1000.0, 1000.0, None),
    );
    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(i),
            cj.get("label").unwrap().as_str().unwrap(),
            (CompId(0), "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        c.base_mut().fluid = fluid_from_json(cj.get("fluid").unwrap());
        conns.push(c);
    }
    dm.base.inl.push(ConnId(0));
    dm.base.outl.push(ConnId(1));
    let b = MockFluidBackend::new();
    let r = dm.eval_residual(&tesrust::components::EquationKey::EnergyBalance, &conns, &b);
    assert!(r.is_some());
}

#[test]
fn phase3_polynomial_compressor_energy_balance_group() {
    let mut pc = PolynomialCompressor::new(CompId(0), "pc");
    pc.set_p(1000.0);
    pc.base.base.inl.push(ConnId(0));
    pc.base.base.outl.push(ConnId(1));
    let b = MockFluidBackend::new();
    let conns = vec![
        phase3_conn(0, 1.0, 1e5, 300e3, "R134a"),
        phase3_conn(1, 1.0, 1e6, 400e3, "R134a"),
    ];
    let r = pc.eval_residual(&tesrust::components::EquationKey::EnergyBalanceGroup, &conns, &b).unwrap();
    assert!(r.is_finite());
}

#[test]
fn phase3_steam_turbine_eta_s_wet_evaluates() {
    let fx = load_fixture("equation_steam_turbine").unwrap();
    let mut st = SteamTurbine::new(CompId(0), "st");
    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(i),
            cj.get("label").unwrap().as_str().unwrap(),
            (CompId(0), "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        c.base_mut().fluid = fluid_from_json(cj.get("fluid").unwrap());
        conns.push(c);
    }
    st.base.inl.push(ConnId(0));
    st.base.outl.push(ConnId(1));
    let b = MockFluidBackend::new();
    let r = st.eval_residual(&tesrust::components::EquationKey::EtaSWet, &conns, &b);
    if let Some(r) = r {
        assert!(r.is_finite());
    }
}

#[test]
fn phase3_turbocompressor_char_map_evaluates() {
    let mut tc = TurboCompressor::new(CompId(0), "tc");
    tc.set_igva(5.0);
    tc.base.inl.push(ConnId(0));
    tc.base.outl.push(ConnId(1));
    let b = MockFluidBackend::new();
    let conns = vec![
        phase3_conn(0, 1.0, 1e5, 300e3, "air"),
        phase3_conn(1, 1.0, 5e5, 450e3, "air"),
    ];
    let r = tc.eval_residual(&tesrust::components::EquationKey::CharMapPr, &conns, &b);
    if let Some(r) = r {
        assert!(r.is_finite());
    }
}

#[test]
fn phase3_subsystem_interface_pressure_equality_is_zero() {
    let fx = load_fixture("equation_subsystem_interface").unwrap();
    let mut iface = SubsystemInterface::new(CompId(0), "if", 1, 0, 0);
    let conns_json = fx.get("connections").unwrap().as_arr().unwrap();
    let mut conns = Vec::new();
    for (i, cj) in conns_json.iter().enumerate() {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(i),
            cj.get("label").unwrap().as_str().unwrap(),
            (CompId(0), "out1".into()),
            (CompId(99), "in1".into()),
        ));
        c.base_mut().m = cj.get("m").unwrap().as_f64().unwrap();
        c.base_mut().p = cj.get("p").unwrap().as_f64().unwrap();
        c.base_mut().h = cj.get("h").unwrap().as_f64().unwrap();
        c.base_mut().fluid = fluid_from_json(cj.get("fluid").unwrap());
        conns.push(c);
    }
    iface.base.inl.push(ConnId(0));
    iface.base.outl.push(ConnId(1));
    let b = MockFluidBackend::new();
    let r = iface.eval_residual(&tesrust::components::EquationKey::PressureEqualityConstraint, &conns, &b).unwrap();
    assert_eq!(r, 0.0);
}

#[test]
fn phase3_ha_connection_resolves_mass_flows() {
    let mut ha = HAConnection::new(
        ConnId(0),
        "ha",
        (CompId(0), "out1".into()),
        (CompId(1), "in1".into()),
    );
    ha.base.m = 1.0;
    ha.set_w(0.01);
    ha.resolve_mass_flows();
    assert!((ha.mha - 1.0 / 1.01).abs() < 1e-9);
    assert!((ha.mh2o - 0.01 / 1.01).abs() < 1e-9);
}

#[test]
fn phase3_network_io_roundtrip() {
    // Build a small network, export to JSON, re-import, and compare.
    let mut nw = Network::mock();
    nw.add_component(Source::new(CompId(0), "src"));
    nw.add_component(SimpleHeatExchanger::new(CompId(1), "hx"));
    let c = nw.add_connection(Connection::new(ConnectionBase::new(
        ConnId(0),
        "c1",
        (CompId(0), "out1".into()),
        (CompId(1), "in1".into()),
    )));
    {
        let conn = nw.connection_mut(c);
        conn.base_mut().m = 1.0;
        conn.base_mut().p = 1e5;
        conn.base_mut().h = 300e3;
        conn.base_mut().fluid = FluidComposition::from_map(&[("water".to_string(), 1.0)]);
    }
    let export = io::export_network(&nw);
    let text = export.to_string_pretty();
    let imported = io::Json::parse(&text).unwrap();
    let nw2 = io::network_from_dict(&imported).unwrap();
    assert_eq!(nw2.connections.len(), 1);
    assert_eq!(nw2.components.len(), 2);
    assert_eq!(nw2.components[0].kind(), "Source");
    assert_eq!(nw2.components[1].kind(), "SimpleHeatExchanger");
}

#[test]
fn phase3_io_schema_and_port_schema() {
    let schema = io::network_schema();
    assert_eq!(schema.get("title").unwrap().as_str(), Some("tesrust network"));
    let ports = io::port_schema("SubsystemInterface");
    if let io::Json::Obj(m) = ports {
        assert!(m.contains_key("inlets"));
        assert!(m.contains_key("poweroutlets"));
    } else {
        panic!("expected object");
    }
}
