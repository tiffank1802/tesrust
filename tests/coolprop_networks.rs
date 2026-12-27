//! Integration tests for solver determination checks, port wiring,
//! post-processing `calc_results`, `Ref` with quantities,
//! `UserDefinedEquation`, and end-to-end CoolProp networks.

use tesrust::components::{
    CompId, Pump, Sink, Source, UserDefinedEquation,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase, Ref};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};
use tesrust::units::Quantity;

#[test]
fn network_reports_under_determined_status() {
    let mut nw = Network::mock();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let snk = nw.add_component(Sink::new(CompId(2), "snk"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0),
        "inc",
        (src, "out1".into()),
        (pu, "in1".into()),
    ));
    // Missing p and T/h -> under-determined
    inc.set_m(1.0);
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1),
        "outg",
        (pu, "out1".into()),
        (snk, "in1".into()),
    ));
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<Pump>()
        .unwrap()
        .set_eta_s(0.8);

    let status = nw.solve("design").unwrap();
    assert_eq!(status, Status::UnderDetermined);
}

#[test]
fn network_reports_over_determined_status() {
    let mut nw = Network::mock();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let snk = nw.add_component(Sink::new(CompId(2), "snk"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0),
        "inc",
        (src, "out1".into()),
        (pu, "in1".into()),
    ));
    inc.set_m(1.0);
    inc.set_p(100_000.0);
    inc.set_t(293.15);
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1),
        "outg",
        (pu, "out1".into()),
        (snk, "in1".into()),
    ));
    // Both m and p and h fixed -> over-determined
    outg.set_m(1.0);
    outg.set_p(500_000.0);
    outg.set_h(90_000.0);
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<Pump>()
        .unwrap()
        .set_eta_s(0.8);

    let status = nw.solve("design").unwrap();
    assert_eq!(status, Status::OverDetermined);
}

#[test]
fn network_solve_is_idempotent_and_populates_calc_results() {
    let mut nw = Network::mock();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let snk = nw.add_component(Sink::new(CompId(2), "snk"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0),
        "inc",
        (src, "out1".into()),
        (pu, "in1".into()),
    ));
    inc.set_m(1.0);
    inc.set_p(100_000.0);
    inc.set_t(293.15);
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1),
        "outg",
        (pu, "out1".into()),
        (snk, "in1".into()),
    ));
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    // Use Ref with Quantity::Pressure: outg.p = 5 * inc.p
    nw.add_ref(ConnId(1), Ref::with_quantity(ConnId(0), Quantity::Pressure, 5.0, 0.0));
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<Pump>()
        .unwrap()
        .set_eta_s(0.8);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    assert_eq!(nw.solve("design").unwrap(), Status::Success);

    // Port list must not have duplicates after 2 solves.
    assert_eq!(nw.components[1].base().inl.len(), 1);
    assert_eq!(nw.components[1].base().outl.len(), 1);

    // Ref resolved pressure and calc_results populated derived properties.
    let out = nw.connection(ConnId(1)).base();
    assert!((out.p - 500_000.0).abs() < 1e-6);
    assert!(out.t.is_finite());
    assert!(out.s.is_finite());
    assert!(out.v.is_finite());
    assert!(out.vol.is_finite());
}

#[test]
fn user_defined_equation_solves_inside_network() {
    let mut nw = Network::mock();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let snk = nw.add_component(Sink::new(CompId(2), "snk"));

    // Custom constraint: p_out - 4 * p_in = 0
    let ude = UserDefinedEquation::new(
        CompId(3),
        "pr_4",
        "pr_4_eq",
        vec![ConnId(0), ConnId(1)],
        vec![(ConnId(0), Quantity::Pressure), (ConnId(1), Quantity::Pressure)],
        |conns: &[Connection], _| conns[1].base().p - 4.0 * conns[0].base().p,
    );
    nw.add_component(ude);

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0),
        "inc",
        (src, "out1".into()),
        (pu, "in1".into()),
    ));
    inc.set_m(1.0);
    inc.set_p(100_000.0);
    inc.set_t(293.15);
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1),
        "outg",
        (pu, "out1".into()),
        (snk, "in1".into()),
    ));
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<Pump>()
        .unwrap()
        .set_eta_s(0.8);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let p_out = nw.connection(ConnId(1)).base().p;
    assert!((p_out - 400_000.0).abs() < 1e-3, "got p_out={p_out}");
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_ejector_models_satisfy_second_law() {
    use tesrust::components::Ejector;
    use tesrust::fluid::{CoolPropBackend, FluidBackend};

    let backend = CoolPropBackend::new();
    let p_m = 500_000.0;
    let p_s = 100_000.0;
    let h_m = backend.h_pt("water", p_m, 473.15).unwrap();
    let h_s = backend.h_pt("water", p_s, 393.15).unwrap();
    let w = 0.4;
    let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c_m = Connection::new(ConnectionBase::new(
        ConnId(0), "motive", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
    ));
    c_m.set_m(1.0);
    c_m.set_p(p_m);
    c_m.set_h(h_m);
    c_m.base_mut().fluid = fl.clone();

    let mut c_s = Connection::new(ConnectionBase::new(
        ConnId(1), "suction", (CompId(1), "out1".into()), (CompId(2), "in2".into()),
    ));
    c_s.set_m(w);
    c_s.set_p(p_s);
    c_s.set_h(h_s);
    c_s.base_mut().fluid = fl.clone();

    let mut c_o = Connection::new(ConnectionBase::new(
        ConnId(2), "discharge", (CompId(2), "out1".into()), (CompId(3), "in1".into()),
    ));
    c_o.set_m(1.0 + w);
    c_o.set_p(200_000.0);
    c_o.set_h((h_m + w * h_s) / (1.0 + w));
    c_o.base_mut().fluid = fl;

    let conns = [c_m, c_s, c_o];
    for mut ej in [
        Ejector::hem(CompId(2), "hem", 0.85, 0.85, 0.85),
        Ejector::elbel(CompId(2), "elbel", 0.25),
        Ejector::keenan_huang(CompId(2), "kh", 0.85, 0.85, 0.85, 1.33),
    ] {
        ej.base.inl = vec![ConnId(0), ConnId(1)];
        ej.base.outl = vec![ConnId(2)];
        let pt = ej.operating_point(&conns, &backend).unwrap();
        assert!(pt.p_out > p_s && pt.p_out < p_m);
        assert!(pt.second_law_ok);
    }
}

#[test]
fn design_to_offdesign_and_structural_report() {
    let mut nw = Network::mock();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let snk = nw.add_component(Sink::new(CompId(2), "snk"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "inc", (src, "out1".into()), (pu, "in1".into()),
    ));
    inc.set_m(1.0);
    inc.set_p(100_000.0);
    inc.set_t(293.15);
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "outg", (pu, "out1".into()), (snk, "in1".into()),
    ));
    outg.set_p(500_000.0);
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<Pump>()
        .unwrap()
        .set_eta_s(0.8);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let report = nw.structural_report().unwrap();
    assert!(report.contains("DM blocks"));

    // Offdesign: increase discharge pressure and mass flow
    nw.connection_mut(ConnId(0)).set_m(1.5);
    nw.connection_mut(ConnId(1)).set_p(800_000.0);
    assert_eq!(nw.solve("offdesign").unwrap(), Status::Success);
    assert!((nw.connection(ConnId(1)).base().m - 1.5).abs() < 1e-6);
    assert!((nw.connection(ConnId(1)).base().p - 800_000.0).abs() < 1e-6);
}

#[test]
fn default_characteristic_curves_load() {
    use tesrust::characteristics::{load_default_char_line, load_default_char_map};
    let pump = load_default_char_line("Pump", "eta_s_char").unwrap();
    let comp = load_default_char_line("Compressor", "eta_s_char").unwrap();
    let hx = load_default_char_line("HeatExchanger", "kA_char").unwrap();
    assert!((pump.evaluate(1.0).unwrap() - 1.0).abs() < 1e-12);
    assert!((comp.evaluate(1.0).unwrap() - 1.0).abs() < 1e-12);
    assert!((hx.evaluate(1.0).unwrap() - 1.0).abs() < 1e-12);

    let map_eta = load_default_char_map("TurboCompressor", "char_map_eta_s").unwrap();
    let map_pr = load_default_char_map("TurboCompressor", "char_map_pr").unwrap();
    assert!((map_eta.evaluate(1.0, 1.0).unwrap() - 1.0).abs() < 1e-12);
    assert!((map_pr.evaluate(1.0, 1.0).unwrap() - 1.0).abs() < 1e-12);
    assert!(load_default_char_map("Unknown", "char_map_pr").is_none());
}

#[test]
fn network_stores_and_wires_power_heat_and_ha_connections() {
    use tesrust::components::{HeatBus, PowerBus};
    use tesrust::connections::{HAConnection, HeatConnection, PowerConnection};

    let mut nw = Network::mock();
    let pb = nw.add_component(PowerBus::new(CompId(0), "pbus"));
    let hb = nw.add_component(HeatBus::new(CompId(1), "hbus"));

    let mut pc = PowerConnection::new(ConnId(0), "p1", (pb, "power_out1".into()), (pb, "power_in1".into()));
    pc.set_e(10_000.0);
    nw.add_power_connection(pc);

    let mut hc = HeatConnection::new(ConnId(0), "h1", (hb, "heat_out1".into()), (hb, "heat_in1".into()));
    hc.set_e(5_000.0);
    nw.add_heat_connection(hc);

    let ha = HAConnection::new(ConnId(0), "ha1", (pb, "out1".into()), (hb, "in1".into()));
    nw.add_ha_connection(ha);

    nw.check_topology().unwrap();
    assert_eq!(nw.components[0].base().power_outl.len(), 1);
    assert_eq!(nw.components[0].base().power_inl.len(), 1);
    assert_eq!(nw.components[1].base().heat_outl.len(), 1);
    assert_eq!(nw.components[1].base().heat_inl.len(), 1);
    assert_eq!(nw.ha_connections.len(), 1);
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_two_sided_heat_exchanger_and_merge_residuals() {
    use tesrust::components::{Component, EquationKey, HeatExchanger, Merge};
    use tesrust::fluid::{CoolPropBackend, FluidBackend};

    let backend = CoolPropBackend::new();
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    // Two-sided counterflow HX with CoolProp enthalpies
    let h_hot_in = backend.h_pt("water", 200_000.0, 363.15).unwrap(); // 90 C
    let h_hot_out = backend.h_pt("water", 200_000.0, 333.15).unwrap(); // 60 C
    let q = 1.0 * (h_hot_in - h_hot_out);
    let h_cold_in = backend.h_pt("water", 200_000.0, 293.15).unwrap(); // 20 C
    let h_cold_out = h_cold_in + q / 2.0;

    let mk = |id, m, p, h| {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id), "c", (CompId(0), "out1".into()), (CompId(1), "in1".into()),
        ));
        c.set_m(m);
        c.set_p(p);
        c.set_h(h);
        c.base_mut().fluid = water.clone();
        c
    };

    let mut hx = HeatExchanger::new(CompId(0), "hx");
    hx.base.inl = vec![ConnId(0), ConnId(2)];
    hx.base.outl = vec![ConnId(1), ConnId(3)];
    let hx_conns = [
        mk(0, 1.0, 200_000.0, h_hot_in),
        mk(1, 1.0, 200_000.0, h_hot_out),
        mk(2, 2.0, 200_000.0, h_cold_in),
        mk(3, 2.0, 200_000.0, h_cold_out),
    ];
    let r_hx = hx
        .eval_residual(&EquationKey::EnergyBalanceConstraints, &hx_conns, &backend)
        .unwrap();
    assert!(r_hx.abs() < 1e-6, "HX residual={r_hx}");

    // Merge with CoolProp states
    let mut mg = Merge::new(CompId(0), "merge");
    mg.base.inl = vec![ConnId(0), ConnId(1)];
    mg.base.outl = vec![ConnId(2)];
    let h_mix = (1.0 * h_hot_in + 2.0 * h_cold_in) / 3.0;
    let mg_conns = [
        mk(0, 1.0, 200_000.0, h_hot_in),
        mk(1, 2.0, 200_000.0, h_cold_in),
        mk(2, 3.0, 200_000.0, h_mix),
    ];
    assert!(
        mg.eval_residual(&EquationKey::FluidBalance, &mg_conns, &backend)
            .unwrap()
            .abs()
            < 1e-9
    );
    assert!(
        mg.eval_residual(&EquationKey::EnergyBalanceConstraints, &mg_conns, &backend)
            .unwrap()
            .abs()
            < 1e-6
    );
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_rankine_open_chain_solves_end_to_end() {
    use tesrust::components::{CompVar, Pipe, SimpleHeatExchanger, Turbine};
    use tesrust::fluid::CoolPropBackend;

    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let sg = nw.add_component(SimpleHeatExchanger::new(CompId(2), "boiler"));
    let pipe = nw.add_component(Pipe::new(CompId(3), "steam_line"));
    let tb = nw.add_component(Turbine::new(CompId(4), "turbine"));
    let snk = nw.add_component(Sink::new(CompId(5), "snk"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (src, "out1".into()), (pu, "in1".into())));
    c0.set_m(2.0);
    c0.set_p(100_000.0);
    c0.set_t(313.15); // 40 C
    c0.base_mut().fluid = water.clone();

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (pu, "out1".into()), (sg, "in1".into())));
    c1.set_p(5_000_000.0); // 50 bar
    c1.base_mut().fluid = water.clone();

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (sg, "out1".into()), (pipe, "in1".into())));
    c2.set_t(773.15); // 500 C
    c2.base_mut().fluid = water.clone();

    let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (pipe, "out1".into()), (tb, "in1".into())));
    c3.base_mut().fluid = water.clone();

    let mut c4 = Connection::new(ConnectionBase::new(ConnId(4), "c4", (tb, "out1".into()), (snk, "in1".into())));
    c4.set_p(100_000.0); // 1 bar
    c4.base_mut().fluid = water;

    for c in [c0, c1, c2, c3, c4] {
        nw.add_connection(c);
    }

    nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
    nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
    let p = nw.components[3].as_any_mut().downcast_mut::<Pipe>().unwrap();
    p.set_pr(0.98);
    p.set_q(-10_000.0); // 10 kW heat loss in steam line
    nw.components[4].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);

    let p_pump = nw.components[1].comp_var_value(CompVar::Power);
    let q_in = nw.components[2].comp_var_value(CompVar::Heat);
    let p_turb = nw.components[4].comp_var_value(CompVar::Power);
    assert!(p_pump > 0.0 && q_in > 0.0 && p_turb < 0.0);

    // Overall first-law check: m * (h4 - h0) == P_pump + Q_in + Q_pipe + P_turb
    let h0 = nw.connection(ConnId(0)).base().h;
    let h4 = nw.connection(ConnId(4)).base().h;
    let balance = 2.0 * (h4 - h0) - (p_pump + q_in - 10_000.0 + p_turb);
    assert!(balance.abs() < 1e-3, "energy balance residual = {balance}");
    // Derived properties populated
    assert!(nw.connection(ConnId(3)).base().t.is_finite());
    assert!(nw.connection(ConnId(4)).base().s.is_finite());
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_compressor_pipe_valve_chain_solves() {
    use tesrust::components::{Compressor, Pipe, Valve};
    use tesrust::fluid::CoolPropBackend;

    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let comp = nw.add_component(Compressor::new(CompId(1), "comp"));
    let pipe = nw.add_component(Pipe::new(CompId(2), "pipe"));
    let valve = nw.add_component(Valve::new(CompId(3), "valve"));
    let snk = nw.add_component(Sink::new(CompId(4), "snk"));

    let r134a = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (src, "out1".into()), (comp, "in1".into())));
    c0.set_m(0.05);
    c0.set_p(350_000.0);
    c0.set_t(283.15);
    c0.base_mut().fluid = r134a.clone();

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (comp, "out1".into()), (pipe, "in1".into())));
    c1.set_p(1_200_000.0);
    c1.base_mut().fluid = r134a.clone();

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (pipe, "out1".into()), (valve, "in1".into())));
    c2.base_mut().fluid = r134a.clone();

    let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (valve, "out1".into()), (snk, "in1".into())));
    c3.base_mut().fluid = r134a;

    for c in [c0, c1, c2, c3] {
        nw.add_connection(c);
    }

    nw.components[1].as_any_mut().downcast_mut::<Compressor>().unwrap().set_eta_s(0.80);
    let p = nw.components[2].as_any_mut().downcast_mut::<Pipe>().unwrap();
    p.set_pr(0.98);
    p.set_q(-1_500.0); // condenser-like cooling
    nw.components[3].as_any_mut().downcast_mut::<Valve>().unwrap().set_pr(0.30);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    // Isenthalpic valve check
    let h2 = nw.connection(ConnId(2)).base().h;
    let h3 = nw.connection(ConnId(3)).base().h;
    assert!((h3 - h2).abs() < 1e-6);
    // Pressure ratios propagated exactly
    assert!((nw.connection(ConnId(2)).base().p - 1_176_000.0).abs() < 1e-3);
    assert!((nw.connection(ConnId(3)).base().p - 352_800.0).abs() < 1e-3);
}

#[test]
fn if97_and_incompressible_backends_solve_networks_end_to_end() {
    use tesrust::components::{CompVar, SimpleHeatExchanger};
    use tesrust::fluid::{IF97Backend, IncompressibleBackend};

    // 1. Pure-Rust IAPWS-IF97 water pump network (1 -> 30 bar, 27 C)
    let mut nw_if97 = Network::with_backend(Box::new(IF97Backend::new()));
    let s0 = nw_if97.add_component(Source::new(CompId(0), "src"));
    let p0 = nw_if97.add_component(Pump::new(CompId(1), "pump"));
    let k0 = nw_if97.add_component(Sink::new(CompId(2), "snk"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (s0, "out1".into()), (p0, "in1".into())));
    c0.set_m(1.0); c0.set_p(100_000.0); c0.set_t(300.0); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (p0, "out1".into()), (k0, "in1".into())));
    c1.set_p(3_000_000.0); c1.base_mut().fluid = water;
    nw_if97.add_connection(c0);
    nw_if97.add_connection(c1);
    nw_if97.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);

    assert_eq!(nw_if97.solve("design").unwrap(), Status::Success);
    let power_if97 = nw_if97.components[1].comp_var_value(CompVar::Power);
    assert!(power_if97 > 3_500.0 && power_if97 < 3_800.0, "IF97 pump P={power_if97}");

    // 2. Incompressible MEG-40% glycol pump + heater network
    let mut nw_gly = Network::with_backend(Box::new(IncompressibleBackend::new()));
    let sg = nw_gly.add_component(Source::new(CompId(0), "src"));
    let pg = nw_gly.add_component(Pump::new(CompId(1), "pump"));
    let hg = nw_gly.add_component(SimpleHeatExchanger::new(CompId(2), "heater"));
    let kg = nw_gly.add_component(Sink::new(CompId(3), "snk"));
    let meg = FluidComposition::from_map(&[("MEG-40%".into(), 1.0)]);

    let mut g0 = Connection::new(ConnectionBase::new(ConnId(0), "g0", (sg, "out1".into()), (pg, "in1".into())));
    g0.set_m(2.0); g0.set_p(100_000.0); g0.set_t(283.15); g0.base_mut().fluid = meg.clone();
    let mut g1 = Connection::new(ConnectionBase::new(ConnId(1), "g1", (pg, "out1".into()), (hg, "in1".into())));
    g1.set_p(400_000.0); g1.base_mut().fluid = meg.clone();
    let mut g2 = Connection::new(ConnectionBase::new(ConnId(2), "g2", (hg, "out1".into()), (kg, "in1".into())));
    g2.base_mut().fluid = meg;
    nw_gly.add_connection(g0);
    nw_gly.add_connection(g1);
    nw_gly.add_connection(g2);
    nw_gly.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.75);
    let hx = nw_gly.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap();
    hx.set_pr(0.95);
    hx.set_q(20_000.0);

    assert_eq!(nw_gly.solve("design").unwrap(), Status::Success);
    assert!(nw_gly.connection(ConnId(2)).base().t > 285.0);
}

#[test]
fn parameter_fitting_calibrates_pump_efficiency_on_network() {
    use tesrust::fitting::fit_least_squares;
    use tesrust::fluid::IF97Backend;

    // Target: outlet enthalpy at true eta_s = 0.72 on IF97 water pump (1 -> 20 bar)
    let eval_h_out = |eta: f64| -> f64 {
        let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
        let s = nw.add_component(Source::new(CompId(0), "src"));
        let p = nw.add_component(Pump::new(CompId(1), "pump"));
        let k = nw.add_component(Sink::new(CompId(2), "snk"));
        let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
        let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (s, "out1".into()), (p, "in1".into())));
        c0.set_m(1.0); c0.set_p(100_000.0); c0.set_t(300.0); c0.base_mut().fluid = fl.clone();
        let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (p, "out1".into()), (k, "in1".into())));
        c1.set_p(2_000_000.0); c1.base_mut().fluid = fl;
        nw.add_connection(c0);
        nw.add_connection(c1);
        nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(eta);
        nw.solve("design").unwrap();
        nw.connection(ConnId(1)).base().h
    };

    let h_target = eval_h_out(0.72);
    let fit = fit_least_squares(
        &[0.85],
        &[0.4],
        &[0.99],
        |x| vec![(eval_h_out(x[0]) - h_target) / 1e3],
        1e-8,
        200,
    );
    assert!((fit.params[0] - 0.72).abs() < 1e-3, "fitted eta_s={}", fit.params[0]);
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_exergy_and_if97_cross_check() {
    use tesrust::components::CompVar;
    use tesrust::exergy::{analyze_exergy, ReferenceState};
    use tesrust::fluid::{CoolPropBackend, IF97Backend};

    let mut nw_cp = Network::with_backend(Box::new(CoolPropBackend::new()));
    let s = nw_cp.add_component(Source::new(CompId(0), "src"));
    let p = nw_cp.add_component(Pump::new(CompId(1), "pump"));
    let k = nw_cp.add_component(Sink::new(CompId(2), "snk"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (s, "out1".into()), (p, "in1".into())));
    c0.set_m(1.0); c0.set_p(100_000.0); c0.set_t(300.0); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (p, "out1".into()), (k, "in1".into())));
    c1.set_p(3_000_000.0); c1.base_mut().fluid = water.clone();
    nw_cp.add_connection(c0);
    nw_cp.add_connection(c1);
    nw_cp.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);
    assert_eq!(nw_cp.solve("design").unwrap(), Status::Success);

    // Exergy report on real CoolProp network
    let ex = analyze_exergy(&nw_cp, ReferenceState::default());
    assert!(ex.total_destruction > 0.0);
    let pump_ex = ex.components.iter().find(|c| c.kind == "Pump").unwrap();
    assert!(pump_ex.epsilon > 0.7 && pump_ex.epsilon < 0.9);

    // Cross-check pure-Rust IF97 against CoolProp v8.1.0 on the exact same pump
    let mut nw_if97 = Network::with_backend(Box::new(IF97Backend::new()));
    let s2 = nw_if97.add_component(Source::new(CompId(0), "src"));
    let p2 = nw_if97.add_component(Pump::new(CompId(1), "pump"));
    let k2 = nw_if97.add_component(Sink::new(CompId(2), "snk"));
    let mut i0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (s2, "out1".into()), (p2, "in1".into())));
    i0.set_m(1.0); i0.set_p(100_000.0); i0.set_t(300.0); i0.base_mut().fluid = water.clone();
    let mut i1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (p2, "out1".into()), (k2, "in1".into())));
    i1.set_p(3_000_000.0); i1.base_mut().fluid = water;
    nw_if97.add_connection(i0);
    nw_if97.add_connection(i1);
    nw_if97.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);
    assert_eq!(nw_if97.solve("design").unwrap(), Status::Success);

    let p_cp = nw_cp.components[1].comp_var_value(CompVar::Power);
    let p_if97 = nw_if97.components[1].comp_var_value(CompVar::Power);
    let rel = (p_cp - p_if97).abs() / p_cp.abs();
    assert!(rel < 1e-4, "IF97 vs CoolProp pump power rel_err={rel} (cp={p_cp}, if97={p_if97})");
}

#[test]
fn power_connections_bus_motor_generator_and_pump_solve_end_to_end() {
    use tesrust::components::{CompVar, Generator, Motor, PowerBus, PowerSink, PowerSource};
    use tesrust::connections::PowerConnection;
    use tesrust::fluid::IF97Backend;

    // 1. Pure electrical network: PowerSource1(600W) + PowerSource2(400W) -> PowerBus -> Generator(0.95) -> PowerSink
    let mut nw_el = Network::mock();
    let ps1 = nw_el.add_component(PowerSource::new(CompId(0), "ps1"));
    let ps2 = nw_el.add_component(PowerSource::new(CompId(1), "ps2"));
    let bus = nw_el.add_component(PowerBus::new(CompId(2), "bus"));
    let gen = nw_el.add_component(Generator::new(CompId(3), "gen"));
    let snk = nw_el.add_component(PowerSink::new(CompId(4), "snk"));

    nw_el.components[0].as_any_mut().downcast_mut::<PowerSource>().unwrap().set_e(600.0);
    nw_el.components[1].as_any_mut().downcast_mut::<PowerSource>().unwrap().set_e(400.0);
    nw_el.components[3].as_any_mut().downcast_mut::<Generator>().unwrap().set_eta(0.95);

    nw_el.add_power_connection(PowerConnection::new(ConnId(0), "e1", (ps1, "power_out1".into()), (bus, "power_in1".into())));
    nw_el.add_power_connection(PowerConnection::new(ConnId(1), "e2", (ps2, "power_out1".into()), (bus, "power_in2".into())));
    nw_el.add_power_connection(PowerConnection::new(ConnId(2), "e3", (bus, "power_out1".into()), (gen, "power_in1".into())));
    nw_el.add_power_connection(PowerConnection::new(ConnId(3), "e4", (gen, "power_out1".into()), (snk, "power_in1".into())));

    assert_eq!(nw_el.solve("design").unwrap(), Status::Success);
    assert!((nw_el.power_connections[2].e() - 1000.0).abs() < 1e-6);
    assert!((nw_el.power_connections[3].e() - 950.0).abs() < 1e-6);
    let snk_e = nw_el.components[4].as_any().downcast_ref::<PowerSink>().unwrap().e;
    assert!((snk_e - 950.0).abs() < 1e-6);

    // 2. Coupled fluid + electrical network: PowerSource -> Motor(0.92) -> Pump (IF97 water)
    let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let pu = nw.add_component(Pump::new(CompId(1), "pump"));
    let fsnk = nw.add_component(Sink::new(CompId(2), "snk"));
    let psrc = nw.add_component(PowerSource::new(CompId(3), "grid"));
    let mot = nw.add_component(Motor::new(CompId(4), "motor"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (src, "out1".into()), (pu, "in1".into())));
    c0.set_m(1.0); c0.set_p(100_000.0); c0.set_t(300.0); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (pu, "out1".into()), (fsnk, "in1".into())));
    c1.set_p(3_000_000.0); c1.base_mut().fluid = water;
    nw.add_connection(c0);
    nw.add_connection(c1);

    nw.add_power_connection(PowerConnection::new(ConnId(0), "grid_to_mot", (psrc, "power_out1".into()), (mot, "power_in1".into())));
    nw.add_power_connection(PowerConnection::new(ConnId(1), "mot_to_pump", (mot, "power_out1".into()), (pu, "power_in1".into())));

    nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);
    nw.components[4].as_any_mut().downcast_mut::<Motor>().unwrap().set_eta(0.92);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let p_mech = nw.components[1].comp_var_value(CompVar::Power);
    let e_shaft = nw.power_connections[1].e();
    let e_grid = nw.power_connections[0].e();
    assert!((e_shaft - p_mech).abs() < 1e-4, "shaft={e_shaft}, mech={p_mech}");
    assert!((e_grid * 0.92 - e_shaft).abs() < 1e-4, "grid={e_grid}, shaft={e_shaft}");
}

#[test]
fn merge_free_fluid_composition_solves_end_to_end() {
    use tesrust::components::Merge;

    let mut nw = Network::mock();
    let s1 = nw.add_component(Source::new(CompId(0), "n2_src"));
    let s2 = nw.add_component(Source::new(CompId(1), "o2_src"));
    let mg = nw.add_component(Merge::new(CompId(2), "mixer"));
    let snk = nw.add_component(Sink::new(CompId(3), "snk"));

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in1", (s1, "out1".into()), (mg, "in1".into())));
    c0.set_m(3.0); c0.set_p(100_000.0); c0.set_h(300_000.0);
    c0.base_mut().fluid = FluidComposition::from_map(&[("N2".into(), 1.0), ("O2".into(), 0.0)]);

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "in2", (s2, "out1".into()), (mg, "in2".into())));
    c1.set_m(1.0); c1.set_p(100_000.0); c1.set_h(500_000.0);
    c1.base_mut().fluid = FluidComposition::from_map(&[("N2".into(), 0.0), ("O2".into(), 1.0)]);

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "out", (mg, "out1".into()), (snk, "in1".into())));
    c2.set_p(100_000.0);
    // Both mass fractions free (NaN) -> solved by Network::solve()
    c2.base_mut().fluid = FluidComposition::from_map(&[("N2".into(), f64::NAN), ("O2".into(), f64::NAN)]);

    nw.add_connection(c0);
    nw.add_connection(c1);
    nw.add_connection(c2);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let out = nw.connection(ConnId(2)).base();
    assert!((out.m - 4.0).abs() < 1e-9, "m_out={}", out.m);
    assert!((out.h - 350_000.0).abs() < 1e-6, "h_out={}", out.h);
    assert!((out.fluid.get(0).unwrap() - 0.75).abs() < 1e-9);
    assert!((out.fluid.get(1).unwrap() - 0.25).abs() < 1e-9);
}

#[test]
fn absorber_desorber_and_sparse_solver_solve_networks_end_to_end() {
    use tesrust::components::{Absorber, CompVar, Desorber, SimpleHeatExchanger};
    use tesrust::fluid::IncompressibleBackend;

    // 1. Absorber LiBr-H2O solved end-to-end
    let mut nw_abs = Network::mock();
    let sv = nw_abs.add_component(Source::new(CompId(0), "vap"));
    let ss = nw_abs.add_component(Source::new(CompId(1), "strong"));
    let ab = nw_abs.add_component(Absorber::new(CompId(2), "abs"));
    let kw = nw_abs.add_component(Sink::new(CompId(3), "weak"));

    let mut v_in = Connection::new(ConnectionBase::new(ConnId(0), "v_in", (sv, "out1".into()), (ab, "in1".into())));
    v_in.set_m(0.05); v_in.set_p(1_000.0); v_in.set_h(2_514_000.0);
    v_in.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.0), ("water".into(), 1.0)]);

    let mut s_in = Connection::new(ConnectionBase::new(ConnId(1), "s_in", (ss, "out1".into()), (ab, "in2".into())));
    s_in.set_p(1_000.0); s_in.set_h(120_000.0); // m free
    s_in.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.60), ("water".into(), 0.40)]);

    let mut w_out = Connection::new(ConnectionBase::new(ConnId(2), "w_out", (ab, "out1".into()), (kw, "in1".into())));
    w_out.set_h(85_000.0); // m, p free
    w_out.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.54), ("water".into(), 0.46)]);

    nw_abs.add_connection(v_in);
    nw_abs.add_connection(s_in);
    nw_abs.add_connection(w_out);

    assert_eq!(nw_abs.solve("design").unwrap(), Status::Success);
    assert!((nw_abs.connection(ConnId(1)).base().m - 0.45).abs() < 1e-6);
    assert!((nw_abs.connection(ConnId(2)).base().m - 0.50).abs() < 1e-6);
    assert!((nw_abs.connection(ConnId(2)).base().p - 1_000.0).abs() < 1e-6);
    assert!((nw_abs.components[2].comp_var_value(CompVar::Heat) - (-137_200.0)).abs() < 1e-3);

    // 2. Desorber LiBr-H2O solved end-to-end
    let mut nw_des = Network::mock();
    let sw = nw_des.add_component(Source::new(CompId(0), "weak"));
    let de = nw_des.add_component(Desorber::new(CompId(1), "des"));
    let kv = nw_des.add_component(Sink::new(CompId(2), "vap"));
    let ks = nw_des.add_component(Sink::new(CompId(3), "strong"));

    let mut d_in = Connection::new(ConnectionBase::new(ConnId(0), "d_in", (sw, "out1".into()), (de, "in1".into())));
    d_in.set_m(0.50); d_in.set_p(10_000.0); d_in.set_h(160_000.0);
    d_in.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.54), ("water".into(), 0.46)]);

    let mut d_vap = Connection::new(ConnectionBase::new(ConnId(1), "d_vap", (de, "out1".into()), (kv, "in1".into())));
    d_vap.set_p(10_000.0); d_vap.set_h(2_650_000.0); // m free
    d_vap.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.0), ("water".into(), 1.0)]);

    let mut d_str = Connection::new(ConnectionBase::new(ConnId(2), "d_str", (de, "out2".into()), (ks, "in1".into())));
    d_str.set_h(210_000.0); // m, p free
    d_str.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.60), ("water".into(), 0.40)]);

    nw_des.add_connection(d_in);
    nw_des.add_connection(d_vap);
    nw_des.add_connection(d_str);

    assert_eq!(nw_des.solve("design").unwrap(), Status::Success);
    assert!((nw_des.connection(ConnId(1)).base().m - 0.05).abs() < 1e-6);
    assert!((nw_des.connection(ConnId(2)).base().m - 0.45).abs() < 1e-6);
    assert!((nw_des.components[1].comp_var_value(CompVar::Heat) - 147_000.0).abs() < 1e-3);

    // 3. Sparse solver (`solve_sparse`) matches dense solver on multi-component network
    let build_gly = || {
        let mut nw = Network::with_backend(Box::new(IncompressibleBackend::new()));
        let s = nw.add_component(Source::new(CompId(0), "s"));
        let p = nw.add_component(Pump::new(CompId(1), "p"));
        let h = nw.add_component(SimpleHeatExchanger::new(CompId(2), "h"));
        let k = nw.add_component(Sink::new(CompId(3), "k"));
        let fl = FluidComposition::from_map(&[("MEG-40%".into(), 1.0)]);
        let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s, "out1".into()), (p, "in1".into())));
        c0.set_m(2.0); c0.set_p(100_000.0); c0.set_t(283.15); c0.base_mut().fluid = fl.clone();
        let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (p, "out1".into()), (h, "in1".into())));
        c1.set_p(400_000.0); c1.base_mut().fluid = fl.clone();
        let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (h, "out1".into()), (k, "in1".into())));
        c2.base_mut().fluid = fl;
        nw.add_connection(c0); nw.add_connection(c1); nw.add_connection(c2);
        nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.75);
        let hx = nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap();
        hx.set_pr(0.95); hx.set_q(20_000.0);
        nw
    };
    let mut nw_dense = build_gly();
    let mut nw_sparse = build_gly();
    assert_eq!(nw_dense.solve("design").unwrap(), Status::Success);
    assert_eq!(nw_sparse.solve_sparse("design").unwrap(), Status::Success);
    for id in [ConnId(0), ConnId(1), ConnId(2)] {
        assert!((nw_dense.connection(id).base().h - nw_sparse.connection(id).base().h).abs() < 1e-6);
        assert!((nw_dense.connection(id).base().p - nw_sparse.connection(id).base().p).abs() < 1e-6);
    }
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_two_sided_heat_exchanger_network_solves_end_to_end() {
    use tesrust::components::{CompVar, HeatExchanger};
    use tesrust::fluid::CoolPropBackend;

    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let s_hot = nw.add_component(Source::new(CompId(0), "s_hot"));
    let s_cold = nw.add_component(Source::new(CompId(1), "s_cold"));
    let hx = nw.add_component(HeatExchanger::new(CompId(2), "hx"));
    let k_hot = nw.add_component(Sink::new(CompId(3), "k_hot"));
    let k_cold = nw.add_component(Sink::new(CompId(4), "k_cold"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut h_in = Connection::new(ConnectionBase::new(ConnId(0), "h_in", (s_hot, "out1".into()), (hx, "in1".into())));
    h_in.set_m(1.0); h_in.set_p(200_000.0); h_in.set_t(363.15); h_in.base_mut().fluid = water.clone();
    let mut c_in = Connection::new(ConnectionBase::new(ConnId(1), "c_in", (s_cold, "out1".into()), (hx, "in2".into())));
    c_in.set_m(2.0); c_in.set_p(200_000.0); c_in.set_t(293.15); c_in.base_mut().fluid = water.clone();
    let mut h_out = Connection::new(ConnectionBase::new(ConnId(2), "h_out", (hx, "out1".into()), (k_hot, "in1".into())));
    h_out.set_p(200_000.0); h_out.base_mut().fluid = water.clone();
    let mut c_out = Connection::new(ConnectionBase::new(ConnId(3), "c_out", (hx, "out2".into()), (k_cold, "in1".into())));
    c_out.set_p(200_000.0); c_out.base_mut().fluid = water;

    for c in [h_in, c_in, h_out, c_out] {
        nw.add_connection(c);
    }
    nw.components[2].as_any_mut().downcast_mut::<HeatExchanger>().unwrap().set_ttd_u(30.0);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let t_hot_in = nw.connection(ConnId(0)).base().t;
    let t_cold_out = nw.connection(ConnId(3)).base().t;
    assert!((t_hot_in - t_cold_out - 30.0).abs() < 1e-4, "ttd_u={}", t_hot_in - t_cold_out);
    let q_hot = nw.components[2].comp_var_value(CompVar::Heat);
    let q_cold = 2.0 * (nw.connection(ConnId(3)).base().h - nw.connection(ConnId(1)).base().h);
    assert!(q_hot < 0.0 && (q_hot + q_cold).abs() < 1e-3, "q_hot={q_hot}, q_cold={q_cold}");
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_drum_phase_separator_solves_end_to_end() {
    use tesrust::components::Drum;
    use tesrust::fluid::{CoolPropBackend, FluidBackend};

    let backend = CoolPropBackend::new();
    let p_bar10 = 1_000_000.0;
    let h_in = backend.h_pq("water", p_bar10, 0.35).unwrap();

    let mut nw = Network::with_backend(Box::new(backend));
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let drum = nw.add_component(Drum::new(CompId(1), "drum"));
    let k_liq = nw.add_component(Sink::new(CompId(2), "liq"));
    let k_vap = nw.add_component(Sink::new(CompId(3), "vap"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (src, "out1".into()), (drum, "in1".into())));
    c0.set_m(2.0); c0.set_p(p_bar10); c0.set_h(h_in); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "liq", (drum, "out1".into()), (k_liq, "in1".into())));
    c1.base_mut().fluid = water.clone();
    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "vap", (drum, "out2".into()), (k_vap, "in1".into())));
    c2.base_mut().fluid = water;

    nw.add_connection(c0); nw.add_connection(c1); nw.add_connection(c2);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let m_liq = nw.connection(ConnId(1)).base().m;
    let m_vap = nw.connection(ConnId(2)).base().m;
    assert!((m_liq - 1.30).abs() < 1e-4, "m_liq={m_liq}");
    assert!((m_vap - 0.70).abs() < 1e-4, "m_vap={m_vap}");
    assert!((nw.connection(ConnId(1)).base().p - p_bar10).abs() < 1e-3);
    assert!((nw.connection(ConnId(2)).base().p - p_bar10).abs() < 1e-3);
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_combustion_chamber_solves_stoichiometry_and_flue_gas() {
    use tesrust::components::CombustionChamber;
    use tesrust::fluid::{CoolPropBackend, FluidBackend, MixingRule};

    let backend = CoolPropBackend::new();
    let h_air = backend.h_mix_pt(&["N2", "O2"], &[0.767, 0.233], 1e5, 300.0, MixingRule::FORCED_GAS).unwrap();
    let h_ch4 = backend.h_mix_pt(&["CH4"], &[1.0], 1e5, 300.0, MixingRule::FORCED_GAS).unwrap();

    let mut nw = Network::with_backend(Box::new(backend));
    let s_air = nw.add_component(Source::new(CompId(0), "air"));
    let s_fuel = nw.add_component(Source::new(CompId(1), "fuel"));
    let cc = nw.add_component(CombustionChamber::new(CompId(2), "cc"));
    let k_fg = nw.add_component(Sink::new(CompId(3), "flue"));

    let mut c_air = Connection::new(ConnectionBase::new(ConnId(0), "air", (s_air, "out1".into()), (cc, "in1".into())));
    c_air.set_p(1e5); c_air.set_h(h_air); // m_air free, determined by lamb = 2.0
    c_air.base_mut().fluid = FluidComposition::from_map(&[("N2".into(), 0.767), ("O2".into(), 0.233)]);

    let mut c_fuel = Connection::new(ConnectionBase::new(ConnId(1), "fuel", (s_fuel, "out1".into()), (cc, "in2".into())));
    c_fuel.set_m(0.05); c_fuel.set_p(1e5); c_fuel.set_h(h_ch4);
    c_fuel.base_mut().fluid = FluidComposition::from_map(&[("CH4".into(), 1.0)]);

    let mut c_fg = Connection::new(ConnectionBase::new(ConnId(2), "flue", (cc, "out1".into()), (k_fg, "in1".into())));
    c_fg.set_p(1e5); // m, h, and all 5 flue mass fractions free!
    c_fg.base_mut().fluid = FluidComposition::from_map(&[
        ("N2".into(), f64::NAN),
        ("O2".into(), f64::NAN),
        ("CO2".into(), f64::NAN),
        ("H2O".into(), f64::NAN),
        ("CH4".into(), f64::NAN),
    ]);

    nw.add_connection(c_air); nw.add_connection(c_fuel); nw.add_connection(c_fg);
    nw.components[2].as_any_mut().downcast_mut::<CombustionChamber>().unwrap().set_lamb(2.0);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let fg = nw.connection(ConnId(2)).base();
    let m_air = nw.connection(ConnId(0)).base().m;
    // Stoichiometric O2 for 0.05 kg/s CH4 is ~0.20 kg/s O2; at lambda=2 -> 0.40 kg/s O2 -> ~1.717 kg/s air.
    assert!((m_air - 1.713).abs() < 0.02, "m_air={m_air}");
    assert!((fg.m - (m_air + 0.05)).abs() < 1e-6);
    assert!((fg.fluid.sum() - 1.0).abs() < 1e-6, "sum={}", fg.fluid.sum());
    // CH4 completely burned
    let x_ch4 = fg.fluid.get(fg.fluid.index_of("CH4").unwrap()).unwrap();
    assert!(x_ch4.abs() < 1e-6, "x_CH4={x_ch4}");
    // Adiabatic combustion raises flue-gas enthalpy well above inlet air
    assert!(fg.h > h_air + 1_000_000.0, "h_fg={}, h_air={}", fg.h, h_air);
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_fuel_cell_electrolyzer_and_turbine_generator_solve_end_to_end() {
    use tesrust::components::{CompVar, FuelCell, Generator, PowerSink, Turbine, WaterElectrolyzer};
    use tesrust::connections::PowerConnection;
    use tesrust::fluid::CoolPropBackend;

    // 1. FuelCell on CoolProp (H2 + O2 -> H2O + electric power + cooling heat)
    let mut nw_fc = Network::with_backend(Box::new(CoolPropBackend::new()));
    let sc1 = nw_fc.add_component(Source::new(CompId(0), "cool_in"));
    let so2 = nw_fc.add_component(Source::new(CompId(1), "o2_in"));
    let sh2 = nw_fc.add_component(Source::new(CompId(2), "h2_in"));
    let fc = nw_fc.add_component(FuelCell::new(CompId(3), "fc"));
    let kc1 = nw_fc.add_component(Sink::new(CompId(4), "cool_out"));
    let kw = nw_fc.add_component(Sink::new(CompId(5), "h2o_out"));

    let mk = |id, s, sp: &str, t, tp: &str, fluid: &str| {
        let mut c = Connection::new(ConnectionBase::new(ConnId(id), fluid, (s, sp.into()), (t, tp.into())));
        c.base_mut().fluid = FluidComposition::from_map(&[(fluid.into(), 1.0)]);
        c
    };
    let mut c_in1 = mk(0, sc1, "out1", fc, "in1", "water");
    c_in1.set_m(5.0); c_in1.set_p(1e5); c_in1.set_t(298.15);
    let mut c_in2 = mk(1, so2, "out1", fc, "in2", "O2");
    c_in2.set_p(1e5); c_in2.set_t(298.15); // m free
    let mut c_in3 = mk(2, sh2, "out1", fc, "in3", "H2");
    c_in3.set_m(0.01); c_in3.set_p(1e5); c_in3.set_t(298.15);
    let c_out1 = mk(3, fc, "out1", kc1, "in1", "water"); // m, p, h free
    let mut c_out2 = mk(4, fc, "out2", kw, "in1", "water");
    c_out2.set_p(1e5); c_out2.set_t(298.15); // m free

    for c in [c_in1, c_in2, c_in3, c_out1, c_out2] {
        nw_fc.add_connection(c);
    }
    nw_fc.components[3].as_any_mut().downcast_mut::<FuelCell>().unwrap().set_eta(0.60);

    assert_eq!(nw_fc.solve("design").unwrap(), Status::Success);
    let p_fc = nw_fc.components[3].comp_var_value(CompVar::Power);
    let q_fc = nw_fc.components[3].comp_var_value(CompVar::Heat);
    assert!(p_fc < -800_000.0 && q_fc < -500_000.0, "p_fc={p_fc}, q_fc={q_fc}");
    // Cooling water heats up
    assert!(nw_fc.connection(ConnId(3)).base().t > 320.0);

    // 2. WaterElectrolyzer on CoolProp (H2O + electric power -> H2 + O2 + cooling heat)
    let mut nw_we = Network::with_backend(Box::new(CoolPropBackend::new()));
    let wsc = nw_we.add_component(Source::new(CompId(0), "cool_in"));
    let wsf = nw_we.add_component(Source::new(CompId(1), "feed_in"));
    let we = nw_we.add_component(WaterElectrolyzer::new(CompId(2), "we"));
    let wkc = nw_we.add_component(Sink::new(CompId(3), "cool_out"));
    let wko = nw_we.add_component(Sink::new(CompId(4), "o2_out"));
    let wkh = nw_we.add_component(Sink::new(CompId(5), "h2_out"));

    let mut w_in1 = mk(0, wsc, "out1", we, "in1", "water");
    w_in1.set_m(5.0); w_in1.set_p(1e5); w_in1.set_t(298.15);
    let mut w_in2 = mk(1, wsf, "out1", we, "in2", "water");
    w_in2.set_p(1e5); w_in2.set_t(298.15); // m free
    let w_out1 = mk(2, we, "out1", wkc, "in1", "water"); // m, p, h free
    let mut w_out2 = mk(3, we, "out2", wko, "in1", "O2");
    w_out2.set_p(1e5); w_out2.set_t(298.15); // m free
    let mut w_out3 = mk(4, we, "out3", wkh, "in1", "H2");
    w_out3.set_m(0.01); w_out3.set_p(1e5); w_out3.set_t(298.15);

    for c in [w_in1, w_in2, w_out1, w_out2, w_out3] {
        nw_we.add_connection(c);
    }
    nw_we.components[2].as_any_mut().downcast_mut::<WaterElectrolyzer>().unwrap().set_eta(0.70);

    assert_eq!(nw_we.solve("design").unwrap(), Status::Success);
    let p_we = nw_we.components[2].comp_var_value(CompVar::Power);
    let q_we = nw_we.components[2].comp_var_value(CompVar::Heat);
    assert!(p_we > 1_900_000.0 && q_we < -500_000.0, "p_we={p_we}, q_we={q_we}");
    assert!(nw_we.connection(ConnId(2)).base().t > 320.0);

    // 3. Coupled CoolProp Steam Turbine -> PowerConnection -> Generator -> PowerSink
    let mut nw_tg = Network::with_backend(Box::new(CoolPropBackend::new()));
    let s = nw_tg.add_component(Source::new(CompId(0), "steam"));
    let tb = nw_tg.add_component(Turbine::new(CompId(1), "turb"));
    let k = nw_tg.add_component(Sink::new(CompId(2), "exhaust"));
    let gen = nw_tg.add_component(Generator::new(CompId(3), "gen"));
    let psnk = nw_tg.add_component(PowerSink::new(CompId(4), "grid"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut t0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (s, "out1".into()), (tb, "in1".into())));
    t0.set_m(2.0); t0.set_p(5_000_000.0); t0.set_t(773.15); t0.base_mut().fluid = water.clone();
    let mut t1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (tb, "out1".into()), (k, "in1".into())));
    t1.set_p(100_000.0); t1.base_mut().fluid = water;
    nw_tg.add_connection(t0);
    nw_tg.add_connection(t1);
    nw_tg.add_power_connection(PowerConnection::new(ConnId(0), "shaft", (tb, "power_out1".into()), (gen, "power_in1".into())));
    nw_tg.add_power_connection(PowerConnection::new(ConnId(1), "elec", (gen, "power_out1".into()), (psnk, "power_in1".into())));

    nw_tg.components[1].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);
    nw_tg.components[3].as_any_mut().downcast_mut::<Generator>().unwrap().set_eta(0.96);

    assert_eq!(nw_tg.solve("design").unwrap(), Status::Success);
    let p_turb = nw_tg.components[1].comp_var_value(CompVar::Power);
    let e_elec = nw_tg.power_connections[1].e();
    assert!(p_turb < -1_000_000.0);
    assert!((e_elec - (-p_turb) * 0.96).abs() < 1e-2, "p_turb={p_turb}, e_elec={e_elec}");
}

#[test]
fn cycle1_live_ref_between_unknowns_and_user_defined_variable() {
    use tesrust::components::UserDefinedVariable;

    let mut nw = Network::mock();
    let s1 = nw.add_component(Source::new(CompId(0), "s1"));
    let p1 = nw.add_component(Pump::new(CompId(1), "p1"));
    let k1 = nw.add_component(Sink::new(CompId(2), "k1"));
    let s2 = nw.add_component(Source::new(CompId(3), "s2"));
    let p2 = nw.add_component(Pump::new(CompId(4), "p2"));
    let k2 = nw.add_component(Sink::new(CompId(5), "k2"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s1, "out1".into()), (p1, "in1".into())));
    c0.set_m(1.0); c0.set_p(1e5); c0.set_t(293.15); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (p1, "out1".into()), (k1, "in1".into())));
    c1.base_mut().fluid = water.clone(); // p FREE

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (s2, "out1".into()), (p2, "in1".into())));
    c2.set_m(1.0); c2.set_p(1e5); c2.set_t(293.15); c2.base_mut().fluid = water.clone();
    let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (p2, "out1".into()), (k2, "in1".into())));
    c3.base_mut().fluid = water; // p FREE, constrained by live Ref to c1

    for c in [c0, c1, c2, c3] {
        nw.add_connection(c);
    }
    nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);
    nw.components[4].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);

    // Live Ref between two UNKNOWNS: c3.p = 2.0 * c1.p
    nw.add_ref(ConnId(3), Ref::with_quantity(ConnId(1), Quantity::Pressure, 2.0, 0.0));

    // Standalone UserDefinedVariable `p_sum` constrained by two UDEs:
    //   p_sum = 15 bar, and c1.p + c3.p = p_sum -> c1.p = 5 bar, c3.p = 10 bar.
    let uv = nw.add_user_variable(UserDefinedVariable::new("p_sum", 10e5, 1e5, 50e5));
    nw.add_component(UserDefinedEquation::with_user_vars(
        CompId(6),
        "ude_sum",
        "sum_eq",
        vec![ConnId(1), ConnId(3)],
        vec![(ConnId(1), Quantity::Pressure), (ConnId(3), Quantity::Pressure)],
        vec![uv],
        move |conns, _, uvars| conns[1].base().p + conns[3].base().p - uvars[uv],
    ));
    nw.add_component(UserDefinedEquation::with_user_vars(
        CompId(7),
        "ude_target",
        "target_eq",
        vec![],
        vec![],
        vec![uv],
        move |_, _, uvars| uvars[uv] - 15e5,
    ));

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    assert!((nw.connection(ConnId(1)).base().p - 5e5).abs() < 1e-2);
    assert!((nw.connection(ConnId(3)).base().p - 10e5).abs() < 1e-2);
    assert!((nw.user_variables[uv].val - 15e5).abs() < 1e-2);
}

#[test]
fn cycle1_pipe_darcy_thermal_loss_and_offdesign_auto_switch() {
    use tesrust::characteristics::load_default_char_line;
    use tesrust::components::{CompVar, Pipe, Valve};
    use tesrust::fluid::IF97Backend;
    use tesrust::solver::DesignOffdesignRule;

    // 1. Design -> automatic offdesign switching (Pump eta_s_char, Pipe zeta, Valve zeta)
    let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
    let s = nw.add_component(Source::new(CompId(0), "s"));
    let pu = nw.add_component(Pump::new(CompId(1), "pu"));
    let pipe = nw.add_component(Pipe::new(CompId(2), "pipe"));
    let v = nw.add_component(Valve::new(CompId(3), "valve"));
    let k = nw.add_component(Sink::new(CompId(4), "k"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s, "out1".into()), (pu, "in1".into())));
    c0.set_m(1.0); c0.set_p(1e5); c0.set_t(333.15); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (pu, "out1".into()), (pipe, "in1".into())));
    c1.set_p(10e5); c1.base_mut().fluid = water.clone();
    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (pipe, "out1".into()), (v, "in1".into())));
    c2.base_mut().fluid = water.clone();
    let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (v, "out1".into()), (k, "in1".into())));
    c3.base_mut().fluid = water.clone();
    for c in [c0, c1, c2, c3] {
        nw.add_connection(c);
    }

    nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
    let pp = nw.components[2].as_any_mut().downcast_mut::<Pipe>().unwrap();
    pp.set_pr(0.95);
    pp.set_thermal_loss(50.0, 293.15); // 50 W/K loss to 20 C ambient
    nw.components[3].as_any_mut().downcast_mut::<Valve>().unwrap().set_pr(0.50);

    nw.add_offdesign_rule(DesignOffdesignRule::PumpToEtaSChar(
        pu,
        load_default_char_line("Pump", "eta_s_char").unwrap(),
    ));
    nw.add_offdesign_rule(DesignOffdesignRule::PipeToZeta(pipe));
    nw.add_offdesign_rule(DesignOffdesignRule::ValveToZeta(v));

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let q_loss_design = nw.components[2].comp_var_value(CompVar::Heat);
    assert!(q_loss_design < -1_500.0 && q_loss_design > -2_500.0, "q_loss={q_loss_design}");
    let dp_pipe_design = nw.connection(ConnId(1)).base().p - nw.connection(ConnId(2)).base().p;

    // Offdesign at 1.2x mass flow: zeta law makes pipe Δp scale ~1.2^2 = 1.44x!
    nw.connection_mut(ConnId(0)).set_m(1.2);
    assert_eq!(nw.solve("offdesign").unwrap(), Status::Success);
    let dp_pipe_off = nw.connection(ConnId(1)).base().p - nw.connection(ConnId(2)).base().p;
    let ratio = dp_pipe_off / dp_pipe_design;
    assert!((ratio - 1.44).abs() < 0.05, "expected Δp ratio ~1.44, got {ratio}");

    // 2. Darcy-Weisbach pipe solved end-to-end
    let mut nw_d = Network::with_backend(Box::new(IF97Backend::new()));
    let sd = nw_d.add_component(Source::new(CompId(0), "s"));
    let pd = nw_d.add_component(Pipe::new(CompId(1), "pipe"));
    let kd = nw_d.add_component(Sink::new(CompId(2), "k"));
    let mut d0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (sd, "out1".into()), (pd, "in1".into())));
    d0.set_m(5.0); d0.set_p(5e5); d0.set_t(300.0); d0.base_mut().fluid = water.clone();
    let mut d1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (pd, "out1".into()), (kd, "in1".into())));
    d1.base_mut().fluid = water;
    nw_d.add_connection(d0); nw_d.add_connection(d1);
    let p_darcy = nw_d.components[1].as_any_mut().downcast_mut::<Pipe>().unwrap();
    p_darcy.set_darcy(100.0, 0.1, 1e-4);
    p_darcy.set_q(0.0);
    assert_eq!(nw_d.solve("design").unwrap(), Status::Success);
    let dp = nw_d.connection(ConnId(0)).base().p - nw_d.connection(ConnId(1)).base().p;
    assert!(dp > 1_000.0 && dp < 20_000.0, "Darcy Δp={dp}");
}

#[cfg(feature = "coolprop")]
#[test]
fn cycle1_coolprop_steam_turbine_baumann_cone_turbocompressor_and_humidair() {
    use tesrust::characteristics::load_default_char_map;
    use tesrust::components::{CompVar, SteamTurbine, TurboCompressor};
    use tesrust::connections::HAConnection;
    use tesrust::fluid::CoolPropBackend;
    use tesrust::solver::DesignOffdesignRule;

    // 1. SteamTurbine expanding into wet-steam region + Stodola cone-law offdesign
    let mut nw_st = Network::with_backend(Box::new(CoolPropBackend::new()));
    let s = nw_st.add_component(Source::new(CompId(0), "boiler"));
    let st = nw_st.add_component(SteamTurbine::new(CompId(1), "st"));
    let k = nw_st.add_component(Sink::new(CompId(2), "cond"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (s, "out1".into()), (st, "in1".into())));
    c0.set_m(5.0); c0.set_p(3_000_000.0); c0.set_t(623.15); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (st, "out1".into()), (k, "in1".into())));
    c1.set_p(10_000.0); c1.base_mut().fluid = water;
    nw_st.add_connection(c0); nw_st.add_connection(c1);
    nw_st.components[1].as_any_mut().downcast_mut::<SteamTurbine>().unwrap().set_eta_s_dry(0.90);
    nw_st.add_offdesign_rule(DesignOffdesignRule::SteamTurbineToCone(st));
    nw_st.add_offdesign_rule(DesignOffdesignRule::ReleaseConnSpec(ConnId(0), Quantity::MassFlow));

    assert_eq!(nw_st.solve("design").unwrap(), Status::Success);
    let p_design = nw_st.components[1].comp_var_value(CompVar::Power);
    assert!(p_design < -3_000_000.0, "p_design={p_design}");
    // Verify Baumann wetness reduced actual eta_s below eta_s_dry (0.90)
    let h_in = nw_st.connection(ConnId(0)).base().h;
    let h_out = nw_st.connection(ConnId(1)).base().h;
    let h_out_s = nw_st
        .backend
        .isentropic("water", 3_000_000.0, h_in, 10_000.0, tesrust::fluid::MixingRule::IDEAL_COND)
        .unwrap();
    let eta_actual = (h_out - h_in) / (h_out_s - h_in);
    assert!(eta_actual < 0.89 && eta_actual > 0.70, "Baumann eta_actual={eta_actual}");

    // Offdesign: drop inlet pressure to 20 bar -> Stodola cone law reduces mass flow (~2/3 of 5 kg/s)!
    nw_st.connection_mut(ConnId(0)).set_p(2_000_000.0);
    nw_st.connection_mut(ConnId(0)).set_t(623.15);
    assert_eq!(nw_st.solve("offdesign").unwrap(), Status::Success);
    let m_off = nw_st.connection(ConnId(0)).base().m;
    assert!(m_off > 3.1 && m_off < 3.6, "Stodola offdesign m={m_off}");

    // 2. TurboCompressor with real 2D CharMap solved end-to-end on CoolProp air
    let mut nw_tc = Network::with_backend(Box::new(CoolPropBackend::new()));
    let sa = nw_tc.add_component(Source::new(CompId(0), "inlet"));
    let tc = nw_tc.add_component(TurboCompressor::new(CompId(1), "tc"));
    let ka = nw_tc.add_component(Sink::new(CompId(2), "outlet"));
    let air = FluidComposition::from_map(&[("air".into(), 1.0)]);

    let mut a0 = Connection::new(ConnectionBase::new(ConnId(0), "a0", (sa, "out1".into()), (tc, "in1".into())));
    a0.set_m(2.0); a0.set_p(100_000.0); a0.set_t(293.15); a0.base_mut().fluid = air.clone();
    let mut a1 = Connection::new(ConnectionBase::new(ConnId(1), "a1", (tc, "out1".into()), (ka, "in1".into())));
    a1.base_mut().fluid = air; // p_out AND h_out BOTH determined by 2D CharMaps!
    nw_tc.add_connection(a0); nw_tc.add_connection(a1);
    let tcomp = nw_tc.components[1].as_any_mut().downcast_mut::<TurboCompressor>().unwrap();
    tcomp.set_igva(1.0);
    tcomp.set_char_map_eta_s(load_default_char_map("TurboCompressor", "char_map_eta_s").unwrap(), 0.82, 2.0);
    tcomp.set_char_map_pr(load_default_char_map("TurboCompressor", "char_map_pr").unwrap(), 3.5, 2.0);

    assert_eq!(nw_tc.solve("design").unwrap(), Status::Success);
    assert!((nw_tc.connection(ConnId(1)).base().p - 350_000.0).abs() < 1e-2);
    assert!(nw_tc.components[1].comp_var_value(CompVar::Power) > 200_000.0);

    // 3. HAConnection psychrometric unknown `w` solved via HAPropsSI inside Network::solve()
    let mut nw_ha = Network::with_backend(Box::new(CoolPropBackend::new()));
    let s_ha = nw_ha.add_component(Source::new(CompId(0), "ha_src"));
    let k_ha = nw_ha.add_component(Sink::new(CompId(1), "ha_snk"));
    let mut ha = HAConnection::new(ConnId(0), "humid_air", (s_ha, "out1".into()), (k_ha, "in1".into()));
    ha.set_m(1.0);
    ha.set_p(101_325.0);
    ha.set_h(50_000.0); // 50 kJ/kg_da
    ha.set_r(0.50);     // 50% RH -> w solved by Newton via HAPropsSI!
    nw_ha.add_ha_connection(ha);

    assert_eq!(nw_ha.solve("design").unwrap(), Status::Success);
    let ha_res = &nw_ha.ha_connections[0];
    assert!(ha_res.w > 0.005 && ha_res.w < 0.02, "solved w={}", ha_res.w);
    assert!((ha_res.r - 0.50).abs() < 1e-5, "solved RH={}", ha_res.r);
    assert!(ha_res.base.t > 290.0 && ha_res.base.t < 310.0, "solved T={}", ha_res.base.t);
}

#[test]
fn cycle2_pure_rust_if97_rankine_units_hazen_subsystem_and_results_table() {
    use tesrust::components::{
        CompVar, Pipe, SimpleHeatExchanger, SteamTurbine, Subsystem, SubsystemInterface,
        SubsystemPorts,
    };
    use tesrust::fluid::IF97Backend;

    // 1. Full Rankine steam cycle 100% in pure Rust with IF97 (Region 1 -> Region 2 -> Region 4)
    let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
    let s = nw.add_component(Source::new(CompId(0), "cond_out"));
    let pu = nw.add_component(Pump::new(CompId(1), "feed_pump"));
    let sg = nw.add_component(SimpleHeatExchanger::new(CompId(2), "boiler"));
    let st = nw.add_component(SteamTurbine::new(CompId(3), "steam_turb"));
    let k = nw.add_component(Sink::new(CompId(4), "cond_in"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s, "out1".into()), (pu, "in1".into())));
    c0.set_m_unit(7.2, "t/h").unwrap(); // 2.0 kg/s
    c0.set_p_unit(0.1, "bar").unwrap(); // 10 kPa
    c0.set_t_unit(40.0, "C").unwrap();  // 313.15 K
    c0.base_mut().fluid = water.clone();

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (pu, "out1".into()), (sg, "in1".into())));
    c1.set_p_unit(50.0, "bar").unwrap(); // 5 MPa
    c1.base_mut().fluid = water.clone();

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (sg, "out1".into()), (st, "in1".into())));
    c2.set_t_unit(500.0, "C").unwrap(); // 773.15 K superheated steam (Region 2!)
    c2.base_mut().fluid = water.clone();

    let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (st, "out1".into()), (k, "in1".into())));
    c3.set_p_unit(0.1, "bar").unwrap(); // 10 kPa wet steam (Region 4!)
    c3.base_mut().fluid = water.clone();

    for c in [c0, c1, c2, c3] {
        nw.add_connection(c);
    }
    nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
    nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
    nw.components[3].as_any_mut().downcast_mut::<SteamTurbine>().unwrap().set_eta_s_dry(0.90);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    let p_pump = nw.components[1].comp_var_value(CompVar::Power);
    let q_boiler = nw.components[2].comp_var_value(CompVar::Heat);
    let p_turb = nw.components[3].comp_var_value(CompVar::Power);
    assert!(p_pump > 10_000.0 && q_boiler > 6_000_000.0 && p_turb < -2_000_000.0);

    // Format TESPy-style results table
    let table = nw.format_results();
    assert!(table.contains("feed_pump") && table.contains("steam_turb") && table.contains("bar"));

    // 2. Hazen-Williams water pipe solved end-to-end
    let mut nw_hw = Network::with_backend(Box::new(IF97Backend::new()));
    let sh = nw_hw.add_component(Source::new(CompId(0), "s"));
    let ph = nw_hw.add_component(Pipe::new(CompId(1), "hw_pipe"));
    let kh = nw_hw.add_component(Sink::new(CompId(2), "k"));
    let mut h0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (sh, "out1".into()), (ph, "in1".into())));
    h0.set_m(5.0); h0.set_p(5e5); h0.set_t(293.15); h0.base_mut().fluid = water.clone();
    let mut h1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (ph, "out1".into()), (kh, "in1".into())));
    h1.base_mut().fluid = water.clone();
    nw_hw.add_connection(h0); nw_hw.add_connection(h1);
    let hp = nw_hw.components[1].as_any_mut().downcast_mut::<Pipe>().unwrap();
    hp.set_hazen_williams(100.0, 0.1, 130.0);
    hp.set_q(0.0);
    assert_eq!(nw_hw.solve("design").unwrap(), Status::Success);
    let dp_hw = nw_hw.connection(ConnId(0)).base().p - nw_hw.connection(ConnId(1)).base().p;
    assert!(dp_hw > 1_000.0 && dp_hw < 20_000.0, "Hazen-Williams dp={dp_hw}");

    // 3. Reusable Subsystem mounting a Pump inside SubsystemInterfaces
    struct PumpSub { label: String, eta_s: f64 }
    impl Subsystem for PumpSub {
        fn label(&self) -> &str { &self.label }
        fn build(&self, nw: &mut Network) -> SubsystemPorts {
            let in_if = nw.add_component(SubsystemInterface::new(CompId(0), &format!("{}_in", self.label), 1, 0, 0));
            let mut pu = Pump::new(CompId(0), &format!("{}_pu", self.label));
            pu.set_eta_s(self.eta_s);
            let pu_id = nw.add_component(pu);
            let out_if = nw.add_component(SubsystemInterface::new(CompId(0), &format!("{}_out", self.label), 1, 0, 0));
            let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
            let mut c_in = Connection::new(ConnectionBase::new(ConnId(0), "sub_in", (in_if, "out1".into()), (pu_id, "in1".into())));
            c_in.base_mut().fluid = fl.clone();
            let mut c_out = Connection::new(ConnectionBase::new(ConnId(0), "sub_out", (pu_id, "out1".into()), (out_if, "in1".into())));
            c_out.base_mut().fluid = fl;
            let ci1 = nw.add_connection(c_in);
            let ci2 = nw.add_connection(c_out);
            SubsystemPorts {
                inlet: in_if,
                outlet: out_if,
                components: vec![in_if, pu_id, out_if],
                connections: vec![ci1, ci2],
            }
        }
    }

    let mut nw_sub = Network::with_backend(Box::new(IF97Backend::new()));
    let ss = nw_sub.add_component(Source::new(CompId(0), "src"));
    let ports = PumpSub { label: "booster".into(), eta_s: 0.8 }.build(&mut nw_sub);
    let sk = nw_sub.add_component(Sink::new(CompId(0), "snk"));
    let mut ext_in = Connection::new(ConnectionBase::new(ConnId(0), "ext_in", (ss, "out1".into()), (ports.inlet, "in1".into())));
    ext_in.set_m(1.0); ext_in.set_p(1e5); ext_in.set_t(300.0); ext_in.base_mut().fluid = water.clone();
    let mut ext_out = Connection::new(ConnectionBase::new(ConnId(0), "ext_out", (ports.outlet, "out1".into()), (sk, "in1".into())));
    ext_out.set_p(10e5); ext_out.base_mut().fluid = water;
    nw_sub.add_connection(ext_in);
    nw_sub.add_connection(ext_out);
    assert_eq!(nw_sub.solve("design").unwrap(), Status::Success);
    assert!(nw_sub.components[ports.components[1].0].comp_var_value(CompVar::Power) > 1_000.0);
}

#[cfg(feature = "coolprop")]
#[test]
fn cycle2_coolprop_if97_full_rankine_cross_check_and_coolprop_prefixes() {
    use tesrust::components::{CompVar, SimpleHeatExchanger, Turbine};
    use tesrust::fluid::{CoolPropBackend, FluidBackend, IF97Backend, MixingRule};

    let run_rankine = |backend: Box<dyn FluidBackend>| -> (f64, f64, f64) {
        let mut nw = Network::with_backend(backend);
        let s = nw.add_component(Source::new(CompId(0), "s"));
        let pu = nw.add_component(Pump::new(CompId(1), "pu"));
        let sg = nw.add_component(SimpleHeatExchanger::new(CompId(2), "sg"));
        let tb = nw.add_component(Turbine::new(CompId(3), "tb"));
        let k = nw.add_component(Sink::new(CompId(4), "k"));
        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s, "out1".into()), (pu, "in1".into())));
        c0.set_m(2.0); c0.set_p(10_000.0); c0.set_t(313.15); c0.base_mut().fluid = water.clone();
        let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (pu, "out1".into()), (sg, "in1".into())));
        c1.set_p(5_000_000.0); c1.base_mut().fluid = water.clone();
        let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (sg, "out1".into()), (tb, "in1".into())));
        c2.set_t(773.15); c2.base_mut().fluid = water.clone();
        let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (tb, "out1".into()), (k, "in1".into())));
        c3.set_p(10_000.0); c3.base_mut().fluid = water;

        for c in [c0, c1, c2, c3] {
            nw.add_connection(c);
        }
        nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
        nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
        nw.components[3].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);
        assert_eq!(nw.solve("design").unwrap(), Status::Success);
        (
            nw.components[1].comp_var_value(CompVar::Power),
            nw.components[2].comp_var_value(CompVar::Heat),
            nw.components[3].comp_var_value(CompVar::Power),
        )
    };

    let (p_cp, q_cp, t_cp) = run_rankine(Box::new(CoolPropBackend::new()));
    let (p_if, q_if, t_if) = run_rankine(Box::new(IF97Backend::new()));
    assert!((p_cp - p_if).abs() / p_cp.abs() < 1e-3, "pump: cp={p_cp}, if97={p_if}");
    assert!((q_cp - q_if).abs() / q_cp.abs() < 1e-3, "boiler: cp={q_cp}, if97={q_if}");
    assert!((t_cp - t_if).abs() / t_cp.abs() < 1e-3, "turbine: cp={t_cp}, if97={t_if}");

    // CoolProp INCOMP:: prefix & multi-species gas mixture s_mix_ph / v_mix_ph / phase_mix_ph
    let cp = CoolPropBackend::new();
    let h_meg = cp.h_pt("INCOMP::MEG[0.4]", 200_000.0, 293.15).unwrap();
    assert!(h_meg.is_finite());

    let flue = ["N2", "O2", "CO2", "H2O"];
    let x = [0.72, 0.11, 0.08, 0.09];
    let h_fg = cp.h_mix_pt(&flue, &x, 1e5, 800.0, MixingRule::FORCED_GAS).unwrap();
    let s_fg = cp.s_mix_ph(&flue, &x, 1e5, h_fg, MixingRule::FORCED_GAS).unwrap();
    let v_fg = cp.v_mix_ph(&flue, &x, 1e5, h_fg, MixingRule::FORCED_GAS).unwrap();
    let ph_fg = cp.phase_mix_ph(&flue, &x, 1e5, h_fg, MixingRule::FORCED_GAS).unwrap();
    assert!(s_fg.is_finite() && v_fg > 1.0 && ph_fg == tesrust::fluid::Phase::Gas);
}

#[test]
fn cycle3_analytic_rsparse_rankine_libr_vle_and_network_optimization() {
    use std::collections::HashMap;
    use tesrust::components::{
        libr_h2o_h, libr_h2o_p_sat, Absorber, CompVar, SimpleHeatExchanger, Turbine,
    };
    use tesrust::exergy::{analyze_exergy, ReferenceState};
    use tesrust::fluid::IF97Backend;
    use tesrust::optimization::{Bounds, OptimizationModel, OptimizationProblem};

    // 1. Analytic Jacobian + rsparse CSparse LU on full IF97 Rankine cycle
    let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
    let s = nw.add_component(Source::new(CompId(0), "s"));
    let pu = nw.add_component(Pump::new(CompId(1), "pu"));
    let sg = nw.add_component(SimpleHeatExchanger::new(CompId(2), "boiler"));
    let tb = nw.add_component(Turbine::new(CompId(3), "turb"));
    let k = nw.add_component(Sink::new(CompId(4), "k"));
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s, "out1".into()), (pu, "in1".into())));
    c0.set_m(2.0); c0.set_p(10_000.0); c0.set_t(313.15); c0.base_mut().fluid = water.clone();
    let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (pu, "out1".into()), (sg, "in1".into())));
    c1.set_p(5_000_000.0); c1.base_mut().fluid = water.clone();
    let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (sg, "out1".into()), (tb, "in1".into())));
    c2.set_t(773.15); c2.base_mut().fluid = water.clone();
    let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (tb, "out1".into()), (k, "in1".into())));
    c3.set_p(10_000.0); c3.base_mut().fluid = water;
    for c in [c0, c1, c2, c3] {
        nw.add_connection(c);
    }
    nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
    nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
    nw.components[3].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);

    let frac = nw.analytic_jacobian_fraction().unwrap();
    assert!(frac >= 0.70, "expected >=70% analytic Jacobian coverage, got {frac}");
    assert_eq!(nw.solve_sparse("design").unwrap(), Status::Success);

    // Exergy report on IF97 Rankine: e_t + e_m == e_ph, Fuel/Product & Carnot boiler exergy
    let ex = analyze_exergy(&nw, ReferenceState::default());
    for ce in &ex.connections {
        assert!((ce.e_t + ce.e_m - ce.e_ph).abs() < 1e-4, "e_t+e_m != e_ph on {}", ce.label);
    }
    let turb_ex = ex.components.iter().find(|c| c.kind == "Turbine").unwrap();
    assert!(turb_ex.e_f > turb_ex.e_p && turb_ex.e_d > 0.0);
    assert!(turb_ex.epsilon > 0.80 && turb_ex.epsilon < 0.95);

    // 2. Absorber using Pátek–Klomfar (2006) LiBr–H2O equilibrium enthalpy inside Network::solve()
    let p_abs = libr_h2o_p_sat(313.15, 0.55).unwrap();
    let mut nw_abs = Network::mock();
    let sv = nw_abs.add_component(Source::new(CompId(0), "vap"));
    let ss = nw_abs.add_component(Source::new(CompId(1), "strong"));
    let ab = nw_abs.add_component(Absorber::new(CompId(2), "abs"));
    let kw = nw_abs.add_component(Sink::new(CompId(3), "weak"));

    let mut v_in = Connection::new(ConnectionBase::new(ConnId(0), "v", (sv, "out1".into()), (ab, "in1".into())));
    v_in.set_m(0.05); v_in.set_p(p_abs); v_in.set_h(2_514_000.0);
    v_in.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.0), ("water".into(), 1.0)]);

    let mut s_in = Connection::new(ConnectionBase::new(ConnId(1), "s", (ss, "out1".into()), (ab, "in2".into())));
    s_in.set_p(p_abs); s_in.set_h(libr_h2o_h(333.15, 0.60).unwrap());
    s_in.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.60), ("water".into(), 0.40)]);

    let mut w_out = Connection::new(ConnectionBase::new(ConnId(2), "w", (ab, "out1".into()), (kw, "in1".into())));
    w_out.base_mut().fluid = FluidComposition::from_map(&[("LiBr".into(), 0.55), ("water".into(), 0.45)]);
    nw_abs.add_connection(v_in); nw_abs.add_connection(s_in); nw_abs.add_connection(w_out);
    nw_abs.components[2].as_any_mut().downcast_mut::<Absorber>().unwrap().set_equilibrium_t(313.15);

    assert_eq!(nw_abs.solve("design").unwrap(), Status::Success);
    let h_expected = libr_h2o_h(313.15, 0.55).unwrap();
    assert!((nw_abs.connection(ConnId(2)).base().h - h_expected).abs() < 1e-3);
    assert!(nw_abs.components[2].comp_var_value(CompVar::Heat) < -100_000.0);

    // 3. Built-in bounded optimizer (`optimize_bounded`) maximizing Rankine thermal efficiency over boiler pressure
    struct RankineOpt { eta_th: f64 }
    impl OptimizationModel for RankineOpt {
        fn solve(&mut self, vars: &HashMap<String, f64>) {
            let p_boil = vars["p_boil"];
            let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
            let s = nw.add_component(Source::new(CompId(0), "s"));
            let pu = nw.add_component(Pump::new(CompId(1), "pu"));
            let sg = nw.add_component(SimpleHeatExchanger::new(CompId(2), "sg"));
            let tb = nw.add_component(Turbine::new(CompId(3), "tb"));
            let k = nw.add_component(Sink::new(CompId(4), "k"));
            let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
            let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "c0", (s, "out1".into()), (pu, "in1".into())));
            c0.set_m(1.0); c0.set_p(10_000.0); c0.set_t(313.15); c0.base_mut().fluid = fl.clone();
            let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "c1", (pu, "out1".into()), (sg, "in1".into())));
            c1.set_p(p_boil); c1.base_mut().fluid = fl.clone();
            let mut c2 = Connection::new(ConnectionBase::new(ConnId(2), "c2", (sg, "out1".into()), (tb, "in1".into())));
            c2.set_t(773.15); c2.base_mut().fluid = fl.clone();
            let mut c3 = Connection::new(ConnectionBase::new(ConnId(3), "c3", (tb, "out1".into()), (k, "in1".into())));
            c3.set_p(10_000.0); c3.base_mut().fluid = fl;
            for c in [c0, c1, c2, c3] { nw.add_connection(c); }
            nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.8);
            nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
            nw.components[3].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);
            if nw.solve("design").unwrap_or(Status::NonConvergence) == Status::Success {
                let p_net = -nw.components[3].comp_var_value(CompVar::Power)
                    - nw.components[1].comp_var_value(CompVar::Power);
                let q_in = nw.components[2].comp_var_value(CompVar::Heat);
                self.eta_th = p_net / q_in;
            } else {
                self.eta_th = f64::NAN;
            }
        }
        fn objectives(&self, _: &[String]) -> Vec<f64> { vec![self.eta_th] }
        fn kpis(&self, _: &[String]) -> Vec<f64> { vec![] }
        fn parameter(&self, _: &str) -> f64 { self.eta_th }
    }

    let mut prob = OptimizationProblem::new(Box::new(RankineOpt { eta_th: 0.0 }));
    prob.add_variable("p_boil", Bounds::new(1_000_000.0, 10_000_000.0));
    prob.set_objective(vec!["eta_th".into()], vec![false]); // maximize efficiency
    let opt = prob.optimize_bounded(40);
    assert!(opt.feasible && opt.best_x[0] > 8_000_000.0, "opt p_boil={:?}", opt.best_x);
}

#[cfg(feature = "coolprop")]
#[test]
fn cycle3_coolprop_combustion_chemical_exergy_report() {
    use tesrust::components::CombustionChamber;
    use tesrust::exergy::{analyze_exergy, ReferenceState};
    use tesrust::fluid::{CoolPropBackend, FluidBackend, MixingRule};

    let backend = CoolPropBackend::new();
    let h_air = backend.h_mix_pt(&["N2", "O2"], &[0.767, 0.233], 1e5, 300.0, MixingRule::FORCED_GAS).unwrap();
    let h_ch4 = backend.h_mix_pt(&["CH4"], &[1.0], 1e5, 300.0, MixingRule::FORCED_GAS).unwrap();

    let mut nw = Network::with_backend(Box::new(backend));
    let sa = nw.add_component(Source::new(CompId(0), "air"));
    let sf = nw.add_component(Source::new(CompId(1), "fuel"));
    let cc = nw.add_component(CombustionChamber::new(CompId(2), "cc"));
    let kf = nw.add_component(Sink::new(CompId(3), "flue"));

    let mut c_air = Connection::new(ConnectionBase::new(ConnId(0), "air", (sa, "out1".into()), (cc, "in1".into())));
    c_air.set_p(1e5); c_air.set_h(h_air);
    c_air.base_mut().fluid = FluidComposition::from_map(&[("N2".into(), 0.767), ("O2".into(), 0.233)]);
    let mut c_fuel = Connection::new(ConnectionBase::new(ConnId(1), "fuel", (sf, "out1".into()), (cc, "in2".into())));
    c_fuel.set_m(0.05); c_fuel.set_p(1e5); c_fuel.set_h(h_ch4);
    c_fuel.base_mut().fluid = FluidComposition::from_map(&[("CH4".into(), 1.0)]);
    let mut c_fg = Connection::new(ConnectionBase::new(ConnId(2), "flue", (cc, "out1".into()), (kf, "in1".into())));
    c_fg.set_p(1e5);
    c_fg.base_mut().fluid = FluidComposition::from_map(&[
        ("N2".into(), f64::NAN), ("O2".into(), f64::NAN), ("CO2".into(), f64::NAN),
        ("H2O".into(), f64::NAN), ("CH4".into(), f64::NAN),
    ]);
    nw.add_connection(c_air); nw.add_connection(c_fuel); nw.add_connection(c_fg);
    nw.components[2].as_any_mut().downcast_mut::<CombustionChamber>().unwrap().set_lamb(2.0);
    assert_eq!(nw.solve("design").unwrap(), Status::Success);

    let ex = analyze_exergy(&nw, ReferenceState::default());
    // Fuel chemical exergy ~ 0.05 kg/s * 51.8 MJ/kg ≈ 2.59 MW
    let fuel_ex = &ex.connections[1];
    assert!(fuel_ex.e_dot_ch > 2_400_000.0 && fuel_ex.e_dot_ch < 2_800_000.0, "fuel E_ch={}", fuel_ex.e_dot_ch);
    let cc_ex = ex.components.iter().find(|c| c.kind == "CombustionChamber").unwrap();
    assert!(cc_ex.e_d > 0.0 && cc_ex.epsilon > 0.5 && cc_ex.epsilon < 0.9, "cc_ex={cc_ex:?}");
}
