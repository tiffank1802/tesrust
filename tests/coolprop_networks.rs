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
    let mut nw = Network::new();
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
    let mut nw = Network::new();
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
    let mut nw = Network::new();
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
    let mut nw = Network::new();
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
    let mut nw = Network::new();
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

    let mut nw = Network::new();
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
