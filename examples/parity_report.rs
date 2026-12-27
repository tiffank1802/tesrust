//! Parity benchmark: runs tesrust with real CoolProp v8.1.0 against TESPy v0.11.4
//! golden fixtures and prints exact numerical errors.

#[cfg(feature = "coolprop")]
fn main() {
    use tesrust::components::{
        CompId, Compressor, CycleCloser, Pipe, Pump, SimpleHeatExchanger, Sink, Source, Turbine,
        Valve,
    };
    use tesrust::connections::{ConnId, Connection, ConnectionBase};
    use tesrust::data::FluidComposition;
    use tesrust::fluid::{CoolPropBackend, FluidBackend};
    use tesrust::solver::{Network, Status};

    let backend = CoolPropBackend::new();

    println!("=== 1. Source -> Pump -> Sink (water, 1 bar -> 5 bar, T=20 C, eta_s=0.8) ===");
    {
        let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let pu_id = nw.add_component(Pump::new(CompId(2), "pump"));

        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (src, "out1".into()),
            (pu_id, "in1".into()),
        ));
        inc.set_m(1.0);
        inc.set_p(100_000.0);
        inc.set_t(293.1499999999942);
        inc.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (pu_id, "out1".into()),
            (snk, "in1".into()),
        ));
        outg.set_p(500_000.0);
        outg.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);

        nw.add_connection(inc);
        nw.add_connection(outg);
        if let Some(pump) = nw.components[2].as_any_mut().downcast_mut::<Pump>() {
            pump.set_eta_s(0.8);
        }

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);

        let h_in_got = nw.connection(ConnId(0)).base().h;
        let h_in_ref = 84006.0539428507_f64;
        let h_out_got = nw.connection(ConnId(1)).base().h;
        let h_out_ref = 84506.90662846544_f64;
        let p_got = nw.components[2].comp_var_value(tesrust::components::CompVar::Power);
        let p_ref = 500.8526856147364_f64;
        let s_out_got = backend.s_ph("water", 500_000.0, h_out_got).unwrap();
        let s_out_ref = 296.8047940318032_f64;

        for (label, got, want) in [
            ("Pump: h_in (J/kg)", h_in_got, h_in_ref),
            ("Pump: h_out (J/kg)", h_out_got, h_out_ref),
            ("Pump: P (W)", p_got, p_ref),
            ("Pump: s_out (J/kgK)", s_out_got, s_out_ref),
        ] {
            let rel = (got - want).abs() / want.abs().max(1.0);
            println!("{label:26} | tesrust={got:14.6} | tespy={want:14.6} | rel_err={rel:.3e}");
        }
    }

    println!("\n=== 2. Compressor (R134a, 3.6 bar -> 12 bar, eta_s=0.8) ===");
    {
        let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let cp_id = nw.add_component(Compressor::new(CompId(2), "comp"));

        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (src, "out1".into()),
            (cp_id, "in1".into()),
        ));
        inc.set_m(0.05);
        inc.set_p(360_000.0);
        inc.set_t(283.15);
        inc.base_mut().fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (cp_id, "out1".into()),
            (snk, "in1".into()),
        ));
        outg.set_p(1_200_000.0);
        outg.base_mut().fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

        nw.add_connection(inc);
        nw.add_connection(outg);
        if let Some(comp) = nw.components[2].as_any_mut().downcast_mut::<Compressor>() {
            comp.set_eta_s(0.8);
        }

        let status = nw.solve("design").unwrap();
        let h_in = nw.connection(ConnId(0)).base().h;
        let h_out = nw.connection(ConnId(1)).base().h;
        let h_out_s = backend
            .isentropic("R134a", 360_000.0, h_in, 1_200_000.0, tesrust::fluid::MixingRule::IDEAL_COND)
            .unwrap();
        let h_out_exact = h_in + (h_out_s - h_in) / 0.8;
        let rel = (h_out - h_out_exact).abs() / h_out_exact.abs();
        println!("Compressor (status={status:?}) | h_out={h_out:14.6} | exact={h_out_exact:14.6} | rel_err={rel:.3e}");
    }

    println!("\n=== 3. Turbine (water steam, 50 bar 500 C -> 1 bar, eta_s=0.85) ===");
    {
        let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let tb_id = nw.add_component(Turbine::new(CompId(2), "turb"));

        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (src, "out1".into()),
            (tb_id, "in1".into()),
        ));
        inc.set_m(2.0);
        inc.set_p(5_000_000.0);
        inc.set_t(773.15);
        inc.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (tb_id, "out1".into()),
            (snk, "in1".into()),
        ));
        outg.set_p(100_000.0);
        outg.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);

        nw.add_connection(inc);
        nw.add_connection(outg);
        if let Some(turb) = nw.components[2].as_any_mut().downcast_mut::<Turbine>() {
            turb.set_eta_s(0.85);
        }

        let status = nw.solve("design").unwrap();
        let h_in = nw.connection(ConnId(0)).base().h;
        let h_out = nw.connection(ConnId(1)).base().h;
        let h_out_s = backend
            .isentropic("water", 5_000_000.0, h_in, 100_000.0, tesrust::fluid::MixingRule::IDEAL_COND)
            .unwrap();
        let h_out_exact = h_in + 0.85 * (h_out_s - h_in);
        let rel = (h_out - h_out_exact).abs() / h_out_exact.abs();
        println!("Turbine    (status={status:?}) | h_out={h_out:14.6} | exact={h_out_exact:14.6} | rel_err={rel:.3e}");
    }

    println!("\n=== 4. Valve (R134a, 11.76 bar -> 3.53 bar, isenthalpic) ===");
    {
        let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let v_id = nw.add_component(Valve::new(CompId(2), "valve"));

        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0),
            "inc",
            (src, "out1".into()),
            (v_id, "in1".into()),
        ));
        inc.set_m(0.05);
        inc.set_p(1_176_000.0);
        inc.set_t(310.0);
        inc.base_mut().fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1),
            "outg",
            (v_id, "out1".into()),
            (snk, "in1".into()),
        ));
        outg.set_p(352_800.0);
        outg.base_mut().fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

        nw.add_connection(inc);
        nw.add_connection(outg);
        let status = nw.solve("design").unwrap();
        let h_in = nw.connection(ConnId(0)).base().h;
        let h_out = nw.connection(ConnId(1)).base().h;
        let rel = (h_out - h_in).abs() / h_in.abs();
        println!("Valve      (status={status:?}) | h_out={h_out:14.6} | exact={h_in:14.6} | rel_err={rel:.3e}");
    }

    println!("\n=== 5. Vapour-Compression Cycle (vc_design.json, R134a closed loop) ===");
    {
        let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
        let cyc = nw.add_component(CycleCloser::new(CompId(0), "cycle"));
        let comp = nw.add_component(Compressor::new(CompId(1), "compressor"));
        let cond = nw.add_component(SimpleHeatExchanger::new(CompId(2), "condenser"));
        let valve = nw.add_component(Valve::new(CompId(3), "valve"));
        let evap = nw.add_component(SimpleHeatExchanger::new(CompId(4), "evaporator"));

        let fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(0), "c1", (comp, "out1".into()), (cond, "in1".into()),
        ));
        c1.set_p(1_200_000.0);
        c1.base_mut().fluid = fluid.clone();

        let mut c2 = Connection::new(ConnectionBase::new(
            ConnId(1), "c2", (cond, "out1".into()), (valve, "in1".into()),
        ));
        c2.base_mut().fluid = fluid.clone();

        let mut c3 = Connection::new(ConnectionBase::new(
            ConnId(2), "c3", (valve, "out1".into()), (evap, "in1".into()),
        ));
        c3.base_mut().fluid = fluid.clone();

        let mut c4 = Connection::new(ConnectionBase::new(
            ConnId(3), "c4", (evap, "out1".into()), (cyc, "in1".into()),
        ));
        c4.set_m(0.05);
        c4.set_t(283.15000000004505);
        c4.base_mut().fluid = fluid.clone();

        let mut cc = Connection::new(ConnectionBase::new(
            ConnId(4), "cc", (cyc, "out1".into()), (comp, "in1".into()),
        ));
        cc.base_mut().fluid = fluid;

        nw.add_connection(c1);
        nw.add_connection(c2);
        nw.add_connection(c3);
        nw.add_connection(c4);
        nw.add_connection(cc);

        if let Some(c) = nw.components[1].as_any_mut().downcast_mut::<Compressor>() {
            c.set_eta_s(0.8);
        }
        if let Some(c) = nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>() {
            c.set_pr(0.98);
        }
        if let Some(v) = nw.components[3].as_any_mut().downcast_mut::<Valve>() {
            v.set_pr(0.3);
        }
        if let Some(e) = nw.components[4].as_any_mut().downcast_mut::<SimpleHeatExchanger>() {
            e.set_pr(0.97);
            e.set_q(5.0);
        }

        let status = nw.solve("design").unwrap();
        let refs = [
            ("vc c1.h (J/kg)", nw.connection(ConnId(0)).base().h, 439893.5626651796),
            ("vc c2.p (Pa)",   nw.connection(ConnId(1)).base().p, 1176000.0),
            ("vc c2.h (J/kg)", nw.connection(ConnId(1)).base().h, 406164.1019465283),
            ("vc c3.p (Pa)",   nw.connection(ConnId(2)).base().p, 352800.0),
            ("vc c4.h (J/kg)", nw.connection(ConnId(3)).base().h, 406264.1019465283),
        ];
        println!("vc_design status = {status:?}");
        for (label, got, want) in refs {
            let rel = (got - want).abs() / want.abs().max(1.0);
            println!("{label:26} | tesrust={got:14.6} | tespy={want:14.6} | rel_err={rel:.3e}");
        }
    }

    let _ = std::any::TypeId::of::<Pipe>();
}

#[cfg(not(feature = "coolprop"))]
fn main() {
    eprintln!("Run with: cargo run --example parity_report --features coolprop");
}
