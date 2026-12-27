//! Runnable documentation examples for the `tesrust` mdBook.
//!
//! Run with CoolProp v8.1.0 (full real-fluid database, including R134a):
//!   RUSTFLAGS="-L /tmp/CoolProp/build -C link-arg=-Wl,-rpath,/tmp/CoolProp/build" \
//!     cargo run --example book_examples --features coolprop
//!
//! Or pure-Rust (uses `Network::if97()` for all water/steam examples and
//! `Network::mock()` for the R134a cycle when CoolProp is not enabled):
//!   cargo run --example book_examples

use std::path::Path;

use tesrust::components::{
    CombustionChamber, CompId, CompVar, Component, Compressor, CycleCloser, Ejector, EquationKey,
    HeatExchanger, Merge, Pipe, Pump, SimpleHeatExchanger, Sink, Source, Turbine, Valve,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::FluidBackend;
use tesrust::solver::{Network, Status};

fn make_water_network() -> Network {
    #[cfg(feature = "coolprop")]
    {
        Network::coolprop()
    }
    #[cfg(not(feature = "coolprop"))]
    {
        Network::if97()
    }
}

fn make_r134a_network() -> Network {
    #[cfg(feature = "coolprop")]
    {
        Network::coolprop()
    }
    #[cfg(not(feature = "coolprop"))]
    {
        Network::mock()
    }
}

fn make_water_backend() -> Box<dyn FluidBackend> {
    #[cfg(feature = "coolprop")]
    {
        Box::new(tesrust::fluid::CoolPropBackend::new())
    }
    #[cfg(not(feature = "coolprop"))]
    {
        Box::new(tesrust::fluid::IF97Backend::new())
    }
}

fn make_r134a_backend() -> Box<dyn FluidBackend> {
    #[cfg(feature = "coolprop")]
    {
        Box::new(tesrust::fluid::CoolPropBackend::new())
    }
    #[cfg(not(feature = "coolprop"))]
    {
        Box::new(tesrust::fluid::MockFluidBackend::new())
    }
}

fn main() {
    let assets_dir = Path::new("book/src/assets");
    let _ = std::fs::create_dir_all(assets_dir);
    let water_backend = make_water_backend();
    let r134a_backend = make_r134a_backend();
    println!(
        "Backends actifs : eau/vapeur = {}, R134a = {}\n",
        water_backend.name(),
        r134a_backend.name()
    );

    // -----------------------------------------------------------------------
    // 1. Source -> Pump -> Sink (water, 1 -> 5 bar, 20 C, eta_s = 0.80)
    // -----------------------------------------------------------------------
    {
        let mut nw = make_water_network();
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
        nw.components[1].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);
        let h_in = nw.connection(ConnId(0)).base().h;
        let h_out = nw.connection(ConnId(1)).base().h;
        let p_w = nw.components[1].comp_var_value(CompVar::Power);
        println!("=== [EX1] Pump (water 1 -> 5 bar, T=20 C, eta_s=0.80) ===");
        println!("status = {status:?}");
        println!("h_in   = {:.3} kJ/kg", h_in / 1e3);
        println!("h_out  = {:.3} kJ/kg", h_out / 1e3);
        println!("P_pump = {:.3} W\n", p_w);

        nw.export_circuit_svg(assets_dir.join("pump_circuit.svg")).unwrap();
    }

    // -----------------------------------------------------------------------
    // 2. Vapour-Compression Refrigeration Cycle (R134a closed loop)
    // -----------------------------------------------------------------------
    {
        let mut nw = make_r134a_network();
        let comp = nw.add_component(Compressor::new(CompId(0), "compressor"));
        let cond = nw.add_component(SimpleHeatExchanger::new(CompId(1), "condenser"));
        let valve = nw.add_component(Valve::new(CompId(2), "valve"));
        let evap = nw.add_component(SimpleHeatExchanger::new(CompId(3), "evaporator"));
        let cyc = nw.add_component(CycleCloser::new(CompId(4), "cycle"));

        let r134a = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(0), "c1", (comp, "out1".into()), (cond, "in1".into()),
        ));
        c1.set_p(1_200_000.0);
        c1.base_mut().fluid = r134a.clone();

        let mut c2 = Connection::new(ConnectionBase::new(
            ConnId(1), "c2", (cond, "out1".into()), (valve, "in1".into()),
        ));
        c2.base_mut().fluid = r134a.clone();

        let mut c3 = Connection::new(ConnectionBase::new(
            ConnId(2), "c3", (valve, "out1".into()), (evap, "in1".into()),
        ));
        c3.base_mut().fluid = r134a.clone();

        let mut c4 = Connection::new(ConnectionBase::new(
            ConnId(3), "c4", (evap, "out1".into()), (cyc, "in1".into()),
        ));
        c4.set_m(0.05);
        c4.set_t(283.15);
        c4.base_mut().fluid = r134a.clone();

        let mut cc = Connection::new(ConnectionBase::new(
            ConnId(4), "cc", (cyc, "out1".into()), (comp, "in1".into()),
        ));
        cc.base_mut().fluid = r134a;

        for c in [c1, c2, c3, c4, cc] {
            nw.add_connection(c);
        }

        nw.components[0].as_any_mut().downcast_mut::<Compressor>().unwrap().set_eta_s(0.80);
        nw.components[1].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(0.98);
        nw.components[2].as_any_mut().downcast_mut::<Valve>().unwrap().set_pr(0.30);
        let e = nw.components[3].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap();
        e.set_pr(0.97);
        e.set_q(5.0);

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);
        let p_comp = nw.components[0].comp_var_value(CompVar::Power);
        let q_cond = nw.components[1].comp_var_value(CompVar::Heat);
        println!("=== [EX2] Cycle frigorifique R134a (boucle fermée) ===");
        println!("status = {status:?}");
        for id in 0..5 {
            let b = nw.connection(ConnId(id)).base();
            let t_c = r134a_backend
                .t_ph("R134a", b.p, b.h)
                .map(|st| st.t - 273.15)
                .unwrap_or(f64::NAN);
            println!(
                "  {:<3} | m={:.3} kg/s | p={:6.3} bar | h={:7.3} kJ/kg | T={:6.2} C",
                b.label, b.m, b.p / 1e5, b.h / 1e3, t_c
            );
        }
        println!(
            "P_comp = {:.2} W | Q_cond = {:.2} W | COP_chaud = {:.3}\n",
            p_comp,
            q_cond,
            q_cond.abs() / p_comp
        );

        nw.export_circuit_svg(assets_dir.join("vc_circuit.svg")).unwrap();
        nw.export_ph_svg(assets_dir.join("vc_ph.svg")).unwrap();
        nw.export_ts_svg(assets_dir.join("vc_ts.svg")).unwrap();
    }

    // -----------------------------------------------------------------------
    // 3. Clausius-Rankine Steam Cycle (Pump -> Boiler -> Turbine -> Condenser -> CycleCloser)
    // -----------------------------------------------------------------------
    {
        let mut nw = make_water_network();
        let pu = nw.add_component(Pump::new(CompId(0), "pump"));
        let sg = nw.add_component(SimpleHeatExchanger::new(CompId(1), "steam_gen"));
        let tb = nw.add_component(Turbine::new(CompId(2), "turbine"));
        let cd = nw.add_component(SimpleHeatExchanger::new(CompId(3), "condenser"));
        let cyc = nw.add_component(CycleCloser::new(CompId(4), "cycle"));

        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(0), "c1", (pu, "out1".into()), (sg, "in1".into()),
        ));
        c1.set_p(5_000_000.0); // 50 bar
        c1.base_mut().fluid = water.clone();

        let mut c2 = Connection::new(ConnectionBase::new(
            ConnId(1), "c2", (sg, "out1".into()), (tb, "in1".into()),
        ));
        c2.set_t(773.15); // 500 C live steam
        c2.base_mut().fluid = water.clone();

        let mut c3 = Connection::new(ConnectionBase::new(
            ConnId(2), "c3", (tb, "out1".into()), (cd, "in1".into()),
        ));
        c3.set_p(100_000.0); // 1 bar exhaust
        c3.base_mut().fluid = water.clone();

        let mut c4 = Connection::new(ConnectionBase::new(
            ConnId(3), "c4", (cd, "out1".into()), (cyc, "in1".into()),
        ));
        c4.set_m(2.0);
        c4.set_t(313.15); // 40 C condensate
        c4.base_mut().fluid = water.clone();

        let mut cc = Connection::new(ConnectionBase::new(
            ConnId(4), "cc", (cyc, "out1".into()), (pu, "in1".into()),
        ));
        cc.base_mut().fluid = water;

        for c in [c1, c2, c3, c4, cc] {
            nw.add_connection(c);
        }

        nw.components[0].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
        nw.components[1].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
        nw.components[2].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);
        nw.components[3].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);
        let p_pump = nw.components[0].comp_var_value(CompVar::Power);
        let q_in = nw.components[1].comp_var_value(CompVar::Heat);
        let p_turb = nw.components[2].comp_var_value(CompVar::Power);
        let q_cond = nw.components[3].comp_var_value(CompVar::Heat);
        let eta_th = (p_turb.abs() - p_pump) / q_in;
        println!("=== [EX3] Cycle de Clausius-Rankine (eau 1 <-> 50 bar, 500 C) ===");
        println!("status = {status:?}");
        for id in 0..5 {
            let b = nw.connection(ConnId(id)).base();
            let t_c = water_backend
                .t_ph("water", b.p, b.h)
                .map(|st| st.t - 273.15)
                .unwrap_or(f64::NAN);
            println!(
                "  {:<3} | m={:.2} kg/s | p={:5.2} bar | h={:8.2} kJ/kg | T={:6.2} C",
                b.label, b.m, b.p / 1e5, b.h / 1e3, t_c
            );
        }
        println!(
            "P_pump = {:.1} kW | Q_in = {:.1} kW | P_turb = {:.1} kW | Q_cond = {:.1} kW | eta_th = {:.2} %\n",
            p_pump / 1e3,
            q_in / 1e3,
            p_turb / 1e3,
            q_cond / 1e3,
            eta_th * 100.0
        );

        nw.export_circuit_svg(assets_dir.join("rankine_circuit.svg")).unwrap();
        nw.export_ts_svg(assets_dir.join("rankine_ts.svg")).unwrap();
    }

    // -----------------------------------------------------------------------
    // 4. Ejector: compare HEM 1D, Elbel 0D, and Keenan/Huang 1D (water steam)
    // -----------------------------------------------------------------------
    {
        let p_m = 500_000.0; // 5 bar motive
        let p_s = 100_000.0; // 1 bar suction
        let h_m = water_backend.h_pt("water", p_m, 473.15).unwrap(); // 200 C steam
        let h_s = water_backend.h_pt("water", p_s, 393.15).unwrap(); // 120 C steam
        let w = 0.40;
        let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut c_m = Connection::new(ConnectionBase::new(
            ConnId(0), "motive", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
        ));
        c_m.set_m(1.0); c_m.set_p(p_m); c_m.set_h(h_m); c_m.base_mut().fluid = fl.clone();

        let mut c_s = Connection::new(ConnectionBase::new(
            ConnId(1), "suction", (CompId(1), "out1".into()), (CompId(2), "in2".into()),
        ));
        c_s.set_m(w); c_s.set_p(p_s); c_s.set_h(h_s); c_s.base_mut().fluid = fl.clone();

        let mut c_o = Connection::new(ConnectionBase::new(
            ConnId(2), "discharge", (CompId(2), "out1".into()), (CompId(3), "in1".into()),
        ));
        c_o.set_m(1.0 + w); c_o.set_p(200_000.0); c_o.set_h((h_m + w * h_s) / (1.0 + w)); c_o.base_mut().fluid = fl;

        let conns = [c_m, c_s, c_o];
        println!("=== [EX4] Ejector (vapeur d'eau 5 bar / 1 bar, w=0.40) ===");
        for mut ej in [
            Ejector::hem(CompId(2), "hem", 0.85, 0.85, 0.85),
            Ejector::elbel(CompId(2), "elbel", 0.25),
            Ejector::keenan_huang(CompId(2), "kh", 0.85, 0.85, 0.85, 1.33),
        ] {
            ej.base.inl = vec![ConnId(0), ConnId(1)];
            ej.base.outl = vec![ConnId(2)];
            let pt = ej.operating_point(&conns, water_backend.as_ref()).unwrap();
            println!(
                "  {:<23} | p_out = {:.3} bar | lift = {:.2}x | h_out = {:.2} kJ/kg | 2nd_law = {}",
                ej.model.id(),
                pt.p_out / 1e5,
                pt.p_out / p_s,
                pt.h_out / 1e3,
                pt.second_law_ok
            );
        }
        println!();
    }

    // -----------------------------------------------------------------------
    // 5. Component residual checks (Pipe, HeatExchanger, Merge, CombustionChamber)
    // -----------------------------------------------------------------------
    {
        // Pipe: 2 kg/s water losing 10 kW
        let mut pipe = Pipe::new(CompId(0), "line");
        pipe.base.inl = vec![ConnId(0)];
        pipe.base.outl = vec![ConnId(1)];
        pipe.set_q(-10_000.0);
        pipe.set_pr(0.95);
        let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (CompId(9), "out1".into()), (CompId(0), "in1".into())));
        c0.set_m(2.0); c0.set_p(200_000.0); c0.set_h(500_000.0);
        let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (CompId(0), "out1".into()), (CompId(9), "in1".into())));
        c1.set_m(2.0); c1.set_p(190_000.0); c1.set_h(495_000.0);
        let r_e = pipe.eval_residual(&EquationKey::EnergyBalance, &[c0.clone(), c1.clone()], water_backend.as_ref()).unwrap();
        let r_p = pipe.eval_residual(&EquationKey::PressureRatio, &[c0, c1], water_backend.as_ref()).unwrap();
        println!("=== [EX5] Vérification de résidus composants ===");
        println!("  Pipe (Q=-10 kW, pr=0.95)          | r_energy = {r_e:.2e} | r_pr = {r_p:.2e}");

        // Two-sided HeatExchanger: hot 1 kg/s (800->600 kJ/kg), cold 2 kg/s (200->300 kJ/kg)
        let mut hx = HeatExchanger::new(CompId(0), "hx");
        hx.base.inl = vec![ConnId(0), ConnId(2)];
        hx.base.outl = vec![ConnId(1), ConnId(3)];
        let mk = |id, m, p, h| {
            let mut c = Connection::new(ConnectionBase::new(ConnId(id), "c", (CompId(0), "out1".into()), (CompId(1), "in1".into())));
            c.set_m(m); c.set_p(p); c.set_h(h);
            c.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);
            c
        };
        let hx_conns = [mk(0, 1.0, 2e5, 800e3), mk(1, 1.0, 2e5, 600e3), mk(2, 2.0, 2e5, 200e3), mk(3, 2.0, 2e5, 300e3)];
        let r_hx = hx.eval_residual(&EquationKey::EnergyBalanceConstraints, &hx_conns, water_backend.as_ref()).unwrap();
        println!("  HeatExchanger (Q1=-200kW, Q2=+200kW) | r_energy = {r_hx:.2e}");

        // Merge: 1 kg/s @ 400 kJ/kg + 3 kg/s @ 200 kJ/kg -> 4 kg/s @ 250 kJ/kg
        let mut mg = Merge::new(CompId(0), "merge");
        mg.base.inl = vec![ConnId(0), ConnId(1)];
        mg.base.outl = vec![ConnId(2)];
        let mg_conns = [mk(0, 1.0, 2e5, 400e3), mk(1, 3.0, 2e5, 200e3), mk(2, 4.0, 2e5, 250e3)];
        let r_mg_m = mg.eval_residual(&EquationKey::FluidBalance, &mg_conns, water_backend.as_ref()).unwrap();
        let r_mg_e = mg.eval_residual(&EquationKey::EnergyBalanceConstraints, &mg_conns, water_backend.as_ref()).unwrap();
        println!("  Merge (1+3 -> 4 kg/s, h_out=250kJ/kg)| r_mass   = {r_mg_m:.2e} | r_energy = {r_mg_e:.2e}");

        // CombustionChamber mass balance
        let mut cc = CombustionChamber::new(CompId(0), "cc");
        cc.base.inl = vec![ConnId(0), ConnId(1)];
        cc.base.outl = vec![ConnId(2)];
        let cc_conns = [mk(0, 17.2, 1e5, 300e3), mk(1, 1.0, 1e5, 900e3), mk(2, 18.2, 1e5, 3e6)];
        let r_cc = cc.eval_residual(&EquationKey::MassFlowEquality, &cc_conns, water_backend.as_ref()).unwrap();
        println!("  CombustionChamber (17.2+1.0 -> 18.2) | r_mass   = {r_cc:.2e}");
    }
}
