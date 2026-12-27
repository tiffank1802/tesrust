//! Integration tests verifying that parallel warm-start parameter sweeps
//! (`tesrust::sweep::sweep`) match sequential cold-start results point-for-point
//! across both pure-Rust (`IF97Backend`) and FFI (`CoolPropBackend`) networks.

use tesrust::components::{
    CompId, CompVar, CycleCloser, Pump, SimpleHeatExchanger, Turbine,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::Network;
use tesrust::sweep::{
    sweep, sweep_2d, sweep_mode, sweep_parallel_cold, sweep_sequential_cold, sweep_sequential_warm,
};

#[derive(Debug, Clone)]
struct CycleSnapshot {
    conns: Vec<(f64, f64, f64, f64, f64)>, // (m, p, h, T, s)
    comp_pq: Vec<(f64, f64)>,              // (P, Q)
    iterations: usize,
}

fn snapshot(nw: &Network) -> CycleSnapshot {
    let conns = nw
        .connections
        .iter()
        .map(|c| {
            let b = c.base();
            (b.m, b.p, b.h, b.t, b.s)
        })
        .collect();
    let comp_pq = nw
        .components
        .iter()
        .map(|c| {
            (
                c.comp_var_value(CompVar::Power),
                c.comp_var_value(CompVar::Heat),
            )
        })
        .collect();
    CycleSnapshot {
        conns,
        comp_pq,
        iterations: nw.last_iterations(),
    }
}

fn assert_rel_close(label: &str, got: f64, want: f64, rtol: f64) {
    if want.is_nan() {
        assert!(got.is_nan(), "{label}: expected NaN, got {got}");
        return;
    }
    let diff = (got - want).abs();
    let ok = if want.abs() < 1e-12 {
        diff < 1e-12
    } else {
        diff / want.abs() < rtol
    };
    assert!(
        ok,
        "{label}: got={got:.12e}, want={want:.12e}, rel={:.3e} >= {rtol:.1e}",
        diff / want.abs().max(1e-30)
    );
}

fn assert_snapshots_equal(
    ctx: &str,
    a: &[Option<CycleSnapshot>],
    b: &[Option<CycleSnapshot>],
    rtol: f64,
) {
    assert_eq!(a.len(), b.len(), "{ctx}: length mismatch");
    for (idx, (sa, sb)) in a.iter().zip(b.iter()).enumerate() {
        match (sa, sb) {
            (None, None) => {}
            (Some(ga), Some(wb)) => {
                assert_eq!(ga.conns.len(), wb.conns.len());
                for (ci, (&(m1, p1, h1, t1, s1), &(m2, p2, h2, t2, s2))) in
                    ga.conns.iter().zip(wb.conns.iter()).enumerate()
                {
                    assert_rel_close(&format!("{ctx}[{idx}].c{ci}.m"), m1, m2, rtol);
                    assert_rel_close(&format!("{ctx}[{idx}].c{ci}.p"), p1, p2, rtol);
                    assert_rel_close(&format!("{ctx}[{idx}].c{ci}.h"), h1, h2, rtol);
                    assert_rel_close(&format!("{ctx}[{idx}].c{ci}.T"), t1, t2, rtol);
                    assert_rel_close(&format!("{ctx}[{idx}].c{ci}.s"), s1, s2, rtol);
                }
                assert_eq!(ga.comp_pq.len(), wb.comp_pq.len());
                for (ki, (&(p1, q1), &(p2, q2))) in
                    ga.comp_pq.iter().zip(wb.comp_pq.iter()).enumerate()
                {
                    assert_rel_close(&format!("{ctx}[{idx}].comp{ki}.P"), p1, p2, rtol);
                    assert_rel_close(&format!("{ctx}[{idx}].comp{ki}.Q"), q1, q2, rtol);
                }
            }
            (lhs, rhs) => panic!(
                "{ctx}[{idx}]: convergence mismatch (lhs={}, rhs={})",
                lhs.is_some(),
                rhs.is_some()
            ),
        }
    }
}

fn build_if97_rankine() -> Network {
    let mut nw = Network::if97();
    let pu = nw.add_component(Pump::new(CompId(0), "pump"));
    let sg = nw.add_component(SimpleHeatExchanger::new(CompId(1), "steam_gen"));
    let tb = nw.add_component(Turbine::new(CompId(2), "turbine"));
    let cd = nw.add_component(SimpleHeatExchanger::new(CompId(3), "condenser"));
    let cyc = nw.add_component(CycleCloser::new(CompId(4), "cycle"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c1 = Connection::new(ConnectionBase::new(
        ConnId(0),
        "c1",
        (pu, "out1".into()),
        (sg, "in1".into()),
    ));
    c1.set_p(5_000_000.0);
    c1.base_mut().fluid = water.clone();

    let mut c2 = Connection::new(ConnectionBase::new(
        ConnId(1),
        "c2",
        (sg, "out1".into()),
        (tb, "in1".into()),
    ));
    c2.set_t(773.15);
    c2.base_mut().fluid = water.clone();

    let mut c3 = Connection::new(ConnectionBase::new(
        ConnId(2),
        "c3",
        (tb, "out1".into()),
        (cd, "in1".into()),
    ));
    c3.set_p(100_000.0);
    c3.base_mut().fluid = water.clone();

    let mut c4 = Connection::new(ConnectionBase::new(
        ConnId(3),
        "c4",
        (cd, "out1".into()),
        (cyc, "in1".into()),
    ));
    c4.set_m(2.0);
    c4.set_t(313.15);
    c4.base_mut().fluid = water.clone();

    let mut cc = Connection::new(ConnectionBase::new(
        ConnId(4),
        "cc",
        (cyc, "out1".into()),
        (pu, "in1".into()),
    ));
    cc.base_mut().fluid = water;

    for c in [c1, c2, c3, c4, cc] {
        nw.add_connection(c);
    }

    nw.components[0]
        .as_any_mut()
        .downcast_mut::<Pump>()
        .unwrap()
        .set_eta_s(0.80);
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<SimpleHeatExchanger>()
        .unwrap()
        .set_pr(1.0);
    nw.components[2]
        .as_any_mut()
        .downcast_mut::<Turbine>()
        .unwrap()
        .set_eta_s(0.85);
    nw.components[3]
        .as_any_mut()
        .downcast_mut::<SimpleHeatExchanger>()
        .unwrap()
        .set_pr(1.0);
    nw
}

#[test]
fn if97_rankine_parallel_warm_equals_sequential_cold() {
    let pressures: Vec<f64> = (0..64).map(|i| (20.0 + i as f64) * 1e5).collect();

    let seq_cold = sweep_sequential_cold(
        &pressures,
        "design",
        build_if97_rankine,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );
    let seq_warm = sweep_sequential_warm(
        &pressures,
        "design",
        build_if97_rankine,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );
    let par_cold = sweep_parallel_cold(
        &pressures,
        "design",
        build_if97_rankine,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );
    let par_warm = sweep(
        &pressures,
        8,
        build_if97_rankine,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );

    assert!(seq_cold.iter().all(|o| o.is_some()));
    assert_snapshots_equal("if97 seq_warm vs seq_cold", &seq_warm, &seq_cold, 1e-9);
    assert_snapshots_equal("if97 par_cold vs seq_cold", &par_cold, &seq_cold, 1e-9);
    assert_snapshots_equal("if97 par_warm vs seq_cold", &par_warm, &seq_cold, 1e-9);

    let cold_iters: usize = seq_cold
        .iter()
        .filter_map(|o| o.as_ref().map(|s| s.iterations))
        .sum();
    let warm_iters: usize = par_warm
        .iter()
        .filter_map(|o| o.as_ref().map(|s| s.iterations))
        .sum();
    assert!(
        warm_iters < cold_iters,
        "parallel warm start should use fewer total Newton iterations than cold start: warm={warm_iters}, cold={cold_iters}"
    );
}

#[test]
fn if97_rankine_sweep_with_mid_chunk_failures_matches_sequential_cold() {
    // Mix valid live-steam temperatures with out-of-range temperatures (> 1073.15 K
    // and < 273.15 K) inside chunks to verify clean rebuilds and exact parity.
    let temps: Vec<f64> = vec![
        680.0, 700.0, 1500.0, 720.0, 740.0, 760.0, 780.0, 120.0,
        800.0, 820.0, 840.0, 1400.0, 860.0, 880.0, 900.0, 920.0,
    ];

    let seq_cold = sweep_sequential_cold(
        &temps,
        "design",
        build_if97_rankine,
        |nw, t| nw.connection_mut(ConnId(1)).set_t(t),
        snapshot,
    );
    let par_warm = sweep(
        &temps,
        5,
        build_if97_rankine,
        |nw, t| nw.connection_mut(ConnId(1)).set_t(t),
        snapshot,
    );

    assert!(par_warm[2].is_none());
    assert!(par_warm[7].is_none());
    assert!(par_warm[11].is_none());
    assert_eq!(par_warm.iter().filter(|o| o.is_some()).count(), 13);
    assert_snapshots_equal("if97 failed-point parity", &par_warm, &seq_cold, 1e-9);
}

#[test]
fn if97_rankine_sweep_2d_equals_sequential_cold() {
    let pressures = [25e5, 45e5, 65e5, 85e5];
    let temps = [680.0, 740.0, 1500.0, 800.0, 860.0];

    let grid = sweep_2d(
        &pressures,
        &temps,
        "design",
        build_if97_rankine,
        |nw, p, t| {
            nw.connection_mut(ConnId(0)).set_p(p);
            nw.connection_mut(ConnId(1)).set_t(t);
        },
        snapshot,
    );

    assert_eq!(grid.len(), pressures.len());
    for (ix, &p) in pressures.iter().enumerate() {
        let row_ref = sweep_sequential_cold(
            &temps,
            "design",
            build_if97_rankine,
            |nw, t| {
                nw.connection_mut(ConnId(0)).set_p(p);
                nw.connection_mut(ConnId(1)).set_t(t);
            },
            snapshot,
        );
        assert_snapshots_equal(&format!("if97 sweep_2d row {ix}"), &grid[ix], &row_ref, 1e-9);
    }
}

#[test]
fn if97_offdesign_sweep_mode_equals_sequential_cold() {
    use tesrust::characteristics::load_default_char_line;
    use tesrust::components::{Pipe, Sink, Source};
    use tesrust::solver::{DesignOffdesignRule, Status};

    let build_designed = || {
        let mut nw = Network::if97();
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let pu = nw.add_component(Pump::new(CompId(1), "pump"));
        let pi = nw.add_component(Pipe::new(CompId(2), "pipe"));
        let snk = nw.add_component(Sink::new(CompId(3), "snk"));

        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);
        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "c0",
            (src, "out1".into()),
            (pu, "in1".into()),
        ));
        c0.set_m(2.0);
        c0.set_p(1e5);
        c0.set_t(293.15);
        c0.base_mut().fluid = water.clone();

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(1),
            "c1",
            (pu, "out1".into()),
            (pi, "in1".into()),
        ));
        c1.set_p(5e5);
        c1.base_mut().fluid = water.clone();

        let mut c2 = Connection::new(ConnectionBase::new(
            ConnId(2),
            "c2",
            (pi, "out1".into()),
            (snk, "in1".into()),
        ));
        c2.base_mut().fluid = water;

        for c in [c0, c1, c2] {
            nw.add_connection(c);
        }
        nw.components[1]
            .as_any_mut()
            .downcast_mut::<Pump>()
            .unwrap()
            .set_eta_s(0.80);
        let pipe = nw.components[2]
            .as_any_mut()
            .downcast_mut::<Pipe>()
            .unwrap();
        pipe.set_pr(0.95);
        pipe.set_q(0.0);

        nw.add_offdesign_rule(DesignOffdesignRule::PumpToEtaSChar(
            pu,
            load_default_char_line("Pump", "eta_s_char").unwrap(),
        ));
        nw.add_offdesign_rule(DesignOffdesignRule::PipeToZeta(pi));
        assert_eq!(nw.solve("design").unwrap(), Status::Success);
        nw
    };

    let flows: Vec<f64> = (0..12).map(|i| 0.8 + 0.2 * i as f64).collect();
    let seq_cold = sweep_sequential_cold(
        &flows,
        "offdesign",
        build_designed,
        |nw, m| nw.connection_mut(ConnId(0)).set_m(m),
        snapshot,
    );
    let par_warm = sweep_mode(
        &flows,
        4,
        "offdesign",
        build_designed,
        |nw, m| nw.connection_mut(ConnId(0)).set_m(m),
        snapshot,
    );

    assert!(par_warm.iter().all(|o| o.is_some()));
    assert_snapshots_equal("if97 offdesign sweep", &par_warm, &seq_cold, 1e-9);
    // Higher mass flow through fixed zeta increases pressure drop (lower outlet pressure).
    let p_low_m = par_warm.first().unwrap().as_ref().unwrap().conns[2].1;
    let p_high_m = par_warm.last().unwrap().as_ref().unwrap().conns[2].1;
    assert!(p_high_m < p_low_m, "expected larger dp at higher flow: {p_high_m} vs {p_low_m}");
}

#[cfg(feature = "coolprop")]
fn build_coolprop_vc_design() -> Network {
    use tesrust::components::{Compressor, Valve};

    let mut nw = Network::coolprop();
    let comp = nw.add_component(Compressor::new(CompId(0), "compressor"));
    let cond = nw.add_component(SimpleHeatExchanger::new(CompId(1), "condenser"));
    let valve = nw.add_component(Valve::new(CompId(2), "valve"));
    let evap = nw.add_component(SimpleHeatExchanger::new(CompId(3), "evaporator"));
    let cyc = nw.add_component(CycleCloser::new(CompId(4), "cycle"));

    let r134a = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

    let mut c1 = Connection::new(ConnectionBase::new(
        ConnId(0),
        "c1",
        (comp, "out1".into()),
        (cond, "in1".into()),
    ));
    c1.set_p(1_200_000.0);
    c1.base_mut().fluid = r134a.clone();

    let mut c2 = Connection::new(ConnectionBase::new(
        ConnId(1),
        "c2",
        (cond, "out1".into()),
        (valve, "in1".into()),
    ));
    c2.base_mut().fluid = r134a.clone();

    let mut c3 = Connection::new(ConnectionBase::new(
        ConnId(2),
        "c3",
        (valve, "out1".into()),
        (evap, "in1".into()),
    ));
    c3.base_mut().fluid = r134a.clone();

    let mut c4 = Connection::new(ConnectionBase::new(
        ConnId(3),
        "c4",
        (evap, "out1".into()),
        (cyc, "in1".into()),
    ));
    c4.set_m(0.05);
    c4.set_t(283.15);
    c4.base_mut().fluid = r134a.clone();

    let mut cc = Connection::new(ConnectionBase::new(
        ConnId(4),
        "cc",
        (cyc, "out1".into()),
        (comp, "in1".into()),
    ));
    cc.base_mut().fluid = r134a;

    for c in [c1, c2, c3, c4, cc] {
        nw.add_connection(c);
    }

    nw.components[0]
        .as_any_mut()
        .downcast_mut::<Compressor>()
        .unwrap()
        .set_eta_s(0.80);
    nw.components[1]
        .as_any_mut()
        .downcast_mut::<SimpleHeatExchanger>()
        .unwrap()
        .set_pr(0.98);
    nw.components[2]
        .as_any_mut()
        .downcast_mut::<Valve>()
        .unwrap()
        .set_pr(0.30);
    let e = nw.components[3]
        .as_any_mut()
        .downcast_mut::<SimpleHeatExchanger>()
        .unwrap();
    e.set_pr(0.97);
    e.set_q(5.0);
    nw
}

#[cfg(feature = "coolprop")]
#[test]
fn coolprop_vc_design_parallel_warm_equals_sequential_cold() {
    // Sweep condensation pressure across 48 points (9.0 bar -> 18.4 bar)
    // plus an invalid negative pressure inside a chunk to test rebuild.
    let mut pressures: Vec<f64> = (0..48).map(|i| (9.0 + 0.2 * i as f64) * 1e5).collect();
    pressures[20] = -1e5;

    let seq_cold = sweep_sequential_cold(
        &pressures,
        "design",
        build_coolprop_vc_design,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );
    let seq_warm = sweep_sequential_warm(
        &pressures,
        "design",
        build_coolprop_vc_design,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );
    let par_cold = sweep_parallel_cold(
        &pressures,
        "design",
        build_coolprop_vc_design,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );
    let par_warm = sweep(
        &pressures,
        8,
        build_coolprop_vc_design,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        snapshot,
    );

    assert!(par_warm[20].is_none());
    assert_eq!(par_warm.iter().filter(|o| o.is_some()).count(), 47);
    assert_snapshots_equal("coolprop vc seq_warm vs seq_cold", &seq_warm, &seq_cold, 1e-9);
    assert_snapshots_equal("coolprop vc par_cold vs seq_cold", &par_cold, &seq_cold, 1e-9);
    assert_snapshots_equal("coolprop vc par_warm vs seq_cold", &par_warm, &seq_cold, 1e-9);

    let cold_iters: usize = seq_cold
        .iter()
        .filter_map(|o| o.as_ref().map(|s| s.iterations))
        .sum();
    let warm_iters: usize = par_warm
        .iter()
        .filter_map(|o| o.as_ref().map(|s| s.iterations))
        .sum();
    assert!(
        warm_iters < cold_iters,
        "CoolProp parallel warm start should reduce iterations: warm={warm_iters}, cold={cold_iters}"
    );
}
