//! Benchmark comparing sequential vs. parallel and cold-start vs. warm-start
//! parameter sweeps.
//!
//! Run pure-Rust (IAPWS-IF97) benchmarks in release mode:
//!   cargo run --release --example sweep_bench
//!
//! Run with CoolProp FFI enabled (adds the R134a vapour-compression benchmark):
//!   RUSTFLAGS="-L /tmp/CoolProp/build -C link-arg=-Wl,-rpath,/tmp/CoolProp/build" \
//!     cargo run --release --features coolprop --example sweep_bench

use std::time::{Duration, Instant};

use tesrust::components::{
    CompId, CompVar, CycleCloser, HeatExchanger, Pump, SimpleHeatExchanger, Sink, Source, Turbine,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::Network;
use tesrust::sweep::{sweep, sweep_parallel_cold, sweep_sequential_cold, sweep_sequential_warm};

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

/// Coupled nonlinear two-sided water/water HeatExchanger with specified UA.
fn build_if97_coupled_hx() -> Network {
    let mut nw = Network::if97();
    let sh = nw.add_component(Source::new(CompId(0), "hot_in"));
    let sc = nw.add_component(Source::new(CompId(1), "cold_in"));
    let hx = nw.add_component(HeatExchanger::new(CompId(2), "hx"));
    let kh = nw.add_component(Sink::new(CompId(3), "hot_out"));
    let kc = nw.add_component(Sink::new(CompId(4), "cold_out"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut h_in = Connection::new(ConnectionBase::new(
        ConnId(0),
        "h_in",
        (sh, "out1".into()),
        (hx, "in1".into()),
    ));
    h_in.set_m(1.5);
    h_in.set_p(300_000.0);
    h_in.set_t(363.15);
    h_in.base_mut().fluid = water.clone();

    let mut c_in = Connection::new(ConnectionBase::new(
        ConnId(1),
        "c_in",
        (sc, "out1".into()),
        (hx, "in2".into()),
    ));
    c_in.set_m(2.0);
    c_in.set_p(200_000.0);
    c_in.set_t(293.15);
    c_in.base_mut().fluid = water.clone();

    let mut h_out = Connection::new(ConnectionBase::new(
        ConnId(2),
        "h_out",
        (hx, "out1".into()),
        (kh, "in1".into()),
    ));
    h_out.set_p(295_000.0);
    h_out.base_mut().fluid = water.clone();

    let mut c_out = Connection::new(ConnectionBase::new(
        ConnId(3),
        "c_out",
        (hx, "out2".into()),
        (kc, "in1".into()),
    ));
    c_out.set_p(195_000.0);
    c_out.base_mut().fluid = water;

    for c in [h_in, c_in, h_out, c_out] {
        nw.add_connection(c);
    }

    nw.components[2]
        .as_any_mut()
        .downcast_mut::<HeatExchanger>()
        .unwrap()
        .set_ua(8_000.0);
    nw
}

#[cfg(feature = "coolprop")]
fn build_coolprop_vc() -> Network {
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

fn time_median<T>(repeats: usize, mut f: impl FnMut() -> T) -> (Duration, T) {
    let mut times = Vec::with_capacity(repeats);
    let mut last = None;
    for _ in 0..repeats {
        let t0 = Instant::now();
        let out = f();
        times.push(t0.elapsed());
        last = Some(out);
    }
    times.sort();
    (times[times.len() / 2], last.unwrap())
}

fn summarize(
    name: &str,
    values: &[f64],
    chunk: usize,
    repeats: usize,
    build: impl Fn() -> Network + Sync,
    apply: impl Fn(&mut Network, f64) + Sync,
    extract: impl Fn(&Network) -> (f64, usize) + Sync,
) {
    let threads = rayon::current_num_threads();
    println!("=== {name} (N = {}, chunk = {chunk}, rayon threads = {threads}) ===", values.len());

    // One untimed warm-up pass to initialize thread pool & library caches.
    let _ = sweep(values, chunk, &build, &apply, &extract);

    let (t_sc, r_sc) = time_median(repeats, || {
        sweep_sequential_cold(values, "design", &build, &apply, &extract)
    });
    let (t_sw, r_sw) = time_median(repeats, || {
        sweep_sequential_warm(values, "design", &build, &apply, &extract)
    });
    let (t_pc, r_pc) = time_median(repeats, || {
        sweep_parallel_cold(values, "design", &build, &apply, &extract)
    });
    let (t_pw, r_pw) = time_median(repeats, || {
        sweep(values, chunk, &build, &apply, &extract)
    });

    // Sanity check exact numerical agreement.
    let mut max_rel = 0.0_f64;
    for (a, b) in r_sc.iter().zip(r_pw.iter()) {
        let va = a.unwrap().0;
        let vb = b.unwrap().0;
        max_rel = max_rel.max((va - vb).abs() / va.abs().max(1e-30));
    }
    assert!(max_rel < 1e-9, "mismatch between seq_cold and par_warm: {max_rel:.3e}");

    let iters = |r: &[Option<(f64, usize)>]| -> usize {
        r.iter().filter_map(|o| o.map(|(_, it)| it)).sum()
    };
    let sc_ms = t_sc.as_secs_f64() * 1e3;
    let sw_ms = t_sw.as_secs_f64() * 1e3;
    let pc_ms = t_pc.as_secs_f64() * 1e3;
    let pw_ms = t_pw.as_secs_f64() * 1e3;

    println!(
        "  {:<18} | {:>9} | {:>10} | {:>9} | {:>11}",
        "Mode", "Time (ms)", "Total iter", "Iter/pt", "Speedup"
    );
    println!("  {}", "-".repeat(69));
    for (label, ms, it) in [
        ("sequential cold", sc_ms, iters(&r_sc)),
        ("sequential warm", sw_ms, iters(&r_sw)),
        ("parallel cold", pc_ms, iters(&r_pc)),
        ("parallel warm", pw_ms, iters(&r_pw)),
    ] {
        println!(
            "  {:<18} | {:>9.2} | {:>10} | {:>9.2} | {:>10.2}x",
            label,
            ms,
            it,
            it as f64 / values.len() as f64,
            sc_ms / ms
        );
    }
    println!("  max rel diff (par_warm vs seq_cold) = {max_rel:.2e}\n");
}

fn main() {
    let n = 200usize;
    let chunk = (n / rayon::current_num_threads().max(1)).max(1);

    // 1. Pure-Rust IF97 Clausius-Rankine steam cycle (pressure sweep 20..100 bar)
    let p_rankine: Vec<f64> = (0..n)
        .map(|i| (20.0 + 80.0 * (i as f64) / ((n - 1) as f64)) * 1e5)
        .collect();
    summarize(
        "IF97 Clausius-Rankine (p sweep 20..100 bar)",
        &p_rankine,
        chunk,
        5,
        build_if97_rankine,
        |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
        |nw| (nw.components[2].comp_var_value(CompVar::Power), nw.last_iterations()),
    );

    // 2. Pure-Rust IF97 coupled two-sided HeatExchanger (hot inlet T sweep 330..370 K)
    let t_hx: Vec<f64> = (0..n)
        .map(|i| 330.0 + 40.0 * (i as f64) / ((n - 1) as f64))
        .collect();
    summarize(
        "IF97 Coupled Two-Sided HeatExchanger (T_hot sweep)",
        &t_hx,
        chunk,
        5,
        build_if97_coupled_hx,
        |nw, t| nw.connection_mut(ConnId(0)).set_t(t),
        |nw| (nw.connection(ConnId(3)).base().h, nw.last_iterations()),
    );

    // 3. CoolProp R134a vapour-compression cycle (condensation pressure sweep 8..18 bar)
    #[cfg(feature = "coolprop")]
    {
        let p_vc: Vec<f64> = (0..n)
            .map(|i| (8.0 + 10.0 * (i as f64) / ((n - 1) as f64)) * 1e5)
            .collect();
        summarize(
            "CoolProp R134a VC Cycle (p_cond sweep 8..18 bar)",
            &p_vc,
            chunk,
            5,
            build_coolprop_vc,
            |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
            |nw| (nw.components[0].comp_var_value(CompVar::Power), nw.last_iterations()),
        );
    }
}
