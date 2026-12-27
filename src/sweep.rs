//! Parallel parameter sweeps with chunked warm starts via `rayon`.
//!
//! Each parallel chunk builds one independent [`Network`] via `build`, solves
//! consecutive parameter values in place (reusing the previous converged
//! solution as the Newton starting guess), and rebuilds a fresh [`Network`]
//! whenever a point fails to converge so a diverged state is never carried
//! into subsequent points.
//!
//! Because each chunk owns its own [`Network`], [`Network`] does not need to
//! be `Send`; the user closures `build`, `apply`, and `extract` only need to
//! be `Sync`, and output ordering is strictly identical to `values`.

use crate::solver::{Network, Status};
use rayon::prelude::*;

/// Run a parallel `"design"` parameter sweep with chunked warm starts.
///
/// - `values`: parameter grid to evaluate (returned results preserve this exact order).
/// - `chunk`: number of consecutive points solved sequentially per worker
///   [`Network`] (clamped to `>= 1`). Larger chunks amortize network setup
///   and maximize warm-start reuse; smaller chunks increase parallelism.
/// - `build`: builds a fresh [`Network`] (called once per chunk and after any failed point).
/// - `apply`: mutates the [`Network`] for a given parameter value.
/// - `extract`: extracts the desired output `T` from a converged [`Network`].
///
/// Returns `Some(T)` for points that converge with [`Status::Success`], and
/// `None` for points that fail or error (triggering a clean `build()` before
/// the next point in the chunk).
pub fn sweep<T: Send>(
    values: &[f64],
    chunk: usize,
    build: impl Fn() -> Network + Sync,
    apply: impl Fn(&mut Network, f64) + Sync,
    extract: impl Fn(&Network) -> T + Sync,
) -> Vec<Option<T>> {
    sweep_mode(values, chunk, "design", build, apply, extract)
}

/// Run a parallel parameter sweep in an explicit solver mode (`"design"` or
/// `"offdesign"`) with chunked warm starts.
pub fn sweep_mode<T: Send>(
    values: &[f64],
    chunk: usize,
    mode: &str,
    build: impl Fn() -> Network + Sync,
    apply: impl Fn(&mut Network, f64) + Sync,
    extract: impl Fn(&Network) -> T + Sync,
) -> Vec<Option<T>> {
    if values.is_empty() {
        return Vec::new();
    }
    let chunk_size = chunk.max(1);
    values
        .par_chunks(chunk_size)
        .flat_map_iter(|part| {
            let mut nw = build();
            part.iter()
                .map(|&v| {
                    apply(&mut nw, v);
                    if matches!(nw.solve(mode), Ok(Status::Success)) {
                        Some(extract(&nw))
                    } else {
                        nw = build(); // never carry a diverged state into the next point
                        None
                    }
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

/// Sequential cold-start parameter sweep (`build()` fresh on every point).
///
/// Useful as a reference baseline to verify warm-start equivalence and measure
/// speedups.
pub fn sweep_sequential_cold<T>(
    values: &[f64],
    mode: &str,
    build: impl Fn() -> Network,
    apply: impl Fn(&mut Network, f64),
    extract: impl Fn(&Network) -> T,
) -> Vec<Option<T>> {
    values
        .iter()
        .map(|&v| {
            let mut nw = build();
            apply(&mut nw, v);
            if matches!(nw.solve(mode), Ok(Status::Success)) {
                Some(extract(&nw))
            } else {
                None
            }
        })
        .collect()
}

/// Sequential warm-start parameter sweep (single [`Network`] reused across all
/// points, rebuilt after any failed point).
pub fn sweep_sequential_warm<T>(
    values: &[f64],
    mode: &str,
    build: impl Fn() -> Network,
    apply: impl Fn(&mut Network, f64),
    extract: impl Fn(&Network) -> T,
) -> Vec<Option<T>> {
    let mut nw = build();
    values
        .iter()
        .map(|&v| {
            apply(&mut nw, v);
            if matches!(nw.solve(mode), Ok(Status::Success)) {
                Some(extract(&nw))
            } else {
                nw = build();
                None
            }
        })
        .collect()
}

/// Parallel cold-start parameter sweep (`build()` fresh on every point across
/// `rayon` workers).
pub fn sweep_parallel_cold<T: Send>(
    values: &[f64],
    mode: &str,
    build: impl Fn() -> Network + Sync,
    apply: impl Fn(&mut Network, f64) + Sync,
    extract: impl Fn(&Network) -> T + Sync,
) -> Vec<Option<T>> {
    values
        .par_iter()
        .map(|&v| {
            let mut nw = build();
            apply(&mut nw, v);
            if matches!(nw.solve(mode), Ok(Status::Success)) {
                Some(extract(&nw))
            } else {
                None
            }
        })
        .collect()
}

/// Run a parallel 2D parameter sweep over the Cartesian grid `xs × ys`.
///
/// Each outer coordinate `x` runs in parallel on `rayon` with its own
/// [`Network`], sweeping `ys` sequentially with warm starts and rebuilding via
/// `build()` after any failed point. The returned matrix preserves exact
/// `[ix][iy]` input ordering (`result.len() == xs.len()`,
/// `result[ix].len() == ys.len()`).
pub fn sweep_2d<T: Send>(
    xs: &[f64],
    ys: &[f64],
    mode: &str,
    build: impl Fn() -> Network + Sync,
    apply: impl Fn(&mut Network, f64, f64) + Sync,
    extract: impl Fn(&Network) -> T + Sync,
) -> Vec<Vec<Option<T>>> {
    if xs.is_empty() {
        return Vec::new();
    }
    xs.par_iter()
        .map(|&x| {
            let mut nw = build();
            ys.iter()
                .map(|&y| {
                    apply(&mut nw, x, y);
                    if matches!(nw.solve(mode), Ok(Status::Success)) {
                        Some(extract(&nw))
                    } else {
                        nw = build();
                        None
                    }
                })
                .collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::{
        CompId, CompVar, CycleCloser, Pump, SimpleHeatExchanger, Turbine,
    };
    use crate::connections::{ConnId, Connection, ConnectionBase};
    use crate::data::FluidComposition;

    /// Build a pure-Rust IAPWS-IF97 Clausius–Rankine steam cycle:
    /// Pump -> SteamGenerator (500 °C) -> Turbine (eta_s = 0.85) -> Condenser (40 °C) -> CycleCloser.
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
        c2.set_t(773.15); // 500 °C
        c2.base_mut().fluid = water.clone();

        let mut c3 = Connection::new(ConnectionBase::new(
            ConnId(2),
            "c3",
            (tb, "out1".into()),
            (cd, "in1".into()),
        ));
        c3.set_p(100_000.0); // 1 bar
        c3.base_mut().fluid = water.clone();

        let mut c4 = Connection::new(ConnectionBase::new(
            ConnId(3),
            "c4",
            (cd, "out1".into()),
            (cyc, "in1".into()),
        ));
        c4.set_m(2.0);
        c4.set_t(313.15); // 40 °C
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
    fn warm_start_updates_derived_enthalpies_and_reduces_iterations() {
        // Sweep live-steam pressure (which changes c2.p -> c2.h(p, 500 C) AND
        // shifts every free enthalpy/power variable in the cycle).
        let pressures: Vec<f64> = (0..12).map(|i| (30.0 + 4.0 * i as f64) * 1e5).collect();

        let cold = sweep_sequential_cold(
            &pressures,
            "design",
            build_if97_rankine,
            |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
            |nw| {
                (
                    nw.connection(ConnId(1)).base().h,
                    nw.components[2].comp_var_value(CompVar::Power),
                    nw.last_iterations(),
                )
            },
        );
        let warm = sweep_sequential_warm(
            &pressures,
            "design",
            build_if97_rankine,
            |nw, p| nw.connection_mut(ConnId(0)).set_p(p),
            |nw| {
                (
                    nw.connection(ConnId(1)).base().h,
                    nw.components[2].comp_var_value(CompVar::Power),
                    nw.last_iterations(),
                )
            },
        );

        let mut cold_iters = 0usize;
        let mut warm_iters = 0usize;
        for (idx, (c, w)) in cold.iter().zip(warm.iter()).enumerate() {
            let (hc, pc, ic) = c.expect("cold solve should succeed");
            let (hw, pw, iw) = w.expect("warm solve should succeed");
            assert!(
                (hc - hw).abs() / hc.abs() < 1e-12,
                "point {idx}: derived c2.h mismatch cold={hc} warm={hw}"
            );
            assert!(
                (pc - pw).abs() / pc.abs() < 1e-10,
                "point {idx}: turbine power mismatch cold={pc} warm={pw}"
            );
            cold_iters += ic;
            warm_iters += iw;
        }
        assert!(
            warm_iters < cold_iters,
            "expected warm start to use fewer Newton iterations: warm={warm_iters}, cold={cold_iters}"
        );
    }

    #[test]
    fn warm_start_updates_swept_temperature_accurately() {
        let temps: Vec<f64> = vec![673.15, 723.15, 773.15, 823.15, 873.15];
        let cold = sweep_sequential_cold(
            &temps,
            "design",
            build_if97_rankine,
            |nw, t| nw.connection_mut(ConnId(1)).set_t(t),
            |nw| nw.components[2].comp_var_value(CompVar::Power),
        );
        let warm = sweep(
            &temps,
            3,
            build_if97_rankine,
            |nw, t| nw.connection_mut(ConnId(1)).set_t(t),
            |nw| nw.components[2].comp_var_value(CompVar::Power),
        );
        for (i, (c, w)) in cold.iter().zip(warm.iter()).enumerate() {
            let cv = c.unwrap();
            let wv = w.unwrap();
            assert!(
                (cv - wv).abs() / cv.abs() < 1e-10,
                "T sweep point {i}: cold={cv}, warm={wv}"
            );
        }
    }

    #[test]
    fn sweep_rebuilds_after_failed_point_and_preserves_order() {
        // Insert an out-of-range temperature (1500 K > IF97 T_max = 1073.15 K)
        // in the middle of a chunk to force failure and clean rebuild.
        let temps = vec![700.0, 750.0, 1500.0, 800.0, 850.0, 900.0];
        let res = sweep(
            &temps,
            6, // all in one chunk so the rebuild happens mid-chunk
            build_if97_rankine,
            |nw, t| nw.connection_mut(ConnId(1)).set_t(t),
            |nw| {
                (
                    nw.connection(ConnId(1)).base().t,
                    nw.components[2].comp_var_value(CompVar::Power),
                )
            },
        );
        assert_eq!(res.len(), temps.len());
        assert!(res[0].is_some());
        assert!(res[1].is_some());
        assert!(res[2].is_none(), "out-of-range T=1500 K must fail cleanly");
        assert!(res[3].is_some(), "point after failure must recover via rebuild");
        assert!(res[4].is_some());
        assert!(res[5].is_some());

        // Check strict input ordering (monotonically increasing live steam T).
        let valid_ts: Vec<f64> = res.iter().filter_map(|o| o.map(|(t, _)| t)).collect();
        for w in valid_ts.windows(2) {
            assert!(w[1] > w[0], "results out of input order: {valid_ts:?}");
        }
    }

    #[test]
    fn sweep_2d_preserves_grid_shape_order_and_rebuilds_on_failure() {
        let pressures = [30e5, 50e5, 70e5];
        let temps = [700.0, 1500.0, 800.0, 850.0]; // 1500 K out of IF97 range
        let grid = sweep_2d(
            &pressures,
            &temps,
            "design",
            build_if97_rankine,
            |nw, p, t| {
                nw.connection_mut(ConnId(0)).set_p(p);
                nw.connection_mut(ConnId(1)).set_t(t);
            },
            |nw| nw.components[2].comp_var_value(CompVar::Power),
        );
        assert_eq!(grid.len(), pressures.len());
        for row in &grid {
            assert_eq!(row.len(), temps.len());
            assert!(row[0].is_some());
            assert!(row[1].is_none());
            assert!(row[2].is_some());
            assert!(row[3].is_some());
            // Higher live steam temperature yields higher magnitude turbine output (P < 0).
            assert!(row[3].unwrap().abs() > row[2].unwrap().abs());
            assert!(row[2].unwrap().abs() > row[0].unwrap().abs());
        }
    }
}
