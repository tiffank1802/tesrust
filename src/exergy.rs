//! Exergy analysis (equivalent to `exerpy`).
//!
//! Computes specific physical exergy (split into thermal and mechanical parts),
//! standard chemical exergy (Szargut table plus ideal-gas mixing entropy term),
//! total exergy, and exergy flow rates on every network connection relative to
//! a [`ReferenceState`]. Evaluates `exerpy`-style Fuel/Product exergy
//! accounting (`e_f`, `e_p`, `e_d`, `epsilon`, `y_d`) for every component.

use crate::components::{
    CompVar, Component, EnergyBus, EnergyConverter, Generator, HeatBus, Motor, PowerBus,
};
use crate::connections::Connection;
use crate::fluid::{FluidBackend, MixingRule, Phase};
use crate::solver::Network;

/// Universal gas constant, J/(mol·K).
const R_UNIVERSAL: f64 = 8.314_462_618_153_24;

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

/// Physical and chemical exergy results for a single fluid connection.
#[derive(Debug, Clone, PartialEq)]
pub struct ConnectionExergy {
    /// Connection label.
    pub label: String,
    /// Specific physical exergy, J/kg: `e_ph = (h - h0) - T0 * (s - s0)`.
    pub e_ph: f64,
    /// Specific thermal physical exergy, J/kg: `e_t = (h - h(p, T0)) - T0 * (s - s(p, T0))`.
    pub e_t: f64,
    /// Specific mechanical physical exergy, J/kg:
    /// `e_m = (h(p, T0) - h(p0, T0)) - T0 * (s(p, T0) - s(p0, T0))`.
    pub e_m: f64,
    /// Specific standard chemical exergy, J/kg (Szargut table + ideal-gas mixing term).
    pub e_ch: f64,
    /// Specific total exergy, J/kg: `e_tot = e_ph + e_ch`.
    pub e_tot: f64,
    /// Physical exergy flow rate, W: `E_dot_ph = m * e_ph`.
    pub e_dot_ph: f64,
    /// Thermal physical exergy flow rate, W: `E_dot_t = m * e_t`.
    pub e_dot_t: f64,
    /// Mechanical physical exergy flow rate, W: `E_dot_m = m * e_m`.
    pub e_dot_m: f64,
    /// Chemical exergy flow rate, W: `E_dot_ch = m * e_ch`.
    pub e_dot_ch: f64,
    /// Total exergy flow rate, W: `E_dot_tot = m * e_tot`.
    pub e_dot_tot: f64,
}

/// Fuel/Product exergy accounting, destruction, and efficiency for a single component.
#[derive(Debug, Clone, PartialEq)]
pub struct ComponentExergy {
    /// Component label.
    pub label: String,
    /// Component type name (e.g. `"Pump"`, `"Turbine"`, `"HeatExchanger"`).
    pub kind: String,
    /// Fuel exergy rate, W.
    pub e_f: f64,
    /// Product exergy rate, W.
    pub e_p: f64,
    /// Exergy destruction rate, W (`E_D = E_F - E_P`).
    pub e_d: f64,
    /// Exergetic (second-law) efficiency (`epsilon = E_P / E_F`, dimensionless).
    pub epsilon: f64,
    /// Exergy destruction ratio (`y_D = E_D / total_destruction`, dimensionless).
    pub y_d: f64,
}

/// Complete exergy analysis report for a solved [`Network`].
#[derive(Debug, Clone, PartialEq)]
pub struct ExergyReport {
    /// Per-connection exergy results, in network connection order.
    pub connections: Vec<ConnectionExergy>,
    /// Per-component exergy accounting results, in network order.
    pub components: Vec<ComponentExergy>,
    /// Total exergy destruction across all internal components, W.
    pub total_destruction: f64,
}

/// Internal per-connection state carried from connection analysis into component accounting.
struct ConnThermo {
    t: f64,
}

/// Physical exergy decomposition returned by [`compute_physical_exergy`].
struct PhysicalExergy {
    e_ph: f64,
    e_t: f64,
    e_m: f64,
    t: f64,
    phase: Phase,
}

/// Normalize a fluid name by stripping any backend prefix (e.g. `"IF97::Water"` → `"water"`).
fn canonical_fluid_name(fluid: &str) -> String {
    fluid
        .rsplit("::")
        .next()
        .unwrap_or(fluid)
        .trim()
        .to_ascii_lowercase()
}

/// Szargut standard molar chemical exergy in J/mol.
///
/// For `water` / `H2O`, distinguishes liquid (`0.9 kJ/mol`), vapor (`9.5 kJ/mol`),
/// and two-phase mixtures interpolated by vapor quality.
fn standard_molar_chemical_exergy(fluid: &str, phase: Phase, quality: Option<f64>) -> f64 {
    match canonical_fluid_name(fluid).as_str() {
        "water" | "h2o" => match phase {
            Phase::Liquid => 900.0,
            Phase::Gas => 9_500.0,
            Phase::TwoPhase => quality
                .map(|x| 900.0 + x.clamp(0.0, 1.0) * (9_500.0 - 900.0))
                .unwrap_or(900.0),
            Phase::Unknown => 900.0,
        },
        "o2" | "oxygen" => 3_970.0,
        "n2" | "nitrogen" => 720.0,
        "co2" | "carbondioxide" => 19_870.0,
        "ch4" | "methane" => 831_650.0,
        "h2" | "hydrogen" => 236_100.0,
        "co" | "carbonmonoxide" => 275_100.0,
        "nh3" | "ammonia" => 337_900.0,
        "air" => 0.0,
        "ar" | "argon" => 11_690.0,
        "no" => 88_900.0,
        "no2" => 55_600.0,
        "so2" => 313_400.0,
        "c2h6" | "ethane" => 1_495_840.0,
        "c3h8" | "propane" => 2_154_000.0,
        "c4h10" | "butane" | "n-butane" => 2_805_800.0,
        _ => 0.0,
    }
}

/// Fallback standard molar mass (g/mol) when a backend does not report one.
fn fallback_molar_mass_gmol(fluid: &str) -> Option<f64> {
    match canonical_fluid_name(fluid).as_str() {
        "water" | "h2o" => Some(18.01528),
        "o2" | "oxygen" => Some(31.9988),
        "n2" | "nitrogen" => Some(28.0134),
        "co2" | "carbondioxide" => Some(44.0095),
        "ch4" | "methane" => Some(16.0425),
        "h2" | "hydrogen" => Some(2.01588),
        "co" | "carbonmonoxide" => Some(28.0101),
        "nh3" | "ammonia" => Some(17.0305),
        "air" => Some(28.9655),
        "ar" | "argon" => Some(39.948),
        "no" => Some(30.0061),
        "no2" => Some(46.0055),
        "so2" => Some(64.0638),
        "c2h6" | "ethane" => Some(30.069),
        "c3h8" | "propane" => Some(44.0956),
        "c4h10" | "butane" | "n-butane" => Some(58.1222),
        _ => None,
    }
}

/// Fluid molar mass in kg/mol, preferring the backend value and falling back to
/// standard IUPAC molar masses.
fn molar_mass_kgmol(backend: &dyn FluidBackend, fluid: &str) -> Option<f64> {
    let m_gmol = backend.molar_mass(fluid);
    if m_gmol.is_finite() && m_gmol > 0.0 {
        Some(m_gmol / 1000.0)
    } else {
        fallback_molar_mass_gmol(fluid).map(|m| m / 1000.0)
    }
}

/// Estimate vapor quality `x in [0, 1]` for a two-phase single-fluid state.
fn fluid_quality(backend: &dyn FluidBackend, fluid: &str, p: f64, h: f64) -> Option<f64> {
    let h_f = backend.h_pq(fluid, p, 0.0).ok()?;
    let h_g = backend.h_pq(fluid, p, 1.0).ok()?;
    let dh = h_g - h_f;
    if dh.is_finite() && dh > 1e-6 {
        Some(((h - h_f) / dh).clamp(0.0, 1.0))
    } else {
        None
    }
}

/// Extract active (positive mass-fraction) species normalized to sum to 1.0.
fn active_composition(conn: &Connection) -> (Vec<&str>, Vec<f64>) {
    let comp = &conn.base().fluid;
    let mut fluids = Vec::new();
    let mut weights = Vec::new();
    let mut total_w = 0.0;

    for (f, &w) in comp.fluids.iter().zip(comp.mass_fractions.iter()) {
        if w.is_finite() && w > 1e-12 {
            fluids.push(f.as_str());
            weights.push(w);
            total_w += w;
        }
    }

    if total_w > 0.0 {
        for w in &mut weights {
            *w /= total_w;
        }
    }
    (fluids, weights)
}

/// Compute single-fluid physical exergy `(e_ph, e_t, e_m, T, phase)`.
fn compute_single_fluid_physical(
    backend: &dyn FluidBackend,
    fluid: &str,
    p: f64,
    h: f64,
    ref_state: ReferenceState,
) -> Option<PhysicalExergy> {
    let bundle = backend.t_ph(fluid, p, h).ok()?;
    let s = bundle.s;
    let h0 = backend.h_pt(fluid, ref_state.p0, ref_state.t0).ok()?;
    let s0 = backend.s_ph(fluid, ref_state.p0, h0).ok()?;
    let e_ph = (h - h0) - ref_state.t0 * (s - s0);

    let (e_t, e_m) = match backend
        .h_pt(fluid, p, ref_state.t0)
        .and_then(|h_pt0| backend.s_ph(fluid, p, h_pt0).map(|s_pt0| (h_pt0, s_pt0)))
    {
        Ok((h_pt0, s_pt0)) => {
            let e_t = (h - h_pt0) - ref_state.t0 * (s - s_pt0);
            let e_m = (h_pt0 - h0) - ref_state.t0 * (s_pt0 - s0);
            (e_t, e_m)
        }
        Err(_) => (f64::NAN, f64::NAN),
    };

    Some(PhysicalExergy {
        e_ph,
        e_t,
        e_m,
        t: bundle.t,
        phase: bundle.phase,
    })
}

/// Try mixture physical exergy using a given [`MixingRule`].
fn try_mixture_physical_with_rule(
    backend: &dyn FluidBackend,
    fluids: &[&str],
    weights: &[f64],
    p: f64,
    h: f64,
    ref_state: ReferenceState,
    rule: MixingRule,
) -> Option<PhysicalExergy> {
    let t = backend.t_mix_ph(fluids, weights, p, h, rule).ok()?;
    let s = backend.s_mix_ph(fluids, weights, p, h, rule).ok()?;
    let h0 = backend
        .h_mix_pt(fluids, weights, ref_state.p0, ref_state.t0, rule)
        .ok()?;
    let s0 = backend
        .s_mix_ph(fluids, weights, ref_state.p0, h0, rule)
        .ok()?;
    let e_ph = (h - h0) - ref_state.t0 * (s - s0);

    let (e_t, e_m) = match backend
        .h_mix_pt(fluids, weights, p, ref_state.t0, rule)
        .and_then(|h_pt0| {
            backend
                .s_mix_ph(fluids, weights, p, h_pt0, rule)
                .map(|s_pt0| (h_pt0, s_pt0))
        }) {
        Ok((h_pt0, s_pt0)) => {
            let e_t = (h - h_pt0) - ref_state.t0 * (s - s_pt0);
            let e_m = (h_pt0 - h0) - ref_state.t0 * (s_pt0 - s0);
            (e_t, e_m)
        }
        Err(_) => (f64::NAN, f64::NAN),
    };

    let phase = backend
        .phase_mix_ph(fluids, weights, p, h, rule)
        .unwrap_or(Phase::Gas);

    Some(PhysicalExergy {
        e_ph,
        e_t,
        e_m,
        t,
        phase,
    })
}

/// Compute physical exergy `(e_ph, e_t, e_m, T, phase)` for either a pure fluid or a mixture,
/// using `h_mix_pt`/`s_mix_ph`/`t_mix_ph` with mass-weighted fallback if the backend returns `Err`.
fn compute_physical_exergy(
    backend: &dyn FluidBackend,
    fluids: &[&str],
    weights: &[f64],
    p: f64,
    h: f64,
    ref_state: ReferenceState,
) -> PhysicalExergy {
    if fluids.is_empty() || !p.is_finite() || !h.is_finite() {
        return PhysicalExergy {
            e_ph: f64::NAN,
            e_t: f64::NAN,
            e_m: f64::NAN,
            t: f64::NAN,
            phase: Phase::Unknown,
        };
    }

    if fluids.len() == 1 {
        return compute_single_fluid_physical(backend, fluids[0], p, h, ref_state).unwrap_or(
            PhysicalExergy {
                e_ph: f64::NAN,
                e_t: f64::NAN,
                e_m: f64::NAN,
                t: f64::NAN,
                phase: Phase::Unknown,
            },
        );
    }

    if let Some(res) = try_mixture_physical_with_rule(
        backend,
        fluids,
        weights,
        p,
        h,
        ref_state,
        MixingRule::IDEAL,
    ) {
        return res;
    }

    if let Some(res) = try_mixture_physical_with_rule(
        backend,
        fluids,
        weights,
        p,
        h,
        ref_state,
        MixingRule::FORCED_GAS,
    ) {
        return res;
    }

    // Mass-weighted fallback when mixture backend methods return Err.
    let mut e_ph = 0.0;
    let mut e_t = 0.0;
    let mut e_m = 0.0;
    let mut t_sum = 0.0;
    let mut total_w = 0.0;
    let mut split_valid = true;

    for (&fluid, &w) in fluids.iter().zip(weights.iter()) {
        let Some(sub) = compute_single_fluid_physical(backend, fluid, p, h, ref_state) else {
            return PhysicalExergy {
                e_ph: f64::NAN,
                e_t: f64::NAN,
                e_m: f64::NAN,
                t: f64::NAN,
                phase: Phase::Unknown,
            };
        };
        e_ph += w * sub.e_ph;
        t_sum += w * sub.t;
        total_w += w;
        if sub.e_t.is_finite() && sub.e_m.is_finite() {
            e_t += w * sub.e_t;
            e_m += w * sub.e_m;
        } else {
            split_valid = false;
        }
    }

    if total_w > 0.0 {
        PhysicalExergy {
            e_ph: e_ph / total_w,
            e_t: if split_valid {
                e_t / total_w
            } else {
                f64::NAN
            },
            e_m: if split_valid {
                e_m / total_w
            } else {
                f64::NAN
            },
            t: t_sum / total_w,
            phase: Phase::Gas,
        }
    } else {
        PhysicalExergy {
            e_ph: f64::NAN,
            e_t: f64::NAN,
            e_m: f64::NAN,
            t: f64::NAN,
            phase: Phase::Unknown,
        }
    }
}

/// Compute specific standard chemical exergy (J/kg) for a pure fluid or mixture,
/// including the ideal-gas mixing entropy term `R_u * T0 * sum(y_i * ln(y_i)) / M_mix`.
fn compute_chemical_exergy(
    backend: &dyn FluidBackend,
    fluids: &[&str],
    weights: &[f64],
    p: f64,
    h: f64,
    phase: Phase,
    ref_state: ReferenceState,
) -> f64 {
    if fluids.is_empty() {
        return f64::NAN;
    }

    if fluids.len() == 1 {
        let fluid = fluids[0];
        let quality = if phase == Phase::TwoPhase && p.is_finite() && h.is_finite() {
            fluid_quality(backend, fluid, p, h)
        } else {
            None
        };
        let e_bar = standard_molar_chemical_exergy(fluid, phase, quality);
        if e_bar == 0.0 {
            return 0.0;
        }
        return molar_mass_kgmol(backend, fluid)
            .map(|m| e_bar / m)
            .unwrap_or(0.0);
    }

    // Multi-component mixture: convert normalized mass fractions w_i to mole fractions y_i.
    let mut moles_per_kg = Vec::with_capacity(fluids.len());
    let mut n_tot = 0.0;
    let mut all_molar_masses_known = true;

    for (&fluid, &w) in fluids.iter().zip(weights.iter()) {
        if let Some(m_i) = molar_mass_kgmol(backend, fluid) {
            let n_i = w / m_i;
            moles_per_kg.push((fluid, w, Some(n_i)));
            n_tot += n_i;
        } else {
            moles_per_kg.push((fluid, w, None));
            all_molar_masses_known = false;
        }
    }

    let species_phase = match phase {
        Phase::Liquid => Phase::Liquid,
        _ => Phase::Gas,
    };

    if all_molar_masses_known && n_tot > 0.0 {
        let m_mix = 1.0 / n_tot;
        let mut e_bar_mix = 0.0;
        let mut mixing_bar = 0.0;

        for &(fluid, _, n_opt) in &moles_per_kg {
            let n_i = n_opt.unwrap_or(0.0);
            let y_i = n_i / n_tot;
            if y_i > 0.0 {
                e_bar_mix += y_i * standard_molar_chemical_exergy(fluid, species_phase, None);
                mixing_bar += R_UNIVERSAL * ref_state.t0 * y_i * y_i.ln();
            }
        }
        return (e_bar_mix + mixing_bar) / m_mix;
    }

    // Fallback when one or more species lacks a molar mass: mass-weighted sum of known species.
    let mut e_ch = 0.0;
    for &(fluid, w, _) in &moles_per_kg {
        let e_bar = standard_molar_chemical_exergy(fluid, species_phase, None);
        if e_bar != 0.0 {
            if let Some(m_i) = molar_mass_kgmol(backend, fluid) {
                e_ch += w * (e_bar / m_i);
            }
        }
    }
    e_ch
}

/// Compute the thermodynamic mean temperature (K) of a single-stream heat transfer
/// process between `conn_in` and `conn_out`.
///
/// Prefers the exact isobaric thermodynamic mean temperature
/// `(h_out - h_in) / (s(p_in, h_out) - s(p_in, h_in))` (which reduces to the
/// logarithmic mean temperature for ideal gases / constant-cp fluids and to `T_sat`
/// for isothermal phase changes, while preserving `E_D >= 0` for both heating and
/// cooling with pressure drop), falling back to logarithmic or arithmetic mean `T`.
fn stream_mean_temperature(
    backend: &dyn FluidBackend,
    conn_in: &Connection,
    conn_out: &Connection,
    t_in: f64,
    t_out: f64,
) -> Option<f64> {
    let bi = conn_in.base();
    let bo = conn_out.base();
    let dh = bo.h - bi.h;

    if dh.is_finite() && dh.abs() > 1e-9 && bi.p.is_finite() && bi.h.is_finite() && bo.h.is_finite()
    {
        let (fluids, weights) = active_composition(conn_in);
        let ds_iso = if fluids.len() == 1 {
            let f = fluids[0];
            backend
                .s_ph(f, bi.p, bi.h)
                .and_then(|s_in| backend.s_ph(f, bi.p, bo.h).map(|s_out_iso| s_out_iso - s_in))
                .ok()
        } else if fluids.len() > 1 {
            backend
                .s_mix_ph(&fluids, &weights, bi.p, bi.h, MixingRule::IDEAL)
                .and_then(|s_in| {
                    backend
                        .s_mix_ph(&fluids, &weights, bi.p, bo.h, MixingRule::IDEAL)
                        .map(|s_out_iso| s_out_iso - s_in)
                })
                .ok()
        } else {
            None
        };

        if let Some(ds) = ds_iso {
            if ds.is_finite() && ds.abs() > 1e-12 {
                let t_th = dh / ds;
                if t_th.is_finite() && t_th > 0.0 {
                    return Some(t_th);
                }
            }
        }
    }

    if t_in.is_finite() && t_out.is_finite() && t_in > 0.0 && t_out > 0.0 {
        if (t_out - t_in).abs() > 1e-6 {
            let ratio = t_out / t_in;
            if ratio > 0.0 {
                let t_lm = (t_out - t_in) / ratio.ln();
                if t_lm.is_finite() && t_lm > 0.0 {
                    return Some(t_lm);
                }
            }
        }
        return Some(0.5 * (t_in + t_out));
    }

    None
}

/// Safe efficiency division `num / den`, returning `0.0` when `den` is ~0 or non-finite.
fn safe_ratio(num: f64, den: f64) -> f64 {
    if num.is_finite() && den.is_finite() && den.abs() > 1e-12 {
        num / den
    } else {
        0.0
    }
}

/// Extract component electrical/mechanical power `P` (W; `> 0` entering, `< 0` leaving).
fn component_power(nw: &Network, comp: &dyn Component) -> Option<f64> {
    let p = comp.comp_var_value(CompVar::Power);
    if p.is_finite() {
        return Some(p);
    }
    if let Some(v) = comp
        .base()
        .params
        .get("P")
        .and_then(|d| d.val_si)
        .filter(|v| v.is_finite())
    {
        return Some(v);
    }
    let base = comp.base();
    if !base.power_inl.is_empty() || !base.power_outl.is_empty() {
        let mut p_net = 0.0;
        let mut any = false;
        for id in &base.power_inl {
            if let Some(pc) = nw.power_connections.get(id.0) {
                if pc.e().is_finite() {
                    p_net += pc.e();
                    any = true;
                }
            }
        }
        for id in &base.power_outl {
            if let Some(pc) = nw.power_connections.get(id.0) {
                if pc.e().is_finite() {
                    p_net -= pc.e();
                    any = true;
                }
            }
        }
        if any {
            return Some(p_net);
        }
    }
    None
}

/// Extract component heat transfer rate `Q` (W; `> 0` entering fluid, `< 0` leaving fluid).
fn component_heat(nw: &Network, comp: &dyn Component) -> Option<f64> {
    let q = comp.comp_var_value(CompVar::Heat);
    if q.is_finite() {
        return Some(q);
    }
    if let Some(v) = comp
        .base()
        .params
        .get("Q")
        .and_then(|d| d.val_si)
        .filter(|v| v.is_finite())
    {
        return Some(v);
    }
    let base = comp.base();
    if !base.heat_inl.is_empty() || !base.heat_outl.is_empty() {
        let mut q_net = 0.0;
        let mut any = false;
        for id in &base.heat_inl {
            if let Some(hc) = nw.heat_connections.get(id.0) {
                if hc.e().is_finite() {
                    q_net += hc.e();
                    any = true;
                }
            }
        }
        for id in &base.heat_outl {
            if let Some(hc) = nw.heat_connections.get(id.0) {
                if hc.e().is_finite() {
                    q_net -= hc.e();
                    any = true;
                }
            }
        }
        if any {
            return Some(q_net);
        }
    }
    if base.inl.len() == 1 && base.outl.len() == 1 {
        let ci = nw.connections.get(base.inl[0].0)?.base();
        let co = nw.connections.get(base.outl[0].0)?.base();
        let q_calc = ci.m * (co.h - ci.h);
        if q_calc.is_finite() {
            return Some(q_calc);
        }
    }
    None
}

/// Evaluate Fuel/Product `(e_f, e_p)` for work-consuming fluid machinery
/// (`Pump`, `Compressor`, `TurboCompressor`, `PolynomialCompressor`, `DisplacementMachine`),
/// handling sub-ambient (`T < T0`) and crossing-`T0` operation via thermal/mechanical splitting.
fn compressor_fuel_product(
    nw: &Network,
    comp: &dyn Component,
    connections: &[ConnectionExergy],
    thermo: &[ConnThermo],
    ref_state: ReferenceState,
) -> (f64, f64) {
    let base = comp.base();
    let e_in_ph: f64 = base
        .inl
        .iter()
        .filter_map(|id| connections.get(id.0))
        .map(|c| c.e_dot_ph)
        .filter(|v| v.is_finite())
        .sum();
    let e_out_ph: f64 = base
        .outl
        .iter()
        .filter_map(|id| connections.get(id.0))
        .map(|c| c.e_dot_ph)
        .filter(|v| v.is_finite())
        .sum();

    let p_in = component_power(nw, comp).unwrap_or_else(|| {
        if let (Some(i), Some(o)) = (base.inl.first(), base.outl.first()) {
            let ci = nw.connections[i.0].base();
            let co = nw.connections[o.0].base();
            let p_calc = ci.m * (co.h - ci.h);
            if p_calc.is_finite() {
                p_calc
            } else {
                0.0
            }
        } else {
            0.0
        }
    });

    if let (Some(&in_id), Some(&out_id)) = (base.inl.first(), base.outl.first()) {
        if let (Some(c_in), Some(c_out), Some(t_in), Some(t_out)) = (
            connections.get(in_id.0),
            connections.get(out_id.0),
            thermo.get(in_id.0).map(|x| x.t),
            thermo.get(out_id.0).map(|x| x.t),
        ) {
            let split_ok = c_in.e_dot_t.is_finite()
                && c_out.e_dot_t.is_finite()
                && c_in.e_dot_m.is_finite()
                && c_out.e_dot_m.is_finite()
                && t_in.is_finite()
                && t_out.is_finite();

            if split_ok {
                let t0 = ref_state.t0;
                if t_in < t0 && t_out < t0 {
                    // Sub-ambient compression: warming toward T0 consumes thermal exergy;
                    // useful product is mechanical exergy gain.
                    let e_f = p_in + (c_in.e_dot_t - c_out.e_dot_t);
                    let e_p = c_out.e_dot_m - c_in.e_dot_m;
                    return (e_f, e_p);
                } else if t_in < t0 && t_out >= t0 {
                    // Crossing ambient: inlet cold thermal exergy is consumed alongside P_in;
                    // useful product is outlet thermal exergy plus mechanical exergy gain.
                    let e_f = p_in + c_in.e_dot_t;
                    let e_p = c_out.e_dot_t + (c_out.e_dot_m - c_in.e_dot_m);
                    return (e_f, e_p);
                }
            }
        }
    }

    (p_in, e_out_ph - e_in_ph)
}

/// Evaluate Fuel/Product `(e_f, e_p)` for two-sided heat exchangers
/// (`in1 -> out1` hot side, `in2 -> out2` cold side) across above-ambient,
/// sub-ambient (refrigeration), and `T0`-crossing regimes.
fn two_sided_hx_fuel_product(
    comp: &dyn Component,
    connections: &[ConnectionExergy],
    thermo: &[ConnThermo],
    ref_state: ReferenceState,
) -> (f64, f64) {
    let base = comp.base();
    let (Some(&i1), Some(&i2), Some(&o1), Some(&o2)) = (
        base.inl.first(),
        base.inl.get(1),
        base.outl.first(),
        base.outl.get(1),
    ) else {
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
        return (e_in, e_out);
    };

    let (Some(ci1), Some(ci2), Some(co1), Some(co2)) = (
        connections.get(i1.0),
        connections.get(i2.0),
        connections.get(o1.0),
        connections.get(o2.0),
    ) else {
        return (0.0, 0.0);
    };

    let t_i1 = thermo.get(i1.0).map(|x| x.t).unwrap_or(f64::NAN);
    let t_i2 = thermo.get(i2.0).map(|x| x.t).unwrap_or(f64::NAN);
    let t_o1 = thermo.get(o1.0).map(|x| x.t).unwrap_or(f64::NAN);
    let t_o2 = thermo.get(o2.0).map(|x| x.t).unwrap_or(f64::NAN);
    let t0 = ref_state.t0;

    if t_i1.is_finite() && t_i2.is_finite() && t_o1.is_finite() && t_o2.is_finite() {
        let t_hot_mean = 0.5 * (t_i1 + t_o1);
        let t_cold_mean = 0.5 * (t_i2 + t_o2);

        // 1. Both streams entirely at or above ambient T0.
        if t_i1 >= t0 && t_o1 >= t0 && t_i2 >= t0 && t_o2 >= t0 {
            return (ci1.e_dot_ph - co1.e_dot_ph, co2.e_dot_ph - ci2.e_dot_ph);
        }

        // 2. Sub-ambient refrigeration: both streams below ambient T0.
        if t_i1 <= t0 && t_o1 <= t0 && t_i2 <= t0 && t_o2 <= t0 {
            return (ci2.e_dot_ph - co2.e_dot_ph, co1.e_dot_ph - ci1.e_dot_ph);
        }

        // 3. Mean-temperature sub-ambient fallback (when both sides are predominantly below T0
        //    and cold side loses physical exergy while hot side gains coldness exergy).
        if t_hot_mean < t0
            && t_cold_mean < t0
            && (ci2.e_dot_ph - co2.e_dot_ph) > 0.0
            && (co1.e_dot_ph - ci1.e_dot_ph) > 0.0
        {
            return (ci2.e_dot_ph - co2.e_dot_ph, co1.e_dot_ph - ci1.e_dot_ph);
        }

        // 4. Crossing T0: general exergy balance using thermal/mechanical split where applicable,
        //    or purely dissipative balance when hot side is above T0 and cold side is below T0.
        let split_ok = ci1.e_dot_t.is_finite()
            && ci2.e_dot_t.is_finite()
            && co1.e_dot_t.is_finite()
            && co2.e_dot_t.is_finite()
            && ci1.e_dot_m.is_finite()
            && ci2.e_dot_m.is_finite()
            && co1.e_dot_m.is_finite()
            && co2.e_dot_m.is_finite();

        if split_ok {
            let dm = (ci1.e_dot_m - co1.e_dot_m) + (ci2.e_dot_m - co2.e_dot_m);
            if t_i1 > t0 && t_o1 >= t0 && t_i2 < t0 && t_o2 > t0 {
                // Cold side crosses T0 while hot side stays above T0.
                let e_f = (ci1.e_dot_t - co1.e_dot_t) + ci2.e_dot_t + dm;
                let e_p = co2.e_dot_t;
                return (e_f, e_p);
            }
            if t_i1 > t0 && t_o1 < t0 && t_i2 < t0 && t_o2 <= t0 {
                // Hot side crosses T0 while cold side stays below T0.
                let e_f = ci1.e_dot_t + (ci2.e_dot_t - co2.e_dot_t) + dm;
                let e_p = co1.e_dot_t;
                return (e_f, e_p);
            }
            if t_i1 > t0 && t_o1 < t0 && t_i2 < t0 && t_o2 > t0 {
                // Both sides cross T0.
                let e_f = ci1.e_dot_t + ci2.e_dot_t + dm;
                let e_p = co1.e_dot_t + co2.e_dot_t;
                return (e_f, e_p);
            }
        }
    }

    // Purely dissipative crossing-T0 (hot above T0, cold below T0) or missing temperature info.
    let e_in = ci1.e_dot_ph + ci2.e_dot_ph;
    let e_out = co1.e_dot_ph + co2.e_dot_ph;
    (e_in - e_out, 0.0)
}

/// Evaluate Fuel/Product `(e_f, e_p)` for single-stream heat transfer components
/// (`SimpleHeatExchanger`, `SolarCollector`, `ParabolicTrough`, `Pipe`),
/// incorporating the Carnot thermal exergy of heat transfer `E_Q = Q * (1 - T0 / T_mean)`.
fn single_stream_hx_fuel_product(
    nw: &Network,
    comp: &dyn Component,
    connections: &[ConnectionExergy],
    thermo: &[ConnThermo],
    ref_state: ReferenceState,
) -> (f64, f64) {
    let base = comp.base();
    let (Some(&in_id), Some(&out_id)) = (base.inl.first(), base.outl.first()) else {
        return (0.0, 0.0);
    };
    let (Some(c_in), Some(c_out)) = (connections.get(in_id.0), connections.get(out_id.0)) else {
        return (0.0, 0.0);
    };

    let e_in = c_in.e_dot_ph;
    let e_out = c_out.e_dot_ph;
    let q = component_heat(nw, comp).unwrap_or(0.0);

    if q.is_finite() && q.abs() > 1e-12 {
        let t_in = thermo.get(in_id.0).map(|x| x.t).unwrap_or(f64::NAN);
        let t_out = thermo.get(out_id.0).map(|x| x.t).unwrap_or(f64::NAN);
        if let Some(t_mean) = stream_mean_temperature(
            nw.backend.as_ref(),
            &nw.connections[in_id.0],
            &nw.connections[out_id.0],
            t_in,
            t_out,
        ) {
            let e_q = q * (1.0 - ref_state.t0 / t_mean);
            if q > 0.0 {
                if t_mean > ref_state.t0 {
                    // Heating above ambient: thermal exergy E_Q is fuel, stream gain is product.
                    return (e_q, e_out - e_in);
                } else {
                    // Evaporator / refrigeration below ambient (Q > 0, T_mean <= T0):
                    // stream supplies cold exergy, -E_Q >= 0 is cooling exergy delivered.
                    return (e_in - e_out, -e_q);
                }
            } else {
                // Cooling (Q < 0).
                if t_mean > ref_state.t0 {
                    return (e_in - e_out, -e_q);
                } else if e_out > e_in && e_q > 0.0 {
                    // Deep chilling below ambient: cold sink supplies E_Q > 0, stream gains cold exergy.
                    return (e_q, e_out - e_in);
                } else {
                    // Dissipative cooling at/near ambient.
                    return ((e_in - e_out) + e_q.max(0.0), 0.0);
                }
            }
        }
    }

    // Adiabatic stream (Q == 0, e.g. friction-only Pipe): stream exergy enters and exits.
    (e_in, e_out)
}

/// Evaluate Fuel/Product `(e_f, e_p, epsilon_override)` for energy converters (`Generator`, `Motor`,
/// `EnergyConverter`) and lossless energy buses (`PowerBus`, `HeatBus`, `EnergyBus`).
fn energy_component_fuel_product(nw: &Network, comp: &dyn Component) -> (f64, f64, Option<f64>) {
    let base = comp.base();

    let extract_converter = |ec: &EnergyConverter| -> (f64, f64, Option<f64>) {
        let e_in = if ec.e_in.is_finite() {
            ec.e_in
        } else {
            base.power_inl
                .iter()
                .filter_map(|id| nw.power_connections.get(id.0))
                .map(|c| c.e())
                .filter(|v| v.is_finite())
                .sum()
        };
        let e_out = if ec.e_out.is_finite() {
            ec.e_out
        } else {
            base.power_outl
                .iter()
                .filter_map(|id| nw.power_connections.get(id.0))
                .map(|c| c.e())
                .filter(|v| v.is_finite())
                .sum()
        };
        let eps = if e_in.abs() > 1e-12 {
            Some(e_out / e_in)
        } else if ec.eta.is_finite() {
            Some(ec.eta)
        } else {
            Some(0.0)
        };
        (e_in, e_out, eps)
    };

    if let Some(g) = comp.as_any().downcast_ref::<Generator>() {
        return extract_converter(&g.base);
    }
    if let Some(m) = comp.as_any().downcast_ref::<Motor>() {
        return extract_converter(&m.base);
    }
    if let Some(ec) = comp.as_any().downcast_ref::<EnergyConverter>() {
        return extract_converter(ec);
    }

    let extract_bus = |bus: &EnergyBus, is_heat: bool| -> (f64, f64, Option<f64>) {
        let e_in = if !bus.e_inl.is_empty() && bus.e_inl.iter().all(|v| v.is_finite()) {
            bus.e_in_total()
        } else if is_heat {
            base.heat_inl
                .iter()
                .filter_map(|id| nw.heat_connections.get(id.0))
                .map(|c| c.e())
                .filter(|v| v.is_finite())
                .sum()
        } else {
            base.power_inl
                .iter()
                .filter_map(|id| nw.power_connections.get(id.0))
                .map(|c| c.e())
                .filter(|v| v.is_finite())
                .sum()
        };
        let e_out = if !bus.e_outl.is_empty() && bus.e_outl.iter().all(|v| v.is_finite()) {
            bus.e_out_total()
        } else if is_heat {
            base.heat_outl
                .iter()
                .filter_map(|id| nw.heat_connections.get(id.0))
                .map(|c| c.e())
                .filter(|v| v.is_finite())
                .sum()
        } else {
            base.power_outl
                .iter()
                .filter_map(|id| nw.power_connections.get(id.0))
                .map(|c| c.e())
                .filter(|v| v.is_finite())
                .sum()
        };
        let eps = if e_in.abs() > 1e-12 {
            Some(e_out / e_in)
        } else {
            Some(1.0)
        };
        (e_in, e_out, eps)
    };

    if let Some(pb) = comp.as_any().downcast_ref::<PowerBus>() {
        return extract_bus(&pb.base, false);
    }
    if let Some(hb) = comp.as_any().downcast_ref::<HeatBus>() {
        return extract_bus(&hb.base, true);
    }
    if let Some(eb) = comp.as_any().downcast_ref::<EnergyBus>() {
        return extract_bus(eb, false);
    }

    (0.0, 0.0, Some(0.0))
}

/// Analyze physical, thermal/mechanical, and chemical exergy across all connections
/// and evaluate `exerpy`-grade Fuel/Product exergy accounting for all components of `nw`.
///
/// For each connection:
/// - `e_ph = (h - h(p0, T0)) - T0 * (s - s(p0, T0))`
/// - `e_t  = (h - h(p, T0))  - T0 * (s - s(p, T0))`
/// - `e_m  = (h(p, T0) - h(p0, T0)) - T0 * (s(p, T0) - s(p0, T0))` (so `e_t + e_m == e_ph`)
/// - `e_ch`: Szargut standard molar chemical exergy plus ideal-gas mixing term
///   `R_u * T0 * sum(y_i * ln(y_i)) / M_mix`
/// - `e_tot = e_ph + e_ch`, and `e_dot_* = m * e_*`.
///
/// For each internal component, Fuel (`e_f`), Product (`e_p`), Destruction
/// (`e_d = e_f - e_p`), exergetic efficiency (`epsilon = e_p / e_f`), and destruction
/// ratio (`y_d = e_d / total_destruction`) are evaluated according to component class.
/// Boundary components (`Source`, `Sink`, `CycleCloser`, energy sources/sinks) are
/// reported with `e_f = 0.0`, `e_p = 0.0`, `e_d = 0.0`, `epsilon = 1.0`, `y_d = 0.0`.
pub fn analyze_exergy(nw: &Network, ref_state: ReferenceState) -> ExergyReport {
    let mut connections = Vec::with_capacity(nw.connections.len());
    let mut thermo = Vec::with_capacity(nw.connections.len());

    for conn in &nw.connections {
        let base = conn.base();
        let m = base.m;
        let p = base.p;
        let h = base.h;
        let (fluids, weights) = active_composition(conn);

        let phys = if m.is_finite() && p.is_finite() && h.is_finite() && !fluids.is_empty() {
            compute_physical_exergy(nw.backend.as_ref(), &fluids, &weights, p, h, ref_state)
        } else {
            PhysicalExergy {
                e_ph: f64::NAN,
                e_t: f64::NAN,
                e_m: f64::NAN,
                t: base.t,
                phase: Phase::Unknown,
            }
        };

        let e_ch = if !fluids.is_empty() && m.is_finite() && p.is_finite() && h.is_finite() {
            compute_chemical_exergy(
                nw.backend.as_ref(),
                &fluids,
                &weights,
                p,
                h,
                phys.phase,
                ref_state,
            )
        } else {
            f64::NAN
        };

        let e_tot = if phys.e_ph.is_finite() && e_ch.is_finite() {
            phys.e_ph + e_ch
        } else {
            f64::NAN
        };

        let scale = |val: f64| {
            if val.is_finite() && m.is_finite() {
                m * val
            } else {
                f64::NAN
            }
        };

        thermo.push(ConnThermo {
            t: if phys.t.is_finite() { phys.t } else { base.t },
        });

        connections.push(ConnectionExergy {
            label: base.label.clone(),
            e_ph: phys.e_ph,
            e_t: phys.e_t,
            e_m: phys.e_m,
            e_ch,
            e_tot,
            e_dot_ph: scale(phys.e_ph),
            e_dot_t: scale(phys.e_t),
            e_dot_m: scale(phys.e_m),
            e_dot_ch: scale(e_ch),
            e_dot_tot: scale(e_tot),
        });
    }

    let mut components = Vec::with_capacity(nw.components.len());
    let mut total_destruction = 0.0;

    for comp in &nw.components {
        let base = comp.base();
        let kind = comp.kind();

        if matches!(
            kind,
            "Source"
                | "Sink"
                | "CycleCloser"
                | "PowerSource"
                | "PowerSink"
                | "HeatSource"
                | "HeatSink"
                | "SubsystemInterface"
                | "UserDefinedEquation"
        ) {
            components.push(ComponentExergy {
                label: base.label.clone(),
                kind: kind.to_string(),
                e_f: 0.0,
                e_p: 0.0,
                e_d: 0.0,
                epsilon: 1.0,
                y_d: 0.0,
            });
            continue;
        }

        let sum_ph = |ids: &[crate::connections::ConnId]| -> f64 {
            ids.iter()
                .filter_map(|id| connections.get(id.0))
                .map(|c| c.e_dot_ph)
                .filter(|v| v.is_finite())
                .sum()
        };
        let sum_tot = |ids: &[crate::connections::ConnId]| -> f64 {
            ids.iter()
                .filter_map(|id| connections.get(id.0))
                .map(|c| c.e_dot_tot)
                .filter(|v| v.is_finite())
                .sum()
        };

        let (e_f, e_p, eps_override): (f64, f64, Option<f64>) = match kind {
            "Pump"
            | "Compressor"
            | "TurboCompressor"
            | "PolynomialCompressor"
            | "PolynomialCompressorWithCooling"
            | "DisplacementMachine" => {
                let (ef, ep) =
                    compressor_fuel_product(nw, comp.as_ref(), &connections, &thermo, ref_state);
                (ef, ep, None)
            }
            "Turbine" | "SteamTurbine" => {
                let e_in = sum_ph(&base.inl);
                let e_out = sum_ph(&base.outl);
                let p_val = component_power(nw, comp.as_ref()).unwrap_or_else(|| {
                    if let (Some(i), Some(o)) = (base.inl.first(), base.outl.first()) {
                        let ci = nw.connections[i.0].base();
                        let co = nw.connections[o.0].base();
                        let p_calc = ci.m * (co.h - ci.h);
                        if p_calc.is_finite() {
                            p_calc
                        } else {
                            0.0
                        }
                    } else {
                        0.0
                    }
                });
                (e_in - e_out, -p_val, None)
            }
            "HeatExchanger"
            | "Condenser"
            | "Desuperheater"
            | "NTUHeatExchanger"
            | "ParallelFlowHeatExchanger"
            | "SectionedHeatExchanger"
            | "MovingBoundaryHeatExchanger" => {
                let (ef, ep) =
                    two_sided_hx_fuel_product(comp.as_ref(), &connections, &thermo, ref_state);
                (ef, ep, None)
            }
            "SimpleHeatExchanger" | "SolarCollector" | "ParabolicTrough" | "Pipe" => {
                let (ef, ep) = single_stream_hx_fuel_product(
                    nw,
                    comp.as_ref(),
                    &connections,
                    &thermo,
                    ref_state,
                );
                (ef, ep, None)
            }
            "Valve" => {
                let e_in = sum_ph(&base.inl);
                let e_out = sum_ph(&base.outl);
                (e_in - e_out, 0.0, Some(0.0))
            }
            "CombustionChamber" | "DiabaticCombustionChamber" => {
                (sum_tot(&base.inl), sum_tot(&base.outl), None)
            }
            "CombustionEngine" => {
                let p_val = component_power(nw, comp.as_ref()).unwrap_or(0.0);
                let w_out = if p_val < 0.0 { -p_val } else { 0.0 };
                (sum_tot(&base.inl), sum_tot(&base.outl) + w_out, None)
            }
            "FuelCell" => {
                let p_val = component_power(nw, comp.as_ref()).unwrap_or(0.0);
                if base.inl.len() >= 3 && base.outl.len() >= 2 {
                    // Ports: in1/out1 cooling water, in2 O2, in3 H2, out2 H2O.
                    let e_cool_in = connections
                        .get(base.inl[0].0)
                        .map(|c| c.e_dot_tot)
                        .filter(|v| v.is_finite())
                        .unwrap_or(0.0);
                    let e_cool_out = connections
                        .get(base.outl[0].0)
                        .map(|c| c.e_dot_tot)
                        .filter(|v| v.is_finite())
                        .unwrap_or(0.0);
                    let e_reactants = sum_tot(&base.inl[1..]);
                    let e_products = sum_tot(&base.outl[1..]);
                    (
                        e_reactants - e_products,
                        -p_val + (e_cool_out - e_cool_in),
                        None,
                    )
                } else {
                    (sum_tot(&base.inl) - sum_tot(&base.outl), -p_val, None)
                }
            }
            "WaterElectrolyzer" => {
                let p_val = component_power(nw, comp.as_ref()).unwrap_or(0.0);
                if base.inl.len() >= 2 && base.outl.len() >= 3 {
                    // Ports: in1/out1 cooling water, in2 feed H2O, out2 O2, out3 H2.
                    let e_h2o_in = connections
                        .get(base.inl[1].0)
                        .map(|c| c.e_dot_tot)
                        .filter(|v| v.is_finite())
                        .unwrap_or(0.0);
                    let e_o2_out = connections
                        .get(base.outl[1].0)
                        .map(|c| c.e_dot_tot)
                        .filter(|v| v.is_finite())
                        .unwrap_or(0.0);
                    let e_h2_out = connections
                        .get(base.outl[2].0)
                        .map(|c| c.e_dot_tot)
                        .filter(|v| v.is_finite())
                        .unwrap_or(0.0);
                    (p_val, (e_h2_out + e_o2_out) - e_h2o_in, None)
                } else {
                    (p_val, sum_tot(&base.outl) - sum_tot(&base.inl), None)
                }
            }
            "Generator" | "Motor" | "EnergyConverter" | "PowerBus" | "HeatBus" | "EnergyBus" => {
                energy_component_fuel_product(nw, comp.as_ref())
            }
            "Merge"
            | "Splitter"
            | "Drum"
            | "Separator"
            | "DropletSeparator"
            | "EquilibriumSeparator"
            | "Node"
            | "Ejector"
            | "Absorber"
            | "Desorber" => (sum_tot(&base.inl), sum_tot(&base.outl), None),
            _ => {
                let e_in = sum_tot(&base.inl);
                let e_out = sum_tot(&base.outl);
                let p_val = component_power(nw, comp.as_ref()).unwrap_or(0.0);
                if p_val > 0.0 {
                    (p_val, e_out - e_in, None)
                } else if p_val < 0.0 {
                    (e_in - e_out, -p_val, None)
                } else {
                    (e_in, e_out, None)
                }
            }
        };

        let e_d = e_f - e_p;
        let epsilon = eps_override.unwrap_or_else(|| safe_ratio(e_p, e_f));

        if e_d.is_finite() {
            total_destruction += e_d;
        }

        components.push(ComponentExergy {
            label: base.label.clone(),
            kind: kind.to_string(),
            e_f,
            e_p,
            e_d,
            epsilon,
            y_d: 0.0,
        });
    }

    for comp in &mut components {
        comp.y_d = if total_destruction.abs() > 1e-12 && comp.e_d.is_finite() {
            comp.e_d / total_destruction
        } else {
            0.0
        };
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
    use crate::components::{
        CombustionChamber, CompId, Compressor, CycleCloser, FuelCell, Generator, HeatExchanger,
        Merge, Motor, PowerSink, PowerSource, Pump, SimpleHeatExchanger, Sink, Source, Turbine,
        Valve, WaterElectrolyzer,
    };
    use crate::connections::{ConnId, Connection, ConnectionBase, PowerConnection, Spec};
    use crate::data::FluidComposition;
    use crate::fluid::IF97Backend;
    use crate::solver::Status;

    fn solved_source_pump_sink() -> Network {
        let mut nw = Network::mock();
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
            assert!(
                ((conn.e_t + conn.e_m) - conn.e_ph).abs() < 1e-6,
                "e_t + e_m must equal e_ph on {}",
                conn.label
            );
            assert!(
                ((conn.e_ph + conn.e_ch) - conn.e_tot).abs() < 1e-6,
                "e_ph + e_ch must equal e_tot on {}",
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
        assert!((pump.e_f - pump.e_p - pump.e_d).abs() < 1e-6);
        assert!(pump.epsilon > 0.0 && pump.epsilon <= 1.0);
        assert!((report.total_destruction - pump.e_d).abs() < 1e-9);
        assert!((pump.y_d - 1.0).abs() < 1e-9);
    }

    #[test]
    fn if97_thermal_plus_mechanical_equals_physical_exergy() {
        let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));

        let water = FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        let states = [
            // Compressed liquid above ambient
            ("liq_hp", 30.0e5, nw.backend.h_pt("water", 30.0e5, 350.0).unwrap()),
            // Superheated high-pressure steam
            ("steam_hp", 50.0e5, nw.backend.h_pt("water", 50.0e5, 773.15).unwrap()),
            // Two-phase wet steam at 1 bar, x = 0.5
            ("wet_steam", 1.0e5, nw.backend.h_pq("water", 1.0e5, 0.5).unwrap()),
            // Sub-atmospheric low-pressure steam
            ("vac_steam", 0.1e5, nw.backend.h_pt("water", 0.1e5, 400.0).unwrap()),
            // Dead state itself
            ("dead", 101_325.0, nw.backend.h_pt("water", 101_325.0, 298.15).unwrap()),
        ];

        for (idx, &(label, p, h)) in states.iter().enumerate() {
            let mut c = Connection::new(ConnectionBase::new(
                ConnId(idx),
                label,
                (src, "out1".into()),
                (snk, "in1".into()),
            ));
            c.set_m(2.0);
            c.set_p(p);
            c.set_h(h);
            c.base_mut().fluid = water.clone();
            nw.add_connection(c);
        }

        let report = analyze_exergy(&nw, ReferenceState::default());
        assert_eq!(report.connections.len(), states.len());

        for c in &report.connections {
            assert!(c.e_ph.is_finite(), "{} e_ph must be finite", c.label);
            assert!(c.e_t.is_finite(), "{} e_t must be finite", c.label);
            assert!(c.e_m.is_finite(), "{} e_m must be finite", c.label);
            let diff = ((c.e_t + c.e_m) - c.e_ph).abs();
            let tol = 1e-6 * c.e_ph.abs().max(1.0);
            assert!(
                diff < tol,
                "{}: e_t ({}) + e_m ({}) != e_ph ({}) (diff = {diff})",
                c.label,
                c.e_t,
                c.e_m,
                c.e_ph
            );
            assert!((c.e_dot_t + c.e_dot_m - c.e_dot_ph).abs() < 2.0 * tol);
            assert!((c.e_dot_ph + c.e_dot_ch - c.e_dot_tot).abs() < 1e-5 * c.e_dot_tot.abs().max(1.0));
        }

        // Liquid at 30 bar has positive mechanical exergy (~2.9 kJ/kg) and liquid water e_ch (~50 kJ/kg)
        let liq = &report.connections[0];
        assert!(liq.e_m > 2_500.0 && liq.e_m < 3_500.0, "liq e_m = {}", liq.e_m);
        assert!((liq.e_ch - 900.0 / 0.018_015_268).abs() < 5.0, "liq e_ch = {}", liq.e_ch);

        // Superheated steam has vapor water e_ch (~527 kJ/kg)
        let steam = &report.connections[1];
        assert!(steam.e_t > 1_000_000.0, "steam e_t = {}", steam.e_t);
        assert!((steam.e_ch - 9_500.0 / 0.018_015_268).abs() < 5.0, "steam e_ch = {}", steam.e_ch);

        // Two-phase steam at x = 0.5 has interpolated e_ch (~288.6 kJ/kg)
        let wet = &report.connections[2];
        assert!((wet.e_ch - 5_200.0 / 0.018_015_268).abs() < 50.0, "wet e_ch = {}", wet.e_ch);

        // Dead state has zero physical, thermal, and mechanical exergy
        let dead = &report.connections[4];
        assert!(dead.e_ph.abs() < 1e-4, "dead e_ph = {}", dead.e_ph);
        assert!(dead.e_t.abs() < 1e-4, "dead e_t = {}", dead.e_t);
        assert!(dead.e_m.abs() < 1e-4, "dead e_m = {}", dead.e_m);
    }

    #[test]
    fn chemical_exergy_fuels_and_ideal_gas_mixing_entropy() {
        let mut nw = Network::mock();
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let ref_state = ReferenceState::default();

        // 1. Pure CH4 (~51.8 MJ/kg)
        let mut c_ch4 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "ch4",
            (src, "out1".into()),
            (snk, "in1".into()),
        ));
        c_ch4.set_m(1.0);
        c_ch4.set_p(ref_state.p0);
        c_ch4.set_h(nw.backend.h_pt("CH4", ref_state.p0, ref_state.t0).unwrap());
        c_ch4.base_mut().fluid = FluidComposition::from_map(&[("CH4".into(), 1.0)]);
        nw.add_connection(c_ch4);

        // 2. Pure H2 (~117.1 MJ/kg)
        let mut c_h2 = Connection::new(ConnectionBase::new(
            ConnId(1),
            "h2",
            (src, "out1".into()),
            (snk, "in1".into()),
        ));
        c_h2.set_m(1.0);
        c_h2.set_p(ref_state.p0);
        c_h2.set_h(nw.backend.h_pt("H2", ref_state.p0, ref_state.t0).unwrap());
        c_h2.base_mut().fluid = FluidComposition::from_map(&[("H2".into(), 1.0)]);
        nw.add_connection(c_h2);

        // 3. Equimolar CH4 + N2 mixture: verify mixing entropy reduction R_u*T0*sum(y_i*ln(y_i))/M_mix
        let m_ch4 = nw.backend.molar_mass("CH4");
        let m_n2 = nw.backend.molar_mass("N2");
        let w_ch4 = m_ch4 / (m_ch4 + m_n2);
        let w_n2 = m_n2 / (m_ch4 + m_n2);
        let h_mix = nw
            .backend
            .h_mix_pt(&["CH4", "N2"], &[w_ch4, w_n2], ref_state.p0, ref_state.t0, MixingRule::IDEAL)
            .unwrap();
        let mut c_mix = Connection::new(ConnectionBase::new(
            ConnId(2),
            "ch4_n2_mix",
            (src, "out1".into()),
            (snk, "in1".into()),
        ));
        c_mix.set_m(1.0);
        c_mix.set_p(ref_state.p0);
        c_mix.set_h(h_mix);
        c_mix.base_mut().fluid =
            FluidComposition::from_map(&[("CH4".into(), w_ch4), ("N2".into(), w_n2)]);
        nw.add_connection(c_mix);

        let report = analyze_exergy(&nw, ref_state);

        let ch4 = &report.connections[0];
        assert!(
            (ch4.e_ch - 51.8388e6).abs() < 0.05e6,
            "CH4 e_ch should be ~51.8 MJ/kg, got {:.3} MJ/kg",
            ch4.e_ch / 1e6
        );

        let h2 = &report.connections[1];
        assert!(
            (h2.e_ch - 117.113e6).abs() < 0.2e6,
            "H2 e_ch should be ~117.1 MJ/kg, got {:.3} MJ/kg",
            h2.e_ch / 1e6
        );

        let mix = &report.connections[2];
        let m_mix_kgmol = 0.5 * (m_ch4 + m_n2) / 1000.0;
        let pure_weighted = w_ch4 * (831_650.0 / (m_ch4 / 1000.0))
            + w_n2 * (720.0 / (m_n2 / 1000.0));
        let expected_mixing_term = R_UNIVERSAL * ref_state.t0 * (0.5_f64.ln()) / m_mix_kgmol;
        assert!(expected_mixing_term < 0.0);
        let expected_mix_e_ch = pure_weighted + expected_mixing_term;
        assert!(
            (mix.e_ch - expected_mix_e_ch).abs() < 1e-3,
            "mixture e_ch = {}, expected = {}",
            mix.e_ch,
            expected_mix_e_ch
        );
        assert!(
            mix.e_ch < pure_weighted,
            "ideal-gas mixing entropy term must reduce mixture chemical exergy"
        );
    }

    #[test]
    fn simple_heat_exchanger_carnot_thermal_exergy_heating_and_cooling() {
        let ref_state = ReferenceState::default();

        // Heating with pressure drop on IF97Backend: Q > 0, T_mean > T0
        let mut nw_heat = Network::with_backend(Box::new(IF97Backend::new()));
        let src = nw_heat.add_component(Source::new(CompId(0), "src"));
        let hx_id = nw_heat.add_component(SimpleHeatExchanger::new(CompId(1), "heater"));
        let snk = nw_heat.add_component(Sink::new(CompId(2), "snk"));
        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0), "in", (src, "out1".into()), (hx_id, "in1".into()),
        ));
        c0.set_m(1.0);
        c0.set_p(10.0e5);
        c0.set_t(320.0);
        c0.base_mut().fluid = water.clone();
        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(1), "out", (hx_id, "out1".into()), (snk, "in1".into()),
        ));
        c1.set_t(400.0);
        c1.base_mut().fluid = water.clone();
        nw_heat.add_connection(c0);
        nw_heat.add_connection(c1);
        nw_heat.components[hx_id.0]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_pr(0.95);
        assert_eq!(nw_heat.solve("design").unwrap(), Status::Success);

        let rep_h = analyze_exergy(&nw_heat, ref_state);
        let heater = rep_h.components.iter().find(|c| c.label == "heater").unwrap();
        let q_heat = nw_heat.components[hx_id.0].comp_var_value(CompVar::Heat);
        assert!(q_heat > 0.0);
        let t_lm = (400.0 - 320.0) / (400.0_f64 / 320.0).ln();
        let approx_eq = q_heat * (1.0 - ref_state.t0 / t_lm);
        assert!(
            ((heater.e_f - approx_eq) / approx_eq).abs() < 0.01,
            "heater fuel E_Q = {}, expected ~{}",
            heater.e_f,
            approx_eq
        );
        assert!(heater.e_p > 0.0);
        assert!(heater.e_d > 0.0, "pressure drop must cause positive e_d, got {}", heater.e_d);
        assert!((heater.e_f - heater.e_p - heater.e_d).abs() < 1e-6);
        assert!(heater.epsilon > 0.9 && heater.epsilon < 1.0);

        // Cooling with pressure drop: Q < 0, T_mean > T0
        let mut nw_cool = Network::with_backend(Box::new(IF97Backend::new()));
        let src2 = nw_cool.add_component(Source::new(CompId(0), "src"));
        let hx2_id = nw_cool.add_component(SimpleHeatExchanger::new(CompId(1), "cooler"));
        let snk2 = nw_cool.add_component(Sink::new(CompId(2), "snk"));
        let mut d0 = Connection::new(ConnectionBase::new(
            ConnId(0), "in", (src2, "out1".into()), (hx2_id, "in1".into()),
        ));
        d0.set_m(1.0);
        d0.set_p(10.0e5);
        d0.set_t(400.0);
        d0.base_mut().fluid = water.clone();
        let mut d1 = Connection::new(ConnectionBase::new(
            ConnId(1), "out", (hx2_id, "out1".into()), (snk2, "in1".into()),
        ));
        d1.set_t(320.0);
        d1.base_mut().fluid = water;
        nw_cool.add_connection(d0);
        nw_cool.add_connection(d1);
        nw_cool.components[hx2_id.0]
            .as_any_mut()
            .downcast_mut::<SimpleHeatExchanger>()
            .unwrap()
            .set_pr(0.95);
        assert_eq!(nw_cool.solve("design").unwrap(), Status::Success);

        let rep_c = analyze_exergy(&nw_cool, ref_state);
        let cooler = rep_c.components.iter().find(|c| c.label == "cooler").unwrap();
        assert!(cooler.e_f > 0.0);
        assert!(cooler.e_p > 0.0);
        assert!(cooler.e_d > 0.0, "cooler e_d must be > 0, got {}", cooler.e_d);
        assert!(cooler.epsilon > 0.9 && cooler.epsilon < 1.0);
    }

    #[test]
    fn valve_is_dissipative_with_zero_efficiency() {
        let mut nw = Network::with_backend(Box::new(IF97Backend::new()));
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let v_id = nw.add_component(Valve::new(CompId(1), "throttle"));
        let snk = nw.add_component(Sink::new(CompId(2), "snk"));
        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0), "in", (src, "out1".into()), (v_id, "in1".into()),
        ));
        c0.set_m(2.0);
        c0.set_p(20.0e5);
        c0.set_t(600.0);
        c0.base_mut().fluid = water.clone();

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(1), "out", (v_id, "out1".into()), (snk, "in1".into()),
        ));
        c1.base_mut().fluid = water;

        nw.add_connection(c0);
        nw.add_connection(c1);
        nw.components[v_id.0]
            .as_any_mut()
            .downcast_mut::<Valve>()
            .unwrap()
            .set_pr(0.5);
        assert_eq!(nw.solve("design").unwrap(), Status::Success);

        let report = analyze_exergy(&nw, ReferenceState::default());
        let valve = report.components.iter().find(|c| c.kind == "Valve").unwrap();
        assert_eq!(valve.e_p, 0.0);
        assert_eq!(valve.epsilon, 0.0);
        assert!(valve.e_f > 0.0);
        assert!((valve.e_d - valve.e_f).abs() < 1e-9);
        assert!((valve.y_d - 1.0).abs() < 1e-9);
    }

    #[test]
    fn turbine_and_pump_fuel_product_on_if97() {
        // 1. Steam turbine expanding 50 bar, 500 C -> 1 bar with eta_s = 0.85
        let mut nw_t = Network::with_backend(Box::new(IF97Backend::new()));
        let src = nw_t.add_component(Source::new(CompId(0), "src"));
        let tb_id = nw_t.add_component(Turbine::new(CompId(1), "turb"));
        let snk = nw_t.add_component(Sink::new(CompId(2), "snk"));
        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0), "in", (src, "out1".into()), (tb_id, "in1".into()),
        ));
        c0.set_m(10.0);
        c0.set_p(50.0e5);
        c0.set_t(773.15);
        c0.base_mut().fluid = water.clone();

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(1), "out", (tb_id, "out1".into()), (snk, "in1".into()),
        ));
        c1.set_p(1.0e5);
        c1.base_mut().fluid = water.clone();
        nw_t.add_connection(c0);
        nw_t.add_connection(c1);
        nw_t.components[tb_id.0]
            .as_any_mut()
            .downcast_mut::<Turbine>()
            .unwrap()
            .set_eta_s(0.85);
        assert_eq!(nw_t.solve("design").unwrap(), Status::Success);

        let rep_t = analyze_exergy(&nw_t, ReferenceState::default());
        let tb = rep_t.components.iter().find(|c| c.kind == "Turbine").unwrap();
        let p_turb = nw_t.components[tb_id.0].comp_var_value(CompVar::Power);
        assert!(p_turb < 0.0);
        assert!((tb.e_p - (-p_turb)).abs() < 1e-6);
        assert!((tb.e_f - (rep_t.connections[0].e_dot_ph - rep_t.connections[1].e_dot_ph)).abs() < 1e-6);
        assert!(tb.e_d > 0.0);
        assert!((tb.e_f - tb.e_p - tb.e_d).abs() < 1e-6);
        assert!(tb.epsilon > 0.85 && tb.epsilon < 0.95, "turbine epsilon = {}", tb.epsilon);

        // 2. Liquid water pump above ambient (300 K) and sub-ambient (280 K) on IF97Backend
        for &t_in in &[300.0, 280.0] {
            let mut nw_p = Network::with_backend(Box::new(IF97Backend::new()));
            let s = nw_p.add_component(Source::new(CompId(0), "src"));
            let pu_id = nw_p.add_component(Pump::new(CompId(1), "pump"));
            let k = nw_p.add_component(Sink::new(CompId(2), "snk"));
            let mut p0 = Connection::new(ConnectionBase::new(
                ConnId(0), "in", (s, "out1".into()), (pu_id, "in1".into()),
            ));
            p0.set_m(5.0);
            p0.set_p(1.0e5);
            p0.set_t(t_in);
            p0.base_mut().fluid = water.clone();
            let mut p1 = Connection::new(ConnectionBase::new(
                ConnId(1), "out", (pu_id, "out1".into()), (k, "in1".into()),
            ));
            p1.set_p(30.0e5);
            p1.base_mut().fluid = water.clone();
            nw_p.add_connection(p0);
            nw_p.add_connection(p1);
            nw_p.components[pu_id.0]
                .as_any_mut()
                .downcast_mut::<Pump>()
                .unwrap()
                .set_eta_s(0.8);
            assert_eq!(nw_p.solve("design").unwrap(), Status::Success);

            let rep_p = analyze_exergy(&nw_p, ReferenceState::default());
            let pu = rep_p.components.iter().find(|c| c.kind == "Pump").unwrap();
            assert!(pu.e_f > 0.0 && pu.e_p > 0.0, "T_in={t_in}: e_f={}, e_p={}", pu.e_f, pu.e_p);
            assert!(pu.e_d > 0.0, "T_in={t_in}: e_d={}", pu.e_d);
            assert!((pu.e_f - pu.e_p - pu.e_d).abs() < 1e-6);
            assert!(pu.epsilon > 0.7 && pu.epsilon < 0.9, "T_in={t_in}: epsilon={}", pu.epsilon);
        }
    }

    #[test]
    fn heat_exchanger_above_ambient_below_ambient_and_crossing_t0() {
        let ref_state = ReferenceState::default();
        let air = FluidComposition::from_map(&[("air".into(), 1.0)]);

        let build_hx = |t_in1: f64, t_out1: f64, t_in2: f64| -> Network {
            let mut nw = Network::mock();
            let s1 = nw.add_component(Source::new(CompId(0), "s1"));
            let s2 = nw.add_component(Source::new(CompId(1), "s2"));
            let hx = nw.add_component(HeatExchanger::new(CompId(2), "hx"));
            let k1 = nw.add_component(Sink::new(CompId(3), "k1"));
            let k2 = nw.add_component(Sink::new(CompId(4), "k2"));

            let mut c0 = Connection::new(ConnectionBase::new(
                ConnId(0), "in1", (s1, "out1".into()), (hx, "in1".into()),
            ));
            c0.set_m(1.0);
            c0.set_p(2.0e5);
            c0.set_t(t_in1);
            c0.base_mut().fluid = air.clone();

            let mut c1 = Connection::new(ConnectionBase::new(
                ConnId(1), "in2", (s2, "out1".into()), (hx, "in2".into()),
            ));
            c1.set_m(1.0);
            c1.set_p(2.0e5);
            c1.set_t(t_in2);
            c1.base_mut().fluid = air.clone();

            let mut c2 = Connection::new(ConnectionBase::new(
                ConnId(2), "out1", (hx, "out1".into()), (k1, "in1".into()),
            ));
            c2.set_p(2.0e5);
            c2.set_t(t_out1);
            c2.base_mut().fluid = air.clone();

            let mut c3 = Connection::new(ConnectionBase::new(
                ConnId(3), "out2", (hx, "out2".into()), (k2, "in1".into()),
            ));
            c3.set_p(2.0e5);
            c3.base_mut().fluid = air.clone();

            nw.add_connection(c0);
            nw.add_connection(c1);
            nw.add_connection(c2);
            nw.add_connection(c3);
            assert_eq!(nw.solve("design").unwrap(), Status::Success);
            nw
        };

        // 1. Above ambient: hot 420 -> 360 K, cold 320 -> 380 K
        let nw_above = build_hx(420.0, 360.0, 320.0);
        let rep_above = analyze_exergy(&nw_above, ref_state);
        let hx_above = rep_above.components.iter().find(|c| c.kind == "HeatExchanger").unwrap();
        let exp_f_above = rep_above.connections[0].e_dot_ph - rep_above.connections[2].e_dot_ph;
        let exp_p_above = rep_above.connections[3].e_dot_ph - rep_above.connections[1].e_dot_ph;
        assert!((hx_above.e_f - exp_f_above).abs() < 1e-6);
        assert!((hx_above.e_p - exp_p_above).abs() < 1e-6);
        assert!(hx_above.e_d > 0.0);
        assert!(hx_above.epsilon > 0.0 && hx_above.epsilon < 1.0);

        // 2. Below ambient (refrigeration): hot 260 -> 230 K, cold 210 -> 240 K (all < T0 = 298.15 K)
        let nw_below = build_hx(260.0, 230.0, 210.0);
        let rep_below = analyze_exergy(&nw_below, ref_state);
        let hx_below = rep_below.components.iter().find(|c| c.kind == "HeatExchanger").unwrap();
        // Cold side (in2 -> out2) warms toward T0 -> loses exergy (Fuel);
        // Hot side (in1 -> out1) cools away from T0 -> gains cold exergy (Product).
        let exp_f_below = rep_below.connections[1].e_dot_ph - rep_below.connections[3].e_dot_ph;
        let exp_p_below = rep_below.connections[2].e_dot_ph - rep_below.connections[0].e_dot_ph;
        assert!(exp_f_below > 0.0 && exp_p_below > 0.0);
        assert!((hx_below.e_f - exp_f_below).abs() < 1e-6);
        assert!((hx_below.e_p - exp_p_below).abs() < 1e-6);
        assert!(hx_below.e_d > 0.0, "sub-ambient HX e_d must be > 0, got {}", hx_below.e_d);
        assert!(hx_below.epsilon > 0.0 && hx_below.epsilon < 1.0);

        // 3. Crossing T0: hot 350 -> 310 K, cold 280 -> 320 K
        let nw_cross = build_hx(350.0, 310.0, 280.0);
        let rep_cross = analyze_exergy(&nw_cross, ref_state);
        let hx_cross = rep_cross.components.iter().find(|c| c.kind == "HeatExchanger").unwrap();
        let e_bal_d = (rep_cross.connections[0].e_dot_ph + rep_cross.connections[1].e_dot_ph)
            - (rep_cross.connections[2].e_dot_ph + rep_cross.connections[3].e_dot_ph);
        assert!((hx_cross.e_d - e_bal_d).abs() < 1e-6);
        assert!(hx_cross.e_d > 0.0);
        assert!(hx_cross.epsilon > 0.0 && hx_cross.epsilon < 1.0);
    }

    #[test]
    fn combustion_chamber_and_merge_and_energy_converters() {
        let ref_state = ReferenceState::default();

        // 1. Adiabatic combustion chamber (CH4 + O2/N2 -> flue gas)
        let mut nw_cc = Network::mock();
        let s_fuel = nw_cc.add_component(Source::new(CompId(0), "fuel_src"));
        let s_air = nw_cc.add_component(Source::new(CompId(1), "air_src"));
        let cc_id = nw_cc.add_component(CombustionChamber::new(CompId(2), "combustor"));
        let snk = nw_cc.add_component(Sink::new(CompId(3), "flue_snk"));

        let mut c_fuel = Connection::new(ConnectionBase::new(
            ConnId(0), "fuel", (s_fuel, "out1".into()), (cc_id, "in1".into()),
        ));
        c_fuel.set_m(1.0);
        c_fuel.set_p(1.0e5);
        c_fuel.set_h(nw_cc.backend.h_pt("CH4", 1.0e5, 298.15).unwrap());
        c_fuel.base_mut().fluid = FluidComposition::from_map(&[("CH4".into(), 1.0)]);

        let mut c_air = Connection::new(ConnectionBase::new(
            ConnId(1), "air", (s_air, "out1".into()), (cc_id, "in2".into()),
        ));
        c_air.set_m(34.4);
        c_air.set_p(1.0e5);
        c_air.set_h(
            nw_cc
                .backend
                .h_mix_pt(&["O2", "N2"], &[0.232, 0.768], 1.0e5, 298.15, MixingRule::IDEAL)
                .unwrap(),
        );
        c_air.base_mut().fluid =
            FluidComposition::from_map(&[("O2".into(), 0.232), ("N2".into(), 0.768)]);

        // Stoichiometric products of 1 kg CH4 + 34.4 kg air (lambda ~ 2):
        // CO2 = 2.743 kg, H2O = 2.246 kg, O2_rem = 3.991 kg, N2 = 26.419 kg (total 35.4 kg)
        let m_tot = 35.4;
        let w_co2 = 2.743 / m_tot;
        let w_h2o = 2.246 / m_tot;
        let w_o2 = 3.991 / m_tot;
        let w_n2 = 26.420 / m_tot;
        let h_flue = nw_cc
            .backend
            .h_mix_pt(
                &["CO2", "H2O", "O2", "N2"],
                &[w_co2, w_h2o, w_o2, w_n2],
                1.0e5,
                1500.0,
                MixingRule::IDEAL,
            )
            .unwrap();
        let mut c_flue = Connection::new(ConnectionBase::new(
            ConnId(2), "flue", (cc_id, "out1".into()), (snk, "in1".into()),
        ));
        c_flue.set_m(m_tot);
        c_flue.set_p(1.0e5);
        c_flue.set_h(h_flue);
        c_flue.base_mut().fluid = FluidComposition::from_map(&[
            ("CO2".into(), w_co2),
            ("H2O".into(), w_h2o),
            ("O2".into(), w_o2),
            ("N2".into(), w_n2),
        ]);

        nw_cc.add_connection(c_fuel);
        nw_cc.add_connection(c_air);
        nw_cc.add_connection(c_flue);
        nw_cc.check_topology().unwrap();

        let rep_cc = analyze_exergy(&nw_cc, ref_state);
        let cc = rep_cc.components.iter().find(|c| c.kind == "CombustionChamber").unwrap();
        assert!(cc.e_f > 50.0e6, "fuel exergy should exceed 50 MW, got {}", cc.e_f);
        assert!(cc.e_p > 20.0e6 && cc.e_p < cc.e_f, "flue exergy = {}", cc.e_p);
        assert!(cc.e_d > 0.0, "combustion exergy destruction must be positive, got {}", cc.e_d);
        assert!(cc.epsilon > 0.4 && cc.epsilon < 0.85, "combustion epsilon = {}", cc.epsilon);

        // 2. Irreversible mixing in Merge (pure N2 + pure O2 at same T0, p0 -> positive E_D!)
        let mut nw_m = Network::mock();
        let s_n2 = nw_m.add_component(Source::new(CompId(0), "s_n2"));
        let s_o2 = nw_m.add_component(Source::new(CompId(1), "s_o2"));
        let mg = nw_m.add_component(Merge::new(CompId(2), "mixer"));
        let snk_m = nw_m.add_component(Sink::new(CompId(3), "snk"));
        let mut m0 = Connection::new(ConnectionBase::new(
            ConnId(0), "n2", (s_n2, "out1".into()), (mg, "in1".into()),
        ));
        m0.set_m(0.768);
        m0.set_p(ref_state.p0);
        m0.set_h(nw_m.backend.h_pt("N2", ref_state.p0, ref_state.t0).unwrap());
        m0.base_mut().fluid = FluidComposition::from_map(&[("N2".into(), 1.0)]);

        let mut m1 = Connection::new(ConnectionBase::new(
            ConnId(1), "o2", (s_o2, "out1".into()), (mg, "in2".into()),
        ));
        m1.set_m(0.232);
        m1.set_p(ref_state.p0);
        m1.set_h(nw_m.backend.h_pt("O2", ref_state.p0, ref_state.t0).unwrap());
        m1.base_mut().fluid = FluidComposition::from_map(&[("O2".into(), 1.0)]);

        let mut m2 = Connection::new(ConnectionBase::new(
            ConnId(2), "mix", (mg, "out1".into()), (snk_m, "in1".into()),
        ));
        m2.set_m(1.0);
        m2.set_p(ref_state.p0);
        m2.set_h(
            nw_m.backend
                .h_mix_pt(&["N2", "O2"], &[0.768, 0.232], ref_state.p0, ref_state.t0, MixingRule::IDEAL)
                .unwrap(),
        );
        m2.base_mut().fluid =
            FluidComposition::from_map(&[("N2".into(), 0.768), ("O2".into(), 0.232)]);
        nw_m.add_connection(m0);
        nw_m.add_connection(m1);
        nw_m.add_connection(m2);
        nw_m.check_topology().unwrap();

        let rep_m = analyze_exergy(&nw_m, ref_state);
        let mixer = rep_m.components.iter().find(|c| c.kind == "Merge").unwrap();
        assert!(
            mixer.e_d > 40_000.0,
            "isothermal N2+O2 mixing must destroy ~44 kW of chemical exergy, got {}",
            mixer.e_d
        );

        // 3. Generator and Motor energy converters
        let mut nw_el = Network::mock();
        let ps = nw_el.add_component(PowerSource::new(CompId(0), "ps"));
        let g_id = nw_el.add_component(Generator::new(CompId(1), "gen"));
        let m_id = nw_el.add_component(Motor::new(CompId(2), "mot"));
        let pk = nw_el.add_component(PowerSink::new(CompId(3), "pk"));

        nw_el.components[g_id.0]
            .as_any_mut()
            .downcast_mut::<Generator>()
            .unwrap()
            .set_eta(0.95);
        nw_el.components[m_id.0]
            .as_any_mut()
            .downcast_mut::<Motor>()
            .unwrap()
            .set_eta(0.90);

        let mut pc0 = PowerConnection::new(ConnId(0), "p0", (ps, "power_out1".into()), (g_id, "power_in1".into()));
        pc0.set_e(1000.0);
        let pc1 = PowerConnection::new(ConnId(1), "p1", (g_id, "power_out1".into()), (m_id, "power_in1".into()));
        let pc2 = PowerConnection::new(ConnId(2), "p2", (m_id, "power_out1".into()), (pk, "power_in1".into()));
        nw_el.add_power_connection(pc0);
        nw_el.add_power_connection(pc1);
        nw_el.add_power_connection(pc2);
        assert_eq!(nw_el.solve("design").unwrap(), Status::Success);

        let rep_el = analyze_exergy(&nw_el, ref_state);
        let gen_ex = rep_el.components.iter().find(|c| c.kind == "Generator").unwrap();
        let mot_ex = rep_el.components.iter().find(|c| c.kind == "Motor").unwrap();
        assert!((gen_ex.e_f - 1000.0).abs() < 1e-6);
        assert!((gen_ex.e_p - 950.0).abs() < 1e-6);
        assert!((gen_ex.e_d - 50.0).abs() < 1e-6);
        assert!((gen_ex.epsilon - 0.95).abs() < 1e-9);
        assert!((mot_ex.e_f - 950.0).abs() < 1e-6);
        assert!((mot_ex.e_p - 855.0).abs() < 1e-6);
        assert!((mot_ex.e_d - 95.0).abs() < 1e-6);
        assert!((mot_ex.epsilon - 0.90).abs() < 1e-9);
        assert!((rep_el.total_destruction - 145.0).abs() < 1e-6);
        assert!((gen_ex.y_d + mot_ex.y_d - 1.0).abs() < 1e-9);
    }

    #[test]
    fn fuel_cell_electrolyzer_cycle_closer_and_sub_ambient_compressor() {
        let ref_state = ReferenceState::default();

        // 1. Sub-ambient Compressor (200 K -> ~270 K, both < T0 = 298.15 K)
        let mut nw_c = Network::mock();
        let s = nw_c.add_component(Source::new(CompId(0), "s"));
        let cp_id = nw_c.add_component(Compressor::new(CompId(1), "comp"));
        let cc_id = nw_c.add_component(CycleCloser::new(CompId(2), "cc"));
        let k = nw_c.add_component(Sink::new(CompId(3), "k"));
        let air = FluidComposition::from_map(&[("air".into(), 1.0)]);

        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0), "in", (s, "out1".into()), (cp_id, "in1".into()),
        ));
        c0.set_m(1.0);
        c0.set_p(1.0e5);
        c0.set_t(200.0);
        c0.base_mut().fluid = air.clone();

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(1), "mid", (cp_id, "out1".into()), (cc_id, "in1".into()),
        ));
        c1.set_p(2.5e5);
        c1.base_mut().fluid = air.clone();

        let mut c2 = Connection::new(ConnectionBase::new(
            ConnId(2), "out", (cc_id, "out1".into()), (k, "in1".into()),
        ));
        c2.set_m(1.0);
        c2.base_mut().fluid = air;

        nw_c.add_connection(c0);
        nw_c.add_connection(c1);
        nw_c.add_connection(c2);
        nw_c.components[cp_id.0]
            .as_any_mut()
            .downcast_mut::<Compressor>()
            .unwrap()
            .set_eta_s(0.8);
        assert_eq!(nw_c.solve("design").unwrap(), Status::Success);

        let rep_c = analyze_exergy(&nw_c, ref_state);
        let comp_ex = rep_c.components.iter().find(|c| c.kind == "Compressor").unwrap();
        let cc_ex = rep_c.components.iter().find(|c| c.kind == "CycleCloser").unwrap();
        assert!(comp_ex.e_f > 0.0 && comp_ex.e_p > 0.0);
        assert!(comp_ex.e_d > 0.0, "sub-ambient compressor e_d must be > 0, got {}", comp_ex.e_d);
        assert!(comp_ex.epsilon > 0.0 && comp_ex.epsilon < 1.0);
        assert_eq!(cc_ex.e_d, 0.0);
        assert_eq!(cc_ex.epsilon, 1.0);

        // 2. FuelCell: H2 + O2 -> H2O + electric power (-P > 0) + cooling heat
        let mut nw_fc = Network::mock();
        let s_cw = nw_fc.add_component(Source::new(CompId(0), "s_cw"));
        let s_o2 = nw_fc.add_component(Source::new(CompId(1), "s_o2"));
        let s_h2 = nw_fc.add_component(Source::new(CompId(2), "s_h2"));
        let fc_id = nw_fc.add_component(FuelCell::new(CompId(3), "fc"));
        let k_cw = nw_fc.add_component(Sink::new(CompId(4), "k_cw"));
        let k_h2o = nw_fc.add_component(Sink::new(CompId(5), "k_h2o"));

        let h_h2o_c1 = nw_fc.backend.h_pt("H2O", 1.0e5, 310.0).unwrap();
        let h_h2o_c2 = nw_fc.backend.h_pt("H2O", 1.0e5, 340.0).unwrap();
        let h_o2 = nw_fc.backend.h_pt("O2", 1.0e5, 298.15).unwrap();
        let h_h2 = nw_fc.backend.h_pt("H2", 1.0e5, 298.15).unwrap();
        let h_prod = nw_fc.backend.h_pt("H2O", 1.0e5, 350.0).unwrap();

        let make_stream = |id, label, src, dst, m, h, fluid: &str| {
            let mut c = Connection::new(ConnectionBase::new(ConnId(id), label, src, dst));
            c.set_m(m);
            c.set_p(1.0e5);
            c.set_h(h);
            c.base_mut().fluid = FluidComposition::from_map(&[(fluid.into(), 1.0)]);
            c
        };
        // Stoichiometric: 1 kg H2 + 7.9365 kg O2 -> 8.9365 kg H2O
        nw_fc.add_connection(make_stream(0, "cw_in", (s_cw, "out1".into()), (fc_id, "in1".into()), 20.0, h_h2o_c1, "H2O"));
        nw_fc.add_connection(make_stream(1, "o2_in", (s_o2, "out1".into()), (fc_id, "in2".into()), 7.9365, h_o2, "O2"));
        nw_fc.add_connection(make_stream(2, "h2_in", (s_h2, "out1".into()), (fc_id, "in3".into()), 1.0, h_h2, "H2"));
        nw_fc.add_connection(make_stream(3, "cw_out", (fc_id, "out1".into()), (k_cw, "in1".into()), 20.0, h_h2o_c2, "H2O"));
        nw_fc.add_connection(make_stream(4, "h2o_out", (fc_id, "out2".into()), (k_h2o, "in1".into()), 8.9365, h_prod, "H2O"));
        nw_fc.components[fc_id.0]
            .as_any_mut()
            .downcast_mut::<FuelCell>()
            .unwrap()
            .set_p(-70.0e6);
        nw_fc.check_topology().unwrap();

        let rep_fc = analyze_exergy(&nw_fc, ref_state);
        let fc_ex = rep_fc.components.iter().find(|c| c.kind == "FuelCell").unwrap();
        assert!(fc_ex.e_f > 100.0e6);
        assert!(fc_ex.e_p > 70.0e6);
        assert!(fc_ex.e_d > 0.0, "fuel cell e_d must be positive, got {}", fc_ex.e_d);
        assert!(fc_ex.epsilon > 0.5 && fc_ex.epsilon < 0.85, "fuel cell epsilon = {}", fc_ex.epsilon);

        // 3. WaterElectrolyzer: P + H2O -> H2 + O2
        let mut nw_we = Network::mock();
        let s_cw2 = nw_we.add_component(Source::new(CompId(0), "s_cw"));
        let s_feed = nw_we.add_component(Source::new(CompId(1), "s_feed"));
        let we_id = nw_we.add_component(WaterElectrolyzer::new(CompId(2), "we"));
        let k_cw2 = nw_we.add_component(Sink::new(CompId(3), "k_cw"));
        let k_o2 = nw_we.add_component(Sink::new(CompId(4), "k_o2"));
        let k_h2 = nw_we.add_component(Sink::new(CompId(5), "k_h2"));

        nw_we.add_connection(make_stream(0, "cw_in", (s_cw2, "out1".into()), (we_id, "in1".into()), 20.0, h_h2o_c1, "H2O"));
        nw_we.add_connection(make_stream(1, "feed", (s_feed, "out1".into()), (we_id, "in2".into()), 8.9365, h_h2o_c1, "H2O"));
        nw_we.add_connection(make_stream(2, "cw_out", (we_id, "out1".into()), (k_cw2, "in1".into()), 20.0, h_h2o_c2, "H2O"));
        nw_we.add_connection(make_stream(3, "o2_out", (we_id, "out2".into()), (k_o2, "in1".into()), 7.9365, h_o2, "O2"));
        nw_we.add_connection(make_stream(4, "h2_out", (we_id, "out3".into()), (k_h2, "in1".into()), 1.0, h_h2, "H2"));
        nw_we.components[we_id.0]
            .as_any_mut()
            .downcast_mut::<WaterElectrolyzer>()
            .unwrap()
            .set_p(200.0e6);
        nw_we.check_topology().unwrap();

        let rep_we = analyze_exergy(&nw_we, ref_state);
        let we_ex = rep_we.components.iter().find(|c| c.kind == "WaterElectrolyzer").unwrap();
        assert!((we_ex.e_f - 200.0e6).abs() < 1e-6);
        assert!(we_ex.e_p > 100.0e6 && we_ex.e_p < 130.0e6, "electrolyzer e_p = {}", we_ex.e_p);
        assert!(we_ex.e_d > 0.0, "electrolyzer e_d must be positive, got {}", we_ex.e_d);
        assert!(we_ex.epsilon > 0.5 && we_ex.epsilon < 0.7, "electrolyzer epsilon = {}", we_ex.epsilon);
    }
}
