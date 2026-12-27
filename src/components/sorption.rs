//! Sorption cycle components (`Absorber`, `Desorber`) matching TESPy v0.12,
//! together with the Pátek & Klomfar (2006) thermodynamic property correlations
//! for aqueous lithium bromide (`LiBr–H2O`) solutions.
//!
//! - [`Absorber`]: absorbs refrigerant vapor (`in1`) into a strong/concentrated
//!   absorbent solution (`in2`), rejecting heat `q` and producing a weak/diluted
//!   solution (`out1`).
//! - [`Desorber`]: generator of an absorption chiller/heat pump. Supplies heat
//!   `q` to a weak/diluted solution (`in1`), separating refrigerant vapor
//!   (`out1`) and a strong/concentrated solution (`out2`).
//!
//! In both components, the first fluid mass fraction on each solution stream
//! is used as the absorbent mass fraction (e.g. `LiBr` in a `LiBr–H2O` pair).
//!
//! # Reference
//! J. Pátek and J. Klomfar (2006), *"A computationally effective formulation
//! of the thermodynamic properties of LiBr–H2O solutions from 273 to 500 K
//! over full composition range"*, Int. J. Refrigeration 29(4), 566–578.

use super::base::{CompId, CompVar, Component, ComponentBase, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::fluid::{FluidBackend, IF97Backend};
use crate::units::Quantity;

/// Molar mass of pure water, kg/mol (IAPWS-95 / Pátek & Klomfar 2006).
const M_WATER: f64 = 0.018_015_268;
/// Molar mass of lithium bromide (`LiBr`), kg/mol (Pátek & Klomfar 2006).
const M_LIBR: f64 = 0.086_85;
/// Critical temperature of pure water, K.
const T_CRIT_WATER: f64 = 647.096;
/// Critical pressure of pure water, Pa.
const P_CRIT_WATER: f64 = 22.064e6;
/// Reference temperature `T_0` in Pátek & Klomfar (2006) Eq. (17), K.
const PK_T0: f64 = 221.0;
/// Critical molar enthalpy scaling constant `h_c` in Pátek & Klomfar (2006), J/mol.
const PK_H_C: f64 = 37_548.5;
/// Minimum valid temperature for the Pátek & Klomfar (2006) correlations, K.
const PK_T_MIN: f64 = 273.15;
/// Maximum valid temperature for the Pátek & Klomfar (2006) correlations, K.
const PK_T_MAX: f64 = 500.0;
/// Maximum valid `LiBr` mass fraction for the Pátek & Klomfar (2006) correlations.
const PK_XI_MAX: f64 = 0.75;
/// Lower bound for Wagner–Pruss supercooled water saturation inversion, K.
const WATER_THETA_MIN: f64 = 180.0;

/// Pátek & Klomfar (2006) Table 3 coefficients `(m_i, n_i, t_i, a_i)` for the
/// Dühring-type shifted water temperature `theta(T, x)` (8 terms).
const PK_THETA_COEFFS: [(i32, i32, i32, f64); 8] = [
    (3, 0, 0, -2.413_03e2),
    (4, 5, 0, 1.917_50e7),
    (4, 6, 0, -1.755_21e8),
    (8, 3, 0, 3.254_32e7),
    (1, 0, 1, 3.925_71e2),
    (1, 2, 1, -2.126_26e3),
    (4, 6, 1, 1.851_27e8),
    (6, 0, 1, 1.912_16e3),
];

/// Pátek & Klomfar (2006) Table 7 coefficients `(m_i, n_i, t_i, a_i)` for the
/// molar enthalpy of liquid `LiBr–H2O` solutions (Eq. 17, 30 terms).
const PK_H_COEFFS: [(i32, i32, i32, f64); 30] = [
    (1, 0, 0, 2.274_31),
    (1, 1, 0, -7.995_11),
    (2, 6, 0, 385.239),
    (3, 6, 0, -16_394.0),
    (6, 2, 0, -422.562),
    (1, 0, 1, 0.113_314),
    (3, 0, 1, -8.334_74),
    (5, 4, 1, -17_383.3),
    (4, 0, 2, 6.497_63),
    (5, 4, 2, 3_245.52),
    (5, 5, 2, -13_464.3),
    (6, 5, 2, 39_932.2),
    (6, 6, 2, -258_877.0),
    (1, 0, 3, -0.001_930_46),
    (2, 3, 3, 2.806_16),
    (2, 5, 3, -40.447_9),
    (2, 7, 3, 145.342),
    (5, 0, 3, -2.748_73),
    (6, 3, 3, -449.743),
    (7, 1, 3, -12.179_4),
    (1, 0, 4, -0.005_837_39),
    (1, 4, 4, 0.233_910),
    (2, 2, 4, 0.341_888),
    (2, 6, 4, 8.852_59),
    (2, 7, 4, -17.873_1),
    (3, 0, 4, 0.073_517_9),
    (1, 0, 5, -0.000_179_430),
    (1, 1, 5, 0.001_842_61),
    (1, 2, 5, -0.006_242_82),
    (1, 3, 5, 0.006_847_65),
];

/// Convert `LiBr` mass fraction `xi` (`0 <= xi <= 0.75`) to `LiBr` mole fraction `x`.
#[inline]
fn xi_to_mole_fraction(xi: f64) -> f64 {
    let n_libr = xi / M_LIBR;
    let n_water = (1.0 - xi) / M_WATER;
    n_libr / (n_libr + n_water)
}

/// IAPWS-95 (Wagner & Pruss, 1993) vapor pressure of pure liquid water `p_s(T)`
/// in Pa (Pátek & Klomfar 2006 Eq. 5). Smoothly extends to supercooled liquid
/// water (`theta < 273.15 K`) required for concentrated low-temperature `LiBr`
/// solutions.
fn water_psat_iapws95(t_k: f64) -> Option<f64> {
    if !t_k.is_finite() || !(WATER_THETA_MIN..=T_CRIT_WATER).contains(&t_k) {
        return None;
    }
    let tau = 1.0 - t_k / T_CRIT_WATER;
    let tau_sqrt = tau.sqrt();
    let tau2 = tau * tau;
    let tau3 = tau2 * tau;
    let tau4 = tau2 * tau2;
    let poly = -7.859_517_83 * tau
        + 1.844_082_59 * (tau * tau_sqrt)
        - 11.786_649_7 * tau3
        + 22.680_741_1 * (tau3 * tau_sqrt)
        - 15.961_871_9 * tau4
        + 1.801_225_02 * (tau4 * tau3 * tau_sqrt);
    let p = P_CRIT_WATER * ((T_CRIT_WATER / t_k) * poly).exp();
    p.is_finite().then_some(p)
}

/// Invert `water_psat_iapws95(T) == p_pa` for `T` in K via bisection on
/// `ln(p_s(T))` over `[WATER_THETA_MIN, T_CRIT_WATER]`.
fn water_tsat_iapws95(p_pa: f64) -> Option<f64> {
    if !p_pa.is_finite() || p_pa <= 0.0 || p_pa > P_CRIT_WATER {
        return None;
    }
    let p_min = water_psat_iapws95(WATER_THETA_MIN)?;
    if p_pa < p_min {
        return None;
    }
    let target = p_pa.ln();
    let mut lo = WATER_THETA_MIN;
    let mut hi = T_CRIT_WATER;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let f_mid = water_psat_iapws95(mid)?.ln() - target;
        if f_mid.abs() < 1e-13 || (hi - lo) < 1e-12 {
            return Some(mid);
        }
        if f_mid < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Evaluate the two linear-in-`T` sums `(s0, s1)` of Pátek & Klomfar's
/// `theta(T, x) = T * (1 - s1 / T_c) - s0` relation for a given `LiBr` mass fraction `xi`.
fn pk_theta_sums(xi: f64) -> (f64, f64) {
    let x = xi_to_mole_fraction(xi);
    let dx = (0.4 - x).abs();
    let mut s0 = 0.0;
    let mut s1 = 0.0;
    for &(m, n, t, a) in &PK_THETA_COEFFS {
        let term = a * x.powi(m) * dx.powi(n);
        if t == 0 {
            s0 += term;
        } else {
            s1 += term;
        }
    }
    (s0, s1)
}

/// Evaluate Pátek & Klomfar's shifted pure-water temperature `theta(T, xi)` in K.
fn pk_theta(t_k: f64, xi: f64) -> f64 {
    let (s0, s1) = pk_theta_sums(xi);
    t_k * (1.0 - s1 / T_CRIT_WATER) - s0
}

/// Equilibrium water vapor pressure `p_sat(T, xi)` (Pa) above an aqueous
/// `LiBr–H2O` solution using Pátek & Klomfar (2006), Int. J. Refrig. 29(4),
/// 566–578.
///
/// Valid for `273.15 K <= t_k <= 500.0 K` and `0.0 <= xi <= 0.75` (`LiBr` mass
/// fraction). Returns `None` if inputs are out of range or non-finite.
pub fn libr_h2o_p_sat(t_k: f64, xi: f64) -> Option<f64> {
    if !t_k.is_finite()
        || !xi.is_finite()
        || !(PK_T_MIN..=PK_T_MAX).contains(&t_k)
        || !(0.0..=PK_XI_MAX).contains(&xi)
    {
        return None;
    }
    let theta = pk_theta(t_k, xi);
    water_psat_iapws95(theta)
}

/// Equilibrium saturation temperature `T_sat(p, xi)` (K) of an aqueous
/// `LiBr–H2O` solution at vapor pressure `p_pa` (Pa) and `LiBr` mass fraction
/// `xi` (`0.0 <= xi <= 0.75`) via Pátek & Klomfar (2006).
///
/// Because `theta(T, x)` is linear in `T`, inverting `p_sat(T, xi) == p_pa`
/// reduces to inverting pure-water saturation `p_s(theta) == p_pa` followed by
/// the exact closed-form relation `T = (theta + s0) / (1 - s1 / T_c)`.
pub fn libr_h2o_t_sat(p_pa: f64, xi: f64) -> Option<f64> {
    if !p_pa.is_finite()
        || !xi.is_finite()
        || p_pa <= 0.0
        || !(0.0..=PK_XI_MAX).contains(&xi)
    {
        return None;
    }
    let theta = water_tsat_iapws95(p_pa)?;
    let (s0, s1) = pk_theta_sums(xi);
    let denom = 1.0 - s1 / T_CRIT_WATER;
    if denom.abs() < 1e-12 {
        return None;
    }
    let t_k = (theta + s0) / denom;
    if !t_k.is_finite() || !((PK_T_MIN - 1e-6)..=(PK_T_MAX + 1e-6)).contains(&t_k) {
        return None;
    }
    Some(t_k.clamp(PK_T_MIN, PK_T_MAX))
}

/// Specific enthalpy `h(T, xi)` (J/kg) of a liquid `LiBr–H2O` solution using
/// Pátek & Klomfar (2006), Eq. (17) / Table 7:
///
/// `h_mol(T, x) = (1 - x) * h_w_mol(T) + h_c * sum_{i=1}^{30} a_i * x^{m_i} * |0.4 - x|^{n_i} * (T_c / (T - T_0))^{t_i}`
///
/// converted to specific enthalpy by dividing by the mean molar mass
/// `M_sol = x * M_LiBr + (1 - x) * M_H2O`, where `h_w_mol(T)` is the saturated
/// liquid molar enthalpy of pure water from IAPWS-IF97 Region 1.
///
/// Valid for `273.15 K <= t_k <= 500.0 K` and `0.0 <= xi <= 0.75` (`LiBr` mass
/// fraction). At `xi == 0.0` this reduces identically to pure liquid water `h'(T)`.
pub fn libr_h2o_h(t_k: f64, xi: f64) -> Option<f64> {
    if !t_k.is_finite()
        || !xi.is_finite()
        || !(PK_T_MIN..=PK_T_MAX).contains(&t_k)
        || !(0.0..=PK_XI_MAX).contains(&xi)
    {
        return None;
    }
    let p_w = IF97Backend::psat_t(t_k).ok()?;
    let (h_w_kg, _, _, _) = IF97Backend::region1_props(p_w, t_k);
    if xi == 0.0 {
        return Some(h_w_kg);
    }

    let x = xi_to_mole_fraction(xi);
    let m_sol = x * M_LIBR + (1.0 - x) * M_WATER;
    let h_w_mol = h_w_kg * M_WATER;
    let dx = (0.4 - x).abs();
    let tau = T_CRIT_WATER / (t_k - PK_T0);

    let mut sum = 0.0;
    for &(m, n, t, a) in &PK_H_COEFFS {
        sum += a * x.powi(m) * dx.powi(n) * tau.powi(t);
    }
    let h_mol = (1.0 - x) * h_w_mol + PK_H_C * sum;
    let h_kg = h_mol / m_sol;
    h_kg.is_finite().then_some(h_kg)
}

/// Invert `libr_h2o_p_sat(t_k, xi) == p_pa` for the equilibrium `LiBr` mass
/// fraction `xi` in `[0.0, 0.75]`.
///
/// Because `theta(T, xi)` is strictly decreasing in `xi` across `[0.0, 0.75]`
/// for all `T in [273.15, 500.0] K`, bisection locates the unique equilibrium
/// composition to `< 1e-12` whenever `p_sat(t_k, 0.75) <= p_pa <= p_sat(t_k, 0.0)`.
pub fn libr_h2o_xi_from_pt(p_pa: f64, t_k: f64) -> Option<f64> {
    if !p_pa.is_finite()
        || !t_k.is_finite()
        || p_pa <= 0.0
        || !(PK_T_MIN..=PK_T_MAX).contains(&t_k)
    {
        return None;
    }
    let theta_target = water_tsat_iapws95(p_pa)?;
    let th_lo_xi = pk_theta(t_k, 0.0);
    let th_hi_xi = pk_theta(t_k, PK_XI_MAX);
    if theta_target > th_lo_xi + 1e-9 || theta_target < th_hi_xi - 1e-9 {
        return None;
    }
    if theta_target >= th_lo_xi {
        return Some(0.0);
    }
    if theta_target <= th_hi_xi {
        return Some(PK_XI_MAX);
    }

    let mut lo = 0.0;
    let mut hi = PK_XI_MAX;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let diff = pk_theta(t_k, mid) - theta_target;
        if diff.abs() < 1e-12 || (hi - lo) < 1e-13 {
            return Some(mid);
        }
        // `pk_theta` decreases monotonically with `xi`.
        if diff > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// Extract the absorbent concentration (first fluid mass fraction), if any.
fn absorbent_fraction(conn: &Connection) -> Option<f64> {
    conn.base().fluid.get(0)
}

/// Absorber component (`in1` vapor, `in2` strong solution → `out1` weak solution).
#[derive(Debug, Clone)]
pub struct Absorber {
    /// Common component bookkeeping.
    pub base: ComponentBase,
    /// Heat rejected (W, [`CompVar::Heat`]; negative for heat leaving the absorber).
    pub q: f64,
    /// Optional target weak-solution absorbent mass fraction.
    pub xi_weak: Option<f64>,
    /// Optional absorber pressure (Pa).
    pub p_abs: Option<f64>,
    /// Optional equilibrium weak-solution outlet temperature `T_out` (K).
    /// When set, adds an [`EquationKey::OutletState`] constraint forcing
    /// `out1.h == libr_h2o_h(t_out, xi_out1)`.
    pub equilibrium_t_out: Option<f64>,
}

impl Absorber {
    /// Create a new [`Absorber`] with default parameters (`q` unsolved/`NaN`).
    pub fn new(id: CompId, label: &str) -> Self {
        Absorber {
            base: ComponentBase::new(id, label),
            q: f64::NAN,
            xi_weak: None,
            p_abs: None,
            equilibrium_t_out: None,
        }
    }

    /// Set the absorbed/rejected heat transfer rate `q` (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
    }

    /// Specify the equilibrium weak-solution outlet temperature `t_k` (K).
    ///
    /// When set, the absorber contributes an [`EquationKey::OutletState`]
    /// equation equating `out1.h` to the Pátek–Klomfar (2006) `LiBr–H2O`
    /// liquid enthalpy `libr_h2o_h(t_k, xi_out1)`.
    pub fn set_equilibrium_t(&mut self, t_k: f64) {
        self.equilibrium_t_out = Some(t_k);
    }

    /// Equilibrium `LiBr–H2O` vapor pressure (Pa) at `equilibrium_t_out` and `xi`.
    pub fn equilibrium_p_sat(&self, xi: f64) -> Option<f64> {
        libr_h2o_p_sat(self.equilibrium_t_out?, xi)
    }

    /// Equilibrium `LiBr` mass fraction at pressure `p_pa` (Pa) and `equilibrium_t_out`.
    pub fn equilibrium_xi(&self, p_pa: f64) -> Option<f64> {
        libr_h2o_xi_from_pt(p_pa, self.equilibrium_t_out?)
    }

    /// Equilibrium `LiBr–H2O` saturation temperature (K) at `(p_pa, xi)`.
    pub fn saturation_t(p_pa: f64, xi: f64) -> Option<f64> {
        libr_h2o_t_sat(p_pa, xi)
    }

    /// Equilibrium `LiBr–H2O` specific enthalpy (J/kg) at `equilibrium_t_out` and `xi`.
    pub fn equilibrium_h(&self, xi: f64) -> Option<f64> {
        libr_h2o_h(self.equilibrium_t_out?, xi)
    }
}

impl Component for Absorber {
    fn base(&self) -> &ComponentBase {
        &self.base
    }

    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }

    fn kind(&self) -> &str {
        "Absorber"
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidBalance,
            EquationKey::EnergyBalance,
            EquationKey::PressureEquality,
        ];
        if self.equilibrium_t_out.is_some() {
            keys.push(EquationKey::OutletState);
        }
        keys
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return None;
        }
        let in1 = conns[self.base.inl[0].0].base();
        let in2 = conns[self.base.inl[1].0].base();
        let out1 = conns[self.base.outl[0].0].base();

        match key {
            EquationKey::MassFlowEquality => Some(out1.m - (in1.m + in2.m)),
            EquationKey::FluidBalance => {
                let x_in2 = absorbent_fraction(&conns[self.base.inl[1].0])?;
                let x_out1 = absorbent_fraction(&conns[self.base.outl[0].0])?;
                Some(out1.m * x_out1 - in2.m * x_in2)
            }
            EquationKey::EnergyBalance => {
                let q = self.base.heat.unwrap_or(self.q);
                Some(q - (out1.m * out1.h - in1.m * in1.h - in2.m * in2.h))
            }
            EquationKey::PressureEquality => Some(out1.p - in2.p),
            EquationKey::OutletState => {
                let t_out = self.equilibrium_t_out?;
                let x_out1 = absorbent_fraction(&conns[self.base.outl[0].0])?;
                let h_eq = libr_h2o_h(t_out, x_out1)?;
                Some(out1.h - h_eq)
            }
            _ => None,
        }
    }

    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return Vec::new();
        }
        let i1 = self.base.inl[0];
        let i2 = self.base.inl[1];
        let o1 = self.base.outl[0];

        match key {
            EquationKey::MassFlowEquality => vec![
                (i1, Quantity::MassFlow),
                (i2, Quantity::MassFlow),
                (o1, Quantity::MassFlow),
            ],
            EquationKey::FluidBalance => vec![
                (i2, Quantity::MassFlow),
                (o1, Quantity::MassFlow),
            ],
            EquationKey::EnergyBalance => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Enthalpy),
                (i2, Quantity::MassFlow),
                (i2, Quantity::Enthalpy),
                (o1, Quantity::MassFlow),
                (o1, Quantity::Enthalpy),
            ],
            EquationKey::PressureEquality => vec![
                (i2, Quantity::Pressure),
                (o1, Quantity::Pressure),
            ],
            EquationKey::OutletState if self.equilibrium_t_out.is_some() => {
                vec![(o1, Quantity::Enthalpy)]
            }
            _ => Vec::new(),
        }
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }

    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Heat => self.base.heat.unwrap_or(self.q),
            CompVar::Power => self.base.power.unwrap_or(f64::NAN),
        }
    }

    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Heat => {
                self.q = value;
                self.base.heat = Some(value);
            }
            CompVar::Power => {
                self.base.power = Some(value);
            }
        }
    }
}

/// Desorber (generator) component (`in1` weak solution → `out1` vapor, `out2` strong solution).
#[derive(Debug, Clone)]
pub struct Desorber {
    /// Common component bookkeeping.
    pub base: ComponentBase,
    /// Heat input (W, [`CompVar::Heat`]; positive for heat entering the desorber).
    pub q: f64,
    /// Optional equilibrium strong-solution outlet temperature `T_out` (K).
    /// When set, adds an [`EquationKey::OutletState`] constraint forcing
    /// `out2.h == libr_h2o_h(t_out, xi_out2)`.
    pub equilibrium_t_out: Option<f64>,
}

impl Desorber {
    /// Create a new [`Desorber`] with default parameters (`q` unsolved/`NaN`).
    pub fn new(id: CompId, label: &str) -> Self {
        Desorber {
            base: ComponentBase::new(id, label),
            q: f64::NAN,
            equilibrium_t_out: None,
        }
    }

    /// Set the heat input `q` (W).
    pub fn set_q(&mut self, q: f64) {
        self.q = q;
        self.base.heat = Some(q);
    }

    /// Specify the equilibrium strong-solution outlet temperature `t_k` (K).
    ///
    /// When set, the desorber contributes an [`EquationKey::OutletState`]
    /// equation equating `out2.h` to the Pátek–Klomfar (2006) `LiBr–H2O`
    /// liquid enthalpy `libr_h2o_h(t_k, xi_out2)`.
    pub fn set_equilibrium_t(&mut self, t_k: f64) {
        self.equilibrium_t_out = Some(t_k);
    }

    /// Equilibrium `LiBr–H2O` vapor pressure (Pa) at `equilibrium_t_out` and `xi`.
    pub fn equilibrium_p_sat(&self, xi: f64) -> Option<f64> {
        libr_h2o_p_sat(self.equilibrium_t_out?, xi)
    }

    /// Equilibrium `LiBr` mass fraction at pressure `p_pa` (Pa) and `equilibrium_t_out`.
    pub fn equilibrium_xi(&self, p_pa: f64) -> Option<f64> {
        libr_h2o_xi_from_pt(p_pa, self.equilibrium_t_out?)
    }

    /// Equilibrium `LiBr–H2O` saturation temperature (K) at `(p_pa, xi)`.
    pub fn saturation_t(p_pa: f64, xi: f64) -> Option<f64> {
        libr_h2o_t_sat(p_pa, xi)
    }

    /// Equilibrium `LiBr–H2O` specific enthalpy (J/kg) at `equilibrium_t_out` and `xi`.
    pub fn equilibrium_h(&self, xi: f64) -> Option<f64> {
        libr_h2o_h(self.equilibrium_t_out?, xi)
    }
}

impl Component for Desorber {
    fn base(&self) -> &ComponentBase {
        &self.base
    }

    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }

    fn kind(&self) -> &str {
        "Desorber"
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = vec![
            EquationKey::MassFlowEquality,
            EquationKey::FluidBalance,
            EquationKey::EnergyBalance,
            EquationKey::PressureEquality,
        ];
        if self.equilibrium_t_out.is_some() {
            keys.push(EquationKey::OutletState);
        }
        keys
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if self.base.inl.is_empty() || self.base.outl.len() < 2 {
            return None;
        }
        let in1 = conns[self.base.inl[0].0].base();
        let out1 = conns[self.base.outl[0].0].base();
        let out2 = conns[self.base.outl[1].0].base();

        match key {
            EquationKey::MassFlowEquality => Some((out1.m + out2.m) - in1.m),
            EquationKey::FluidBalance => {
                let x_in1 = absorbent_fraction(&conns[self.base.inl[0].0])?;
                let x_out2 = absorbent_fraction(&conns[self.base.outl[1].0])?;
                Some(out2.m * x_out2 - in1.m * x_in1)
            }
            EquationKey::EnergyBalance => {
                let q = self.base.heat.unwrap_or(self.q);
                Some(q - (out1.m * out1.h + out2.m * out2.h - in1.m * in1.h))
            }
            EquationKey::PressureEquality => Some(out1.p - out2.p),
            EquationKey::OutletState => {
                let t_out = self.equilibrium_t_out?;
                let x_out2 = absorbent_fraction(&conns[self.base.outl[1].0])?;
                let h_eq = libr_h2o_h(t_out, x_out2)?;
                Some(out2.h - h_eq)
            }
            _ => None,
        }
    }

    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        if self.base.inl.is_empty() || self.base.outl.len() < 2 {
            return Vec::new();
        }
        let i1 = self.base.inl[0];
        let o1 = self.base.outl[0];
        let o2 = self.base.outl[1];

        match key {
            EquationKey::MassFlowEquality => vec![
                (i1, Quantity::MassFlow),
                (o1, Quantity::MassFlow),
                (o2, Quantity::MassFlow),
            ],
            EquationKey::FluidBalance => vec![
                (i1, Quantity::MassFlow),
                (o2, Quantity::MassFlow),
            ],
            EquationKey::EnergyBalance => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Enthalpy),
                (o1, Quantity::MassFlow),
                (o1, Quantity::Enthalpy),
                (o2, Quantity::MassFlow),
                (o2, Quantity::Enthalpy),
            ],
            EquationKey::PressureEquality => vec![
                (o1, Quantity::Pressure),
                (o2, Quantity::Pressure),
            ],
            EquationKey::OutletState if self.equilibrium_t_out.is_some() => {
                vec![(o2, Quantity::Enthalpy)]
            }
            _ => Vec::new(),
        }
    }

    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Heat]
    }

    fn comp_var_value(&self, var: CompVar) -> f64 {
        match var {
            CompVar::Heat => self.base.heat.unwrap_or(self.q),
            CompVar::Power => self.base.power.unwrap_or(f64::NAN),
        }
    }

    fn set_comp_var(&mut self, var: CompVar, value: f64) {
        match var {
            CompVar::Heat => {
                self.q = value;
                self.base.heat = Some(value);
            }
            CompVar::Power => {
                self.base.power = Some(value);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::{Sink, Source};
    use crate::connections::ConnectionBase;
    use crate::data::FluidComposition;
    use crate::fluid::MockFluidBackend;
    use crate::solver::{Network, Status};

    #[allow(clippy::too_many_arguments)]
    fn make_conn(
        id: usize,
        label: &str,
        src: CompId,
        src_port: &str,
        dst: CompId,
        dst_port: &str,
        m: f64,
        p: f64,
        h: f64,
        x_libr: f64,
    ) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id),
            label,
            (src, src_port.into()),
            (dst, dst_port.into()),
        ));
        c.set_m(m);
        c.set_p(p);
        c.set_h(h);
        c.base_mut().fluid = FluidComposition::from_map(&[
            ("LiBr".into(), x_libr),
            ("water".into(), 1.0 - x_libr),
        ]);
        c
    }

    #[test]
    fn absorber_balanced_libr_h2o_residuals_are_zero() {
        let backend = MockFluidBackend::new();
        let mut abs = Absorber::new(CompId(2), "absorber");
        abs.base.inl = vec![ConnId(0), ConnId(1)];
        abs.base.outl = vec![ConnId(2)];
        abs.p_abs = Some(1_000.0);
        abs.xi_weak = Some(0.54);
        abs.set_comp_var(CompVar::Heat, -137_200.0);

        let conns = vec![
            // in1: refrigerant vapor (pure H2O)
            make_conn(0, "vapor_in", CompId(0), "out1", CompId(2), "in1", 0.05, 1_000.0, 2_514_000.0, 0.0),
            // in2: strong LiBr solution (60% LiBr)
            make_conn(1, "strong_in", CompId(1), "out1", CompId(2), "in2", 0.45, 1_000.0, 120_000.0, 0.60),
            // out1: weak LiBr solution (54% LiBr)
            make_conn(2, "weak_out", CompId(2), "out1", CompId(3), "in1", 0.50, 1_000.0, 85_000.0, 0.54),
        ];

        assert_eq!(abs.kind(), "Absorber");
        assert_eq!(abs.comp_vars(), vec![CompVar::Heat]);
        assert_eq!(abs.comp_var_value(CompVar::Heat), -137_200.0);

        for key in abs.equation_keys() {
            let r = abs.eval_residual(&key, &conns, &backend).unwrap();
            assert!(r.abs() < 1e-9, "Absorber residual {:?} = {}", key, r);
        }
    }

    #[test]
    fn desorber_balanced_libr_h2o_residuals_are_zero() {
        let backend = MockFluidBackend::new();
        let mut des = Desorber::new(CompId(2), "desorber");
        des.base.inl = vec![ConnId(0)];
        des.base.outl = vec![ConnId(1), ConnId(2)];
        des.set_comp_var(CompVar::Heat, 147_000.0);

        let conns = vec![
            // in1: weak LiBr solution (54% LiBr)
            make_conn(0, "weak_in", CompId(0), "out1", CompId(2), "in1", 0.50, 10_000.0, 160_000.0, 0.54),
            // out1: refrigerant vapor (pure H2O)
            make_conn(1, "vapor_out", CompId(2), "out1", CompId(3), "in1", 0.05, 10_000.0, 2_650_000.0, 0.0),
            // out2: strong LiBr solution (60% LiBr)
            make_conn(2, "strong_out", CompId(2), "out2", CompId(4), "in1", 0.45, 10_000.0, 210_000.0, 0.60),
        ];

        assert_eq!(des.kind(), "Desorber");
        assert_eq!(des.comp_vars(), vec![CompVar::Heat]);
        assert_eq!(des.comp_var_value(CompVar::Heat), 147_000.0);

        for key in des.equation_keys() {
            let r = des.eval_residual(&key, &conns, &backend).unwrap();
            assert!(r.abs() < 1e-9, "Desorber residual {:?} = {}", key, r);
        }
    }

    #[test]
    fn libr_h2o_pure_water_limit_matches_if97() {
        for &t_k in &[273.15, 298.15, 313.15, 373.15, 450.0, 500.0] {
            let p_libr = libr_h2o_p_sat(t_k, 0.0).unwrap();
            let p_if97 = IF97Backend::psat_t(t_k).unwrap();
            let rel_p = (p_libr - p_if97).abs() / p_if97;
            assert!(rel_p < 2e-4, "T={t_k}: p_libr={p_libr}, p_if97={p_if97}");

            let h_libr = libr_h2o_h(t_k, 0.0).unwrap();
            let (h_if97, _, _, _) = IF97Backend::region1_props(p_if97, t_k);
            assert!(
                (h_libr - h_if97).abs() < 1e-6,
                "T={t_k}: h_libr={h_libr}, h_if97={h_if97}"
            );
        }
    }

    #[test]
    fn libr_h2o_p_sat_t_sat_xi_round_trips() {
        let cases = [
            (298.15, 0.0),
            (303.15, 0.60), // supercooled theta < 273.15 K
            (313.15, 0.55),
            (353.15, 0.60),
            (400.0, 0.50),
            (450.0, 0.70),
            (500.0, 0.75),
        ];
        for &(t_k, xi) in &cases {
            let p = libr_h2o_p_sat(t_k, xi).unwrap();
            let t_back = libr_h2o_t_sat(p, xi).unwrap();
            assert!(
                (t_back - t_k).abs() < 1e-8,
                "T round-trip failed for ({t_k}, {xi}): got {t_back}"
            );
            let xi_back = libr_h2o_xi_from_pt(p, t_k).unwrap();
            assert!(
                (xi_back - xi).abs() < 1e-9,
                "xi round-trip failed for ({t_k}, {xi}): got {xi_back}"
            );
        }

        // Domain boundary checks
        assert!(libr_h2o_p_sat(260.0, 0.5).is_none());
        assert!(libr_h2o_p_sat(520.0, 0.5).is_none());
        assert!(libr_h2o_p_sat(313.15, -0.01).is_none());
        assert!(libr_h2o_p_sat(313.15, 0.80).is_none());
        assert!(libr_h2o_h(260.0, 0.5).is_none());
        assert!(libr_h2o_h(313.15, 0.80).is_none());
        assert!(libr_h2o_t_sat(-10.0, 0.5).is_none());
        // Pressure above pure water saturation at 313.15 K (~7.38 kPa) has no equilibrium xi
        assert!(libr_h2o_xi_from_pt(10_000.0, 313.15).is_none());
    }

    #[test]
    fn libr_h2o_physical_benchmarks_absorber_and_desorber() {
        // Absorber benchmark: 40 °C (313.15 K), 55 wt% LiBr
        // Pátek & Klomfar (2006): p_sat ≈ 1.215 kPa, h ≈ 94.4 kJ/kg (ASHRAE 1979: 93.65 kJ/kg)
        let p_abs = libr_h2o_p_sat(313.15, 0.55).unwrap();
        let h_abs = libr_h2o_h(313.15, 0.55).unwrap();
        assert!(
            (1_000.0..=1_500.0).contains(&p_abs),
            "40°C/55% p_sat = {p_abs} Pa"
        );
        assert!(
            (90_000.0..=100_000.0).contains(&h_abs),
            "40°C/55% h = {h_abs} J/kg"
        );

        // 40 °C, 60 wt% LiBr: enthalpy rises with salt concentration beyond ~50% minimum (~118 kJ/kg)
        let h_40_60 = libr_h2o_h(313.15, 0.60).unwrap();
        assert!(
            (110_000.0..=125_000.0).contains(&h_40_60),
            "40°C/60% h = {h_40_60} J/kg"
        );

        // Desorber benchmark: 80 °C (353.15 K), 60 wt% LiBr
        // Pátek & Klomfar (2006): p_sat ≈ 5.79 kPa (water T_sat ≈ 35.5°C), h ≈ 194.5 kJ/kg
        let p_des = libr_h2o_p_sat(353.15, 0.60).unwrap();
        let h_des = libr_h2o_h(353.15, 0.60).unwrap();
        assert!(
            (5_400.0..=6_300.0).contains(&p_des),
            "80°C/60% p_sat = {p_des} Pa"
        );
        assert!(
            (190_000.0..=205_000.0).contains(&h_des),
            "80°C/60% h = {h_des} J/kg"
        );

        // Desorber at 90 °C (363.15 K), 60 wt% LiBr: p_sat ≈ 9.17 kPa
        let p_des_90 = libr_h2o_p_sat(363.15, 0.60).unwrap();
        assert!(
            (8_500.0..=10_000.0).contains(&p_des_90),
            "90°C/60% p_sat = {p_des_90} Pa"
        );

        // Specific heat capacity consistency: dh/dT ≈ 2.03 kJ/(kg·K) at 40°C/55%
        let cp_abs = libr_h2o_h(313.65, 0.55).unwrap() - libr_h2o_h(312.65, 0.55).unwrap();
        assert!(
            (1_950.0..=2_100.0).contains(&cp_abs),
            "40°C/55% cp = {cp_abs} J/(kg·K)"
        );
    }

    #[test]
    fn network_solve_absorber_with_equilibrium_t_out() {
        let mut nw = Network::mock();
        let src_vap = nw.add_component(Source::new(CompId(0), "vapor_src"));
        let src_str = nw.add_component(Source::new(CompId(1), "strong_src"));
        let mut absorber = Absorber::new(CompId(2), "absorber");
        let t_out = 313.15; // 40 °C weak solution leaving the absorber
        absorber.set_equilibrium_t(t_out);
        let abs_id = nw.add_component(absorber);
        let snk_wk = nw.add_component(Sink::new(CompId(3), "weak_snk"));

        let p_abs = libr_h2o_p_sat(t_out, 0.55).unwrap();
        let h_strong_in = libr_h2o_h(333.15, 0.60).unwrap(); // 60 °C strong solution entering

        // in1: saturated water vapor from evaporator (0.05 kg/s)
        let mut c_vap = Connection::new(ConnectionBase::new(
            ConnId(0),
            "vapor_in",
            (src_vap, "out1".into()),
            (abs_id, "in1".into()),
        ));
        c_vap.set_m(0.05);
        c_vap.set_p(p_abs);
        c_vap.set_h(2_519_000.0);
        c_vap.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.0), ("water".into(), 1.0)]);

        // in2: strong LiBr solution (60% LiBr) — mass flow solved from LiBr balance
        let mut c_str = Connection::new(ConnectionBase::new(
            ConnId(1),
            "strong_in",
            (src_str, "out1".into()),
            (abs_id, "in2".into()),
        ));
        c_str.set_p(p_abs);
        c_str.set_h(h_strong_in);
        c_str.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.60), ("water".into(), 0.40)]);

        // out1: weak LiBr solution (55% LiBr) — m, p, AND h all FREE (h solved via equilibrium_t_out!)
        let mut c_wk = Connection::new(ConnectionBase::new(
            ConnId(2),
            "weak_out",
            (abs_id, "out1".into()),
            (snk_wk, "in1".into()),
        ));
        c_wk.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.55), ("water".into(), 0.45)]);

        let id_vap = nw.add_connection(c_vap);
        let id_str = nw.add_connection(c_str);
        let id_wk = nw.add_connection(c_wk);

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);

        let m_str = nw.connection(id_str).base().m;
        let m_wk = nw.connection(id_wk).base().m;
        let p_wk = nw.connection(id_wk).base().p;
        let h_wk = nw.connection(id_wk).base().h;
        let q_abs = nw.components[abs_id.0].comp_var_value(CompVar::Heat);

        let expected_h_wk = libr_h2o_h(t_out, 0.55).unwrap();
        // Exact mass/salt balance: m_wk * 0.55 = m_str * 0.60 and m_wk = m_str + 0.05
        // => m_str = 0.55 kg/s, m_wk = 0.60 kg/s
        assert!((m_str - 0.55).abs() < 1e-8, "m_str = {m_str}");
        assert!((m_wk - 0.60).abs() < 1e-8, "m_wk = {m_wk}");
        assert!((p_wk - p_abs).abs() < 1e-6, "p_wk = {p_wk}");
        assert!(
            (h_wk - expected_h_wk).abs() < 1e-4,
            "h_wk = {h_wk}, expected = {expected_h_wk}"
        );

        let h_vap = nw.connection(id_vap).base().h;
        let expected_q = m_wk * expected_h_wk - 0.05 * h_vap - m_str * h_strong_in;
        assert!(
            (q_abs - expected_q).abs() < 1e-2,
            "q_abs = {q_abs}, expected = {expected_q}"
        );
        assert!(q_abs < 0.0, "absorber must reject heat (q < 0), got {q_abs}");
    }

    #[test]
    fn network_solve_desorber_with_equilibrium_t_out() {
        let mut nw = Network::mock();
        let src_wk = nw.add_component(Source::new(CompId(0), "weak_src"));
        let mut desorber = Desorber::new(CompId(1), "desorber");
        let t_out = 353.15; // 80 °C strong solution leaving the desorber
        desorber.set_equilibrium_t(t_out);
        let des_id = nw.add_component(desorber);
        let snk_vap = nw.add_component(Sink::new(CompId(2), "vapor_snk"));
        let snk_str = nw.add_component(Sink::new(CompId(3), "strong_snk"));

        let p_des = libr_h2o_p_sat(t_out, 0.60).unwrap();
        let h_wk_in = libr_h2o_h(338.15, 0.55).unwrap(); // 65 °C preheated weak solution

        let mut c_wk = Connection::new(ConnectionBase::new(
            ConnId(0),
            "weak_in",
            (src_wk, "out1".into()),
            (des_id, "in1".into()),
        ));
        c_wk.set_m(0.60);
        c_wk.set_p(p_des);
        c_wk.set_h(h_wk_in);
        c_wk.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.55), ("water".into(), 0.45)]);

        let mut c_vap = Connection::new(ConnectionBase::new(
            ConnId(1),
            "vapor_out",
            (des_id, "out1".into()),
            (snk_vap, "in1".into()),
        ));
        c_vap.set_p(p_des);
        c_vap.set_h(2_645_000.0);
        c_vap.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.0), ("water".into(), 1.0)]);

        // out2: strong solution — m, p, AND h all FREE (h solved via equilibrium_t_out!)
        let mut c_str = Connection::new(ConnectionBase::new(
            ConnId(2),
            "strong_out",
            (des_id, "out2".into()),
            (snk_str, "in1".into()),
        ));
        c_str.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.60), ("water".into(), 0.40)]);

        nw.add_connection(c_wk);
        let id_vap = nw.add_connection(c_vap);
        let id_str = nw.add_connection(c_str);

        let status = nw.solve("design").unwrap();
        assert_eq!(status, Status::Success);

        let m_vap = nw.connection(id_vap).base().m;
        let m_str = nw.connection(id_str).base().m;
        let h_str = nw.connection(id_str).base().h;
        let q_des = nw.components[des_id.0].comp_var_value(CompVar::Heat);

        let expected_h_str = libr_h2o_h(t_out, 0.60).unwrap();
        assert!((m_vap - 0.05).abs() < 1e-8);
        assert!((m_str - 0.55).abs() < 1e-8);
        assert!((h_str - expected_h_str).abs() < 1e-4);
        assert!(q_des > 0.0, "desorber must absorb heat (q > 0), got {q_des}");
    }
}
