//! The [`FluidBackend`] trait and the property bundle types.
//!
//! The trait mirrors the abstraction described in `ARCHITECTURE.md` §7.1. It
//! is object-safe (`Send + Sync`) so a backend can be stored behind a trait
//! pointer; the CoolProp backend will additionally be behind a feature flag.

use super::properties::MixingRule;
use crate::error::Result;

/// The thermodynamic phase of a state, as reported by the fluid backend.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phase {
    /// Superheated gas / vapor.
    Gas,
    /// Two-phase liquid–vapor mixture.
    TwoPhase,
    /// Compressed liquid.
    Liquid,
    /// Unknown or unclassified.
    Unknown,
}

/// A bundle of derived properties computed from `(p, h, fluid)` in a single
/// backend call, so callers avoid repeated lookups.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PropertyBundle {
    /// Temperature, K.
    pub t: f64,
    /// Specific entropy, J/(kg·K).
    pub s: f64,
    /// Specific volume, m³/kg.
    pub v: f64,
    /// Phase classification.
    pub phase: Phase,
}

/// A backend providing thermodynamic property lookups.
///
/// All SI values are in base units. Implementations must be deterministic and
/// thread-safe.
pub trait FluidBackend: Send + Sync {
    /// Backend name, e.g. `"mock"` or `"coolprop"`.
    fn name(&self) -> &str;

    /// Molar mass of a fluid, g/mol.
    fn molar_mass(&self, fluid: &str) -> f64;

    // ---- limits ---------------------------------------------------------

    /// Minimum valid temperature, K.
    fn t_min(&self, fluid: &str) -> f64;
    /// Maximum valid temperature, K.
    fn t_max(&self, fluid: &str) -> f64;
    /// Minimum valid pressure, Pa.
    fn p_min(&self, fluid: &str) -> f64;
    /// Maximum valid pressure, Pa.
    fn p_max(&self, fluid: &str) -> f64;
    /// Critical pressure, Pa.
    fn p_crit(&self, fluid: &str) -> f64;
    /// Critical temperature, K.
    fn t_crit(&self, fluid: &str) -> f64;

    // ---- single-fluid properties ---------------------------------------

    /// Invert `(p, h)` to temperature, entropy, volume and phase.
    fn t_ph(&self, fluid: &str, p: f64, h: f64) -> Result<PropertyBundle>;
    /// Enthalpy from pressure and temperature.
    fn h_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64>;
    /// Enthalpy from pressure and vapor fraction (quality).
    fn h_pq(&self, fluid: &str, p: f64, q: f64) -> Result<f64>;
    /// Specific heat capacity at constant pressure from `(p, T)`, J/(kg·K).
    ///
    /// Default implementation uses a finite difference of [`FluidBackend::h_pt`];
    /// backends may override with a direct call.
    fn cp_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64> {
        let h1 = self.h_pt(fluid, p, t)?;
        let h2 = self.h_pt(fluid, p, t + 1.0)?;
        Ok(h2 - h1)
    }

    /// Humid-air property lookup via `HAPropsSI` (three input pairs).
    /// Default implementation is unavailable (returns an error); the
    /// CoolProp backend overrides it.
    #[allow(clippy::too_many_arguments)]
    fn ha_props_si(
        &self,
        _output: &str,
        _n1: &str,
        _p1: f64,
        _n2: &str,
        _p2: f64,
        _n3: &str,
        _p3: f64,
    ) -> Result<f64> {
        Err(crate::error::TESPyError::Network(
            "humid-air properties unavailable".into(),
        ))
    }

    /// The chemical formula string of a fluid (e.g. `{C}_{1}{H}_{4}`).
    /// Default implementation returns the fluid name unchanged.
    fn fluid_formula(&self, fluid: &str) -> Result<String> {
        Ok(fluid.to_string())
    }
    /// Enthalpy from pressure and specific volume (`(p, v)` → `h`).
    ///
    /// Inverts the specific-volume relation by bisection over `h`, using
    /// [`FluidBackend::t_ph`] to compute `v(p, h)`. Backends may override with
    /// a direct analytic inversion.
    fn h_from_v_p(&self, fluid: &str, p: f64, v_target: f64) -> Result<f64> {
        // Bisect h over a wide range to find where v(p, h) == v_target.
        let mut lo = -1e9;
        let mut hi = 1e9;
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            let bundle = self.t_ph(fluid, p, mid)?;
            if bundle.v < v_target {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(0.5 * (lo + hi))
    }
    /// Mass density from pressure and enthalpy.
    ///
    /// Default implementation derives it from the specific volume via
    /// [`FluidBackend::t_ph`]. Backends may override with a direct call.
    fn rho_pt(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        let bundle = self.t_ph(fluid, p, h)?;
        if bundle.v == 0.0 {
            return Err(crate::error::TESPyError::Network(
                "zero specific volume".into(),
            ));
        }
        Ok(1.0 / bundle.v)
    }
    /// Entropy from pressure and enthalpy.
    fn s_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64>;
    /// Dynamic viscosity from pressure and enthalpy.
    fn viscosity_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64>;
    /// Phase classification from pressure and enthalpy.
    fn phase_ph(&self, fluid: &str, p: f64, h: f64) -> Result<Phase>;

    // ---- saturation -----------------------------------------------------

    /// Dew temperature at pressure `p`, K.
    fn t_dew(&self, fluid: &str, p: f64) -> Result<f64>;
    /// Bubble temperature at pressure `p`, K.
    fn t_bubble(&self, fluid: &str, p: f64) -> Result<f64>;

    // ---- mixtures -------------------------------------------------------

    /// Mixture enthalpy from composition, pressure and temperature.
    fn h_mix_pt(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        t: f64,
        rule: MixingRule,
    ) -> Result<f64>;
    /// Mixture temperature from composition, pressure and enthalpy.
    fn t_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64>;
    /// Mixture entropy from composition, pressure and enthalpy.
    fn s_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64>;
    /// Mixture specific volume from composition, pressure and enthalpy.
    fn v_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64>;
    /// Mixture phase from composition, pressure and enthalpy.
    fn phase_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<Phase>;
    /// Mixture dew temperature from composition and pressure.
    fn t_dew_mix(&self, fluids: &[&str], x: &[f64], p: f64, rule: MixingRule) -> Result<f64>;
    /// Mixture bubble temperature from composition and pressure.
    fn t_bubble_mix(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        rule: MixingRule,
    ) -> Result<f64>;

    // ---- isentropic expansion/compression -------------------------------

    /// Outlet enthalpy of an isentropic expansion/compression from inlet
    /// `(p_in, h_in)` to outlet pressure `p_out`.
    ///
    /// Returns `h_out_s`: the enthalpy at `p_out` for the same entropy as the
    /// inlet state. Used by the isentropic-efficiency equations of
    /// turbomachinery.
    fn isentropic(
        &self,
        fluid: &str,
        p_in: f64,
        h_in: f64,
        p_out: f64,
        rule: MixingRule,
    ) -> Result<f64>;

    /// Isentropic speed of sound `a = sqrt((dp / drho)_s)` in m/s at `(p, h)`
    /// via finite difference along the isentrope (Šarevski 2016, eq. 3.9).
    fn sound_speed_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        let p_min = self.p_min(fluid);
        let p_max = self.p_max(fluid);
        if !(p.is_finite() && h.is_finite() && p > 0.0) {
            return Err(crate::error::TESPyError::Network(format!(
                "invalid state for sound_speed_ph: p={p}, h={h}"
            )));
        }
        let rule = MixingRule::IDEAL_COND;
        let dp = (1e-3 * p).max(1.0);
        let (p_lo, p_hi) = if p - dp > p_min && p + dp < p_max {
            (p - dp, p + dp)
        } else if p + dp < p_max {
            (p, p + dp)
        } else if p - dp > p_min {
            (p - dp, p)
        } else {
            return Err(crate::error::TESPyError::Network(format!(
                "pressure p={p} Pa too close to backend bounds [{p_min}, {p_max}] for sound_speed_ph"
            )));
        };

        let h_lo = if (p_lo - p).abs() < f64::EPSILON {
            h
        } else {
            self.isentropic(fluid, p, h, p_lo, rule)?
        };
        let h_hi = if (p_hi - p).abs() < f64::EPSILON {
            h
        } else {
            self.isentropic(fluid, p, h, p_hi, rule)?
        };
        let v_lo = self.t_ph(fluid, p_lo, h_lo)?.v;
        let v_hi = self.t_ph(fluid, p_hi, h_hi)?.v;
        if !(v_lo.is_finite() && v_lo > 0.0 && v_hi.is_finite() && v_hi > 0.0) {
            return Err(crate::error::TESPyError::Network(format!(
                "invalid specific volume during sound_speed_ph: v_lo={v_lo}, v_hi={v_hi}"
            )));
        }
        let rho_lo = 1.0 / v_lo;
        let rho_hi = 1.0 / v_hi;
        let dp_eff = p_hi - p_lo;
        let drho = rho_hi - rho_lo;
        if !(dp_eff > 0.0 && drho > 0.0) {
            return Err(crate::error::TESPyError::Network(format!(
                "non-positive compressibility during sound_speed_ph: dp={dp_eff}, drho={drho}"
            )));
        }
        let a = (dp_eff / drho).sqrt();
        if !a.is_finite() {
            return Err(crate::error::TESPyError::Network(
                "non-finite sound speed computed in sound_speed_ph".into(),
            ));
        }
        Ok(a)
    }
}
