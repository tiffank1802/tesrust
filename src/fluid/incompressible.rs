//! Pure-Rust incompressible liquid fluid backend with tabulated polynomial correlations.
//!
//! Provides built-in correlations for:
//! - `"water"` (liquid water, 273.15–373.15 K)
//! - `"MEG-40%"` (40 wt% aqueous ethylene glycol, 250–380 K)
//! - `"MPG-40%"` (40 wt% aqueous propylene glycol, 252–380 K)
//! - `"TherminolVP1"` (synthetic thermal oil, 285–673 K)
//!
//! Additional custom fluids can be registered at runtime via
//! [`IncompressibleBackend::register_fluid`]. Zero external dependencies.

use std::collections::HashMap;
use std::sync::RwLock;

use super::backend::{FluidBackend, Phase, PropertyBundle};
use super::properties::MixingRule;
use crate::error::{Result, TESPyError};

/// Polynomial correlation definition for an incompressible liquid.
///
/// Property polynomials are evaluated in `dt = T - t_ref`:
/// - `cp(T) = sum_k cp_coeffs[k] * dt^k` (J/(kg·K))
/// - `rho(T) = sum_k rho_coeffs[k] * dt^k` (kg/m³)
/// - `mu(T) = exp(mu_a + mu_b / (T - mu_c))` (Pa·s)
#[derive(Debug, Clone)]
pub struct IncompressibleFluidProps {
    /// Canonical fluid name.
    pub name: String,
    /// Molar mass, g/mol.
    pub molar_mass: f64,
    /// Minimum valid temperature, K.
    pub t_min: f64,
    /// Maximum valid temperature, K.
    pub t_max: f64,
    /// Minimum valid pressure, Pa.
    pub p_min: f64,
    /// Maximum valid pressure, Pa.
    pub p_max: f64,
    /// Reference temperature for polynomials and enthalpy/entropy integration, K.
    pub t_ref: f64,
    /// Specific enthalpy at `t_ref`, J/kg.
    pub h_ref: f64,
    /// Specific entropy at `t_ref`, J/(kg·K).
    pub s_ref: f64,
    /// Specific heat capacity polynomial coefficients in `dt = T - t_ref`.
    pub cp_coeffs: Vec<f64>,
    /// Density polynomial coefficients in `dt = T - t_ref`.
    pub rho_coeffs: Vec<f64>,
    /// Andrade/VFT dynamic viscosity parameter `a` in `exp(a + b / (T - c))`.
    pub mu_a: f64,
    /// Andrade/VFT dynamic viscosity parameter `b` in `exp(a + b / (T - c))`.
    pub mu_b: f64,
    /// Andrade/VFT dynamic viscosity parameter `c` in `exp(a + b / (T - c))`.
    pub mu_c: f64,
}

impl IncompressibleFluidProps {
    /// Evaluates specific heat capacity `cp(T)` in J/(kg·K).
    pub fn cp(&self, t: f64) -> f64 {
        let dt = t - self.t_ref;
        let mut val = 0.0;
        let mut p = 1.0;
        for &c in &self.cp_coeffs {
            val += c * p;
            p *= dt;
        }
        val.max(1.0)
    }

    /// Evaluates specific enthalpy `h(T)` in J/kg (exact integral of `cp(T)`).
    pub fn h(&self, t: f64) -> f64 {
        let dt = t - self.t_ref;
        let mut val = self.h_ref;
        let mut p = dt;
        for (k, &c) in self.cp_coeffs.iter().enumerate() {
            val += c * p / ((k + 1) as f64);
            p *= dt;
        }
        val
    }

    /// Evaluates specific entropy `s(T)` in J/(kg·K) via 16-point Gauss-Legendre
    /// quadrature of `cp(u) / u` from `t_ref` to `T`.
    pub fn s(&self, t: f64) -> f64 {
        if (t - self.t_ref).abs() < 1e-12 {
            return self.s_ref;
        }
        // 8-point Gauss-Legendre nodes and weights on [-1, 1].
        const NODES: [f64; 8] = [
            -0.960_289_856_497_536_3,
            -0.796_666_477_413_626_7,
            -0.525_532_409_916_329,
            -0.183_434_642_495_649_8,
            0.183_434_642_495_649_8,
            0.525_532_409_916_329,
            0.796_666_477_413_626_7,
            0.960_289_856_497_536_3,
        ];
        const WEIGHTS: [f64; 8] = [
            0.101_228_536_290_376_26,
            0.222_381_034_453_374_48,
            0.313_706_645_877_887_3,
            0.362_683_783_378_362,
            0.362_683_783_378_362,
            0.313_706_645_877_887_3,
            0.222_381_034_453_374_48,
            0.101_228_536_290_376_26,
        ];
        let half = 0.5 * (t - self.t_ref);
        let mid = 0.5 * (t + self.t_ref);
        let mut integral = 0.0;
        for (&xi, &wi) in NODES.iter().zip(WEIGHTS.iter()) {
            let u = (mid + half * xi).max(1.0);
            integral += wi * self.cp(u) / u;
        }
        self.s_ref + half * integral
    }

    /// Evaluates mass density `rho(T)` in kg/m³.
    pub fn rho(&self, t: f64) -> f64 {
        let dt = t - self.t_ref;
        let mut val = 0.0;
        let mut p = 1.0;
        for &r in &self.rho_coeffs {
            val += r * p;
            p *= dt;
        }
        val.max(1.0)
    }

    /// Evaluates dynamic viscosity `mu(T)` in Pa·s.
    pub fn viscosity(&self, t: f64) -> f64 {
        let denom = (t - self.mu_c).max(1.0);
        (self.mu_a + self.mu_b / denom).exp()
    }

    /// Inverts `h(T) = h_target` using Newton-Raphson with a bisection safeguard.
    pub fn t_from_h(&self, h_target: f64) -> Result<f64> {
        if !h_target.is_finite() {
            return Err(TESPyError::Network(format!(
                "IncompressibleBackend: non-finite enthalpy {h_target} for '{}'",
                self.name
            )));
        }
        let mut lo = self.t_min - 50.0;
        let mut hi = self.t_max + 50.0;
        let h_lo = self.h(lo);
        let h_hi = self.h(hi);
        if h_target < h_lo || h_target > h_hi {
            return Err(TESPyError::Network(format!(
                "IncompressibleBackend: enthalpy {h_target:.1} J/kg out of range [{h_lo:.1}, {h_hi:.1}] for '{}'",
                self.name
            )));
        }
        let mut t = lo + ((h_target - h_lo) / (h_hi - h_lo).max(1.0)) * (hi - lo);
        for _ in 0..60 {
            let err = self.h(t) - h_target;
            if err.abs() < 1e-8 * h_target.abs().max(1.0) || (hi - lo) < 1e-10 {
                return Ok(t);
            }
            if err < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let cp = self.cp(t);
            let t_next = t - err / cp;
            t = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
        }
        Ok(0.5 * (lo + hi))
    }
}

/// Thread-safe backend for incompressible liquids with built-in and custom fluids.
pub struct IncompressibleBackend {
    fluids: RwLock<HashMap<String, IncompressibleFluidProps>>,
}

impl Default for IncompressibleBackend {
    fn default() -> Self {
        Self::new()
    }
}

impl IncompressibleBackend {
    /// Creates a new `IncompressibleBackend` preloaded with `"water"`,
    /// `"MEG-40%"`, `"MPG-40%"`, and `"TherminolVP1"`.
    pub fn new() -> Self {
        let backend = Self {
            fluids: RwLock::new(HashMap::new()),
        };
        backend.register_fluid(IncompressibleFluidProps {
            name: "water".into(),
            molar_mass: 18.015268,
            t_min: 273.15,
            t_max: 373.15,
            p_min: 1.0e4,
            p_max: 1.0e7,
            t_ref: 273.15,
            h_ref: 0.0,
            s_ref: 0.0,
            cp_coeffs: vec![4217.4, -2.53, 0.0446, -2.1e-4],
            rho_coeffs: vec![999.84, 0.067, -0.0085, 5.2e-5],
            mu_a: -10.631,
            mu_b: 570.58,
            mu_c: 140.0,
        });
        // 40 wt% aqueous ethylene glycol (MEG-40%).
        backend.register_fluid(IncompressibleFluidProps {
            name: "MEG-40%".into(),
            molar_mass: 26.8,
            t_min: 250.0,
            t_max: 380.0,
            p_min: 1.0e4,
            p_max: 2.0e6,
            t_ref: 273.15,
            h_ref: 0.0,
            s_ref: 0.0,
            cp_coeffs: vec![3450.0, 3.3],
            rho_coeffs: vec![1062.0, -0.45],
            mu_a: -10.8,
            mu_b: 790.0,
            mu_c: 130.0,
        });
        // 40 wt% aqueous propylene glycol (MPG-40%).
        backend.register_fluid(IncompressibleFluidProps {
            name: "MPG-40%".into(),
            molar_mass: 28.4,
            t_min: 252.0,
            t_max: 380.0,
            p_min: 1.0e4,
            p_max: 2.0e6,
            t_ref: 273.15,
            h_ref: 0.0,
            s_ref: 0.0,
            cp_coeffs: vec![3650.0, 3.5],
            rho_coeffs: vec![1045.0, -0.52],
            mu_a: -11.2,
            mu_b: 920.0,
            mu_c: 125.0,
        });
        // Therminol VP-1 synthetic heat-transfer oil (biphenyl / diphenyl oxide eutectic).
        backend.register_fluid(IncompressibleFluidProps {
            name: "TherminolVP1".into(),
            molar_mass: 166.0,
            t_min: 285.15,
            t_max: 673.15,
            p_min: 1.0e4,
            p_max: 3.0e6,
            t_ref: 293.15,
            h_ref: 0.0,
            s_ref: 0.0,
            cp_coeffs: vec![1548.0, 2.75, 0.0005],
            rho_coeffs: vec![1064.0, -0.80, -0.0006],
            mu_a: -9.95,
            mu_b: 650.0,
            mu_c: 150.0,
        });
        backend
    }

    /// Registers or replaces an incompressible fluid definition.
    pub fn register_fluid(&self, props: IncompressibleFluidProps) {
        let key = props.name.to_ascii_lowercase();
        let mut map = self.fluids.write().unwrap_or_else(|e| e.into_inner());
        map.insert(key, props);
    }

    fn get(&self, fluid: &str) -> Result<IncompressibleFluidProps> {
        let key = fluid.to_ascii_lowercase();
        let map = self.fluids.read().unwrap_or_else(|e| e.into_inner());
        map.get(&key).cloned().ok_or_else(|| {
            TESPyError::Network(format!(
                "IncompressibleBackend: unknown fluid '{fluid}'"
            ))
        })
    }
}

impl FluidBackend for IncompressibleBackend {
    fn name(&self) -> &str {
        "incompressible"
    }

    fn molar_mass(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|p| p.molar_mass).unwrap_or(0.0)
    }

    fn t_min(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|p| p.t_min).unwrap_or(0.0)
    }

    fn t_max(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|p| p.t_max).unwrap_or(0.0)
    }

    fn p_min(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|p| p.p_min).unwrap_or(0.0)
    }

    fn p_max(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|p| p.p_max).unwrap_or(0.0)
    }

    fn p_crit(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|_| 1.0e8).unwrap_or(0.0)
    }

    fn t_crit(&self, fluid: &str) -> f64 {
        self.get(fluid).map(|_| 1000.0).unwrap_or(0.0)
    }

    fn fluid_formula(&self, fluid: &str) -> Result<String> {
        let props = self.get(fluid)?;
        Ok(props.name)
    }

    fn t_ph(&self, fluid: &str, _p: f64, h: f64) -> Result<PropertyBundle> {
        let props = self.get(fluid)?;
        let t = props.t_from_h(h)?;
        let s = props.s(t);
        let rho = props.rho(t);
        Ok(PropertyBundle {
            t,
            s,
            v: 1.0 / rho,
            phase: Phase::Liquid,
        })
    }

    fn h_pt(&self, fluid: &str, _p: f64, t: f64) -> Result<f64> {
        let props = self.get(fluid)?;
        Ok(props.h(t))
    }

    fn cp_pt(&self, fluid: &str, _p: f64, t: f64) -> Result<f64> {
        let props = self.get(fluid)?;
        Ok(props.cp(t))
    }

    fn rho_pt(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        let props = self.get(fluid)?;
        let t = props.t_from_h(h)?;
        let _ = p;
        Ok(props.rho(t))
    }

    fn h_pq(&self, fluid: &str, _p: f64, _q: f64) -> Result<f64> {
        Err(TESPyError::Network(format!(
            "IncompressibleBackend: vapor quality is undefined for liquid '{fluid}'"
        )))
    }

    fn s_ph(&self, fluid: &str, _p: f64, h: f64) -> Result<f64> {
        let props = self.get(fluid)?;
        let t = props.t_from_h(h)?;
        Ok(props.s(t))
    }

    fn viscosity_ph(&self, fluid: &str, _p: f64, h: f64) -> Result<f64> {
        let props = self.get(fluid)?;
        let t = props.t_from_h(h)?;
        Ok(props.viscosity(t))
    }

    fn phase_ph(&self, fluid: &str, _p: f64, _h: f64) -> Result<Phase> {
        let _ = self.get(fluid)?;
        Ok(Phase::Liquid)
    }

    fn t_dew(&self, fluid: &str, _p: f64) -> Result<f64> {
        Err(TESPyError::Network(format!(
            "IncompressibleBackend: dew temperature undefined for liquid '{fluid}'"
        )))
    }

    fn t_bubble(&self, fluid: &str, _p: f64) -> Result<f64> {
        Err(TESPyError::Network(format!(
            "IncompressibleBackend: bubble temperature undefined for liquid '{fluid}'"
        )))
    }

    fn h_mix_pt(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        t: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        if fluids.len() != x.len() || fluids.is_empty() {
            return Err(TESPyError::Network(
                "IncompressibleBackend: invalid mixture composition".into(),
            ));
        }
        let mut h = 0.0;
        for (f, &xi) in fluids.iter().zip(x.iter()) {
            h += xi * self.h_pt(f, p, t)?;
        }
        Ok(h)
    }

    fn t_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64> {
        if fluids.len() != x.len() || fluids.is_empty() {
            return Err(TESPyError::Network(
                "IncompressibleBackend: invalid mixture composition".into(),
            ));
        }
        if fluids.len() == 1 {
            return Ok(self.t_ph(fluids[0], p, h)?.t);
        }
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for f in fluids {
            let props = self.get(f)?;
            lo = lo.min(props.t_min - 50.0);
            hi = hi.max(props.t_max + 50.0);
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let h_mid = self.h_mix_pt(fluids, x, p, mid, rule)?;
            if (h_mid - h).abs() < 1e-6 * h.abs().max(1.0) || (hi - lo) < 1e-10 {
                return Ok(mid);
            }
            if h_mid < h {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(0.5 * (lo + hi))
    }

    fn s_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64> {
        let t = self.t_mix_ph(fluids, x, p, h, rule)?;
        let mut s = 0.0;
        for (f, &xi) in fluids.iter().zip(x.iter()) {
            let props = self.get(f)?;
            s += xi * props.s(t);
        }
        Ok(s)
    }

    fn v_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64> {
        let t = self.t_mix_ph(fluids, x, p, h, rule)?;
        let mut v = 0.0;
        for (f, &xi) in fluids.iter().zip(x.iter()) {
            let props = self.get(f)?;
            v += xi / props.rho(t);
        }
        Ok(v)
    }

    fn phase_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        _p: f64,
        _h: f64,
        _rule: MixingRule,
    ) -> Result<Phase> {
        if fluids.len() != x.len() || fluids.is_empty() {
            return Err(TESPyError::Network(
                "IncompressibleBackend: invalid mixture composition".into(),
            ));
        }
        for f in fluids {
            let _ = self.get(f)?;
        }
        Ok(Phase::Liquid)
    }

    fn t_dew_mix(&self, fluids: &[&str], _x: &[f64], p: f64, _rule: MixingRule) -> Result<f64> {
        self.t_dew(fluids.first().copied().unwrap_or(""), p)
    }

    fn t_bubble_mix(&self, fluids: &[&str], _x: &[f64], p: f64, _rule: MixingRule) -> Result<f64> {
        self.t_bubble(fluids.first().copied().unwrap_or(""), p)
    }

    fn isentropic(
        &self,
        fluid: &str,
        p_in: f64,
        h_in: f64,
        p_out: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        let rho = self.rho_pt(fluid, p_in, h_in)?;
        // For an incompressible liquid: ds = 0 => dh = v * dp = (p_out - p_in) / rho.
        Ok(h_in + (p_out - p_in) / rho)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builtin_fluids_h_pt_and_t_ph_roundtrip() {
        let b = IncompressibleBackend::new();
        for (name, t) in [
            ("water", 320.0),
            ("MEG-40%", 280.0),
            ("MPG-40%", 295.0),
            ("TherminolVP1", 500.0),
        ] {
            let h = b.h_pt(name, 2.0e5, t).unwrap();
            let st = b.t_ph(name, 2.0e5, h).unwrap();
            assert!((st.t - t).abs() < 1e-6, "{name}: got {}, expected {t}", st.t);
            assert_eq!(st.phase, Phase::Liquid);
            assert!(st.v > 0.0);
        }
    }

    #[test]
    fn rho_and_viscosity_sane() {
        let b = IncompressibleBackend::new();
        let h_w = b.h_pt("water", 1.0e5, 293.15).unwrap();
        let rho_w = b.rho_pt("water", 1.0e5, h_w).unwrap();
        assert!((rho_w - 998.0).abs() < 2.0, "rho_w = {rho_w}");

        let mu_w = b.viscosity_ph("water", 1.0e5, h_w).unwrap();
        assert!(mu_w > 5e-4 && mu_w < 2e-3, "mu_w = {mu_w}");

        let h_oil = b.h_pt("TherminolVP1", 1.0e5, 293.15).unwrap();
        let rho_oil = b.rho_pt("TherminolVP1", 1.0e5, h_oil).unwrap();
        assert!((rho_oil - 1064.0).abs() < 1.0, "rho_oil = {rho_oil}");
    }

    #[test]
    fn register_custom_fluid() {
        let b = IncompressibleBackend::new();
        b.register_fluid(IncompressibleFluidProps {
            name: "Brine-X".into(),
            molar_mass: 22.0,
            t_min: 250.0,
            t_max: 390.0,
            p_min: 1.0e4,
            p_max: 5.0e6,
            t_ref: 273.15,
            h_ref: 0.0,
            s_ref: 0.0,
            cp_coeffs: vec![3900.0],
            rho_coeffs: vec![1120.0],
            mu_a: -10.5,
            mu_b: 650.0,
            mu_c: 135.0,
        });
        let h = b.h_pt("brine-x", 1.0e5, 303.15).unwrap();
        assert!((h - 3900.0 * 30.0).abs() < 1e-6);
        let rho = b.rho_pt("Brine-X", 1.0e5, h).unwrap();
        assert!((rho - 1120.0).abs() < 1e-6);
    }

    #[test]
    fn incompressible_isentropic_pump_work() {
        let b = IncompressibleBackend::new();
        let h_in = b.h_pt("water", 1.0e5, 293.15).unwrap();
        let h_out = b
            .isentropic("water", 1.0e5, h_in, 1.1e6, MixingRule::IDEAL_COND)
            .unwrap();
        let dh = h_out - h_in;
        assert!((dh - 1002.0).abs() < 5.0, "dh = {dh}");
    }

    #[test]
    fn unsupported_fluid_returns_err() {
        let b = IncompressibleBackend::new();
        for u in ["R134a", "air", "unobtainium"] {
            assert!(b.h_pt(u, 1e5, 300.0).is_err());
            assert!(b.t_ph(u, 1e5, 1e5).is_err());
            assert!(b.s_ph(u, 1e5, 1e5).is_err());
            assert!(b.h_pq(u, 1e5, 0.5).is_err());
            assert!(b.cp_pt(u, 1e5, 300.0).is_err());
            assert!(b.rho_pt(u, 1e5, 1e5).is_err());
            assert!(b.viscosity_ph(u, 1e5, 1e5).is_err());
            assert!(b.phase_ph(u, 1e5, 1e5).is_err());
            assert!(b.t_dew(u, 1e5).is_err());
            assert!(b.t_bubble(u, 1e5).is_err());
            assert!(b.isentropic(u, 1e5, 1e5, 2e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.fluid_formula(u).is_err());
            assert!(b.h_mix_pt(&[u], &[1.0], 1e5, 300.0, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.t_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.s_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.v_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.phase_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.t_dew_mix(&[u], &[1.0], 1e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert!(b.t_bubble_mix(&[u], &[1.0], 1e5, MixingRule::INCOMPRESSIBLE).is_err());
            assert_eq!(b.molar_mass(u), 0.0);
        }
    }
}
