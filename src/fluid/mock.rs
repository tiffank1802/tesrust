//! [`MockFluidBackend`] — a deterministic ideal-gas backend.
//!
//! Used for solver, decomposition and equation tests in isolation (DIRECTIVES.md
//! §3). It implements the [`FluidBackend`] trait with a simple ideal-gas model:
//!
//! ```text
//! h(T) = c_p * (T - T_ref)
//! s(T, p) = c_p * ln(T / T_ref) - R * ln(p / p_ref)
//! v(T, p) = R * T / p
//! ```
//!
//! The model is intentionally analytic and deterministic; it does **not**
//! reproduce CoolProp's real-fluid behaviour. It is used to exercise the
//! solver pipeline, not for physical accuracy. Per-fluid constants (molar
//! mass, `c_p`, `R`, limits) are stored in a small table.

use super::backend::{FluidBackend, Phase, PropertyBundle};
use super::properties::MixingRule;
use crate::error::Result;

/// A per-fluid ideal-gas parameter set.
#[derive(Debug, Clone, Copy)]
pub(crate) struct IdealGasData {
    /// Molar mass, g/mol.
    molar_mass: f64,
    /// Specific heat capacity at constant pressure, J/(kg·K).
    cp: f64,
    /// Specific gas constant, J/(kg·K) (= R_universal / molar_mass).
    r: f64,
    /// Reference temperature, K.
    t_ref: f64,
    /// Reference pressure, Pa.
    p_ref: f64,
    /// Reference enthalpy, J/kg (so h(T_ref) = 0).
    h_ref: f64,
    /// Minimum temperature, K.
    t_min: f64,
    /// Maximum temperature, K.
    t_max: f64,
    /// Minimum pressure, Pa.
    p_min: f64,
    /// Maximum pressure, Pa.
    p_max: f64,
    /// Critical temperature, K.
    t_crit: f64,
    /// Critical pressure, Pa.
    p_crit: f64,
}

/// The deterministic ideal-gas backend.
pub struct MockFluidBackend {
    fluids: std::collections::HashMap<String, IdealGasData>,
}

impl MockFluidBackend {
    /// Create a backend with the built-in fluid table (water, air, R134a).
    pub fn new() -> Self {
        let mut fluids = std::collections::HashMap::new();
        fluids.insert(
            "water".into(),
            IdealGasData {
                molar_mass: 18.015,
                cp: 1870.0,
                r: 461.5,
                t_ref: 293.15,
                p_ref: 1e5,
                h_ref: 0.0,
                t_min: 100.0,
                t_max: 2500.0,
                p_min: 1e3,
                p_max: 1e8,
                t_crit: 647.1,
                p_crit: 22.064e6,
            },
        );
        fluids.insert(
            "air".into(),
            IdealGasData {
                molar_mass: 28.97,
                cp: 1005.0,
                r: 287.0,
                t_ref: 293.15,
                p_ref: 1e5,
                h_ref: 0.0,
                t_min: 100.0,
                t_max: 2500.0,
                p_min: 1e3,
                p_max: 1e8,
                t_crit: 132.5,
                p_crit: 3.77e6,
            },
        );
        fluids.insert(
            "R134a".into(),
            IdealGasData {
                molar_mass: 102.03,
                cp: 850.0,
                r: 81.85,
                t_ref: 293.15,
                p_ref: 1e5,
                h_ref: 0.0,
                t_min: 150.0,
                t_max: 450.0,
                p_min: 1e3,
                p_max: 5e7,
                t_crit: 374.21,
                p_crit: 4.06e6,
            },
        );
        // Reaction/combustion fluides used by the Phase-3 component tests.
        // Ideal-gas constants (not CoolProp-accurate, but internally consistent).
        for (name, mm, cp) in [
            ("H2O", 18.015, 1870.0),
            ("H2", 2.016, 14300.0),
            ("O2", 32.000, 920.0),
            ("N2", 28.013, 1040.0),
            ("CO2", 44.010, 846.0),
            ("CH4", 16.043, 2220.0),
        ] {
            fluids.insert(
                name.into(),
                IdealGasData {
                    molar_mass: mm,
                    cp,
                    r: 8314.46261815324 / mm,
                    t_ref: 293.15,
                    p_ref: 1e5,
                    h_ref: 0.0,
                    t_min: 100.0,
                    t_max: 2500.0,
                    p_min: 1e3,
                    p_max: 1e8,
                    t_crit: 373.15,
                    p_crit: 22.064e6,
                },
            );
        }
        MockFluidBackend { fluids }
    }

    /// Register (or replace) a fluid.
    #[allow(dead_code)] // public-ish API for tests; used by register_custom_fluid test
    pub(crate) fn register_fluid(&mut self, name: &str, data: IdealGasData) {
        self.fluids.insert(name.to_string(), data);
    }

    fn data(&self, fluid: &str) -> Result<IdealGasData> {
        self.fluids
            .get(fluid)
            .copied()
            .ok_or_else(|| crate::error::TESPyError::Network(format!("Unknown fluid: {fluid}")))
    }

    /// Enthalpy from temperature: h = h_ref + cp*(T - T_ref).
    fn h_of_t(&self, d: &IdealGasData, t: f64) -> f64 {
        d.h_ref + d.cp * (t - d.t_ref)
    }

    /// Invert h to temperature: T = T_ref + (h - h_ref)/cp.
    fn t_of_h(&self, d: &IdealGasData, h: f64) -> f64 {
        d.t_ref + (h - d.h_ref) / d.cp
    }

    /// Entropy from (T, p): s = cp*ln(T/T_ref) - R*ln(p/p_ref).
    fn s_of_tp(&self, d: &IdealGasData, t: f64, p: f64) -> f64 {
        d.cp * (t / d.t_ref).ln() - d.r * (p / d.p_ref).ln()
    }
}

impl Default for MockFluidBackend {
    fn default() -> Self {
        MockFluidBackend::new()
    }
}

impl FluidBackend for MockFluidBackend {
    fn name(&self) -> &str {
        "mock"
    }

    fn molar_mass(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.molar_mass).unwrap_or(0.0)
    }

    fn t_min(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.t_min).unwrap_or(0.0)
    }
    fn t_max(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.t_max).unwrap_or(0.0)
    }
    fn p_min(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.p_min).unwrap_or(0.0)
    }
    fn p_max(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.p_max).unwrap_or(0.0)
    }
    fn p_crit(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.p_crit).unwrap_or(0.0)
    }
    fn t_crit(&self, fluid: &str) -> f64 {
        self.data(fluid).map(|d| d.t_crit).unwrap_or(0.0)
    }

    fn t_ph(&self, fluid: &str, p: f64, h: f64) -> Result<PropertyBundle> {
        let d = self.data(fluid)?;
        let t = self.t_of_h(&d, h);
        let s = self.s_of_tp(&d, t, p);
        let v = d.r * t / p;
        Ok(PropertyBundle {
            t,
            s,
            v,
            phase: Phase::Gas,
        })
    }

    fn h_pt(&self, fluid: &str, _p: f64, t: f64) -> Result<f64> {
        let d = self.data(fluid)?;
        Ok(self.h_of_t(&d, t))
    }

    fn h_pq(&self, fluid: &str, _p: f64, q: f64) -> Result<f64> {
        // Ideal-gas model has no two-phase region; treat q as a linear blend
        // between a nominal liquid and vapor enthalpy at the same T.
        let d = self.data(fluid)?;
        let t = d.t_ref;
        let h_liq = self.h_of_t(&d, t) - d.cp * 10.0; // 10 K below reference
        let h_vap = self.h_of_t(&d, t) + d.cp * 10.0; // 10 K above reference
        Ok(h_liq + q * (h_vap - h_liq))
    }

    fn s_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        let d = self.data(fluid)?;
        let t = self.t_of_h(&d, h);
        Ok(self.s_of_tp(&d, t, p))
    }

    fn viscosity_ph(&self, fluid: &str, _p: f64, h: f64) -> Result<f64> {
        let d = self.data(fluid)?;
        let t = self.t_of_h(&d, h);
        // Simple Sutherland-like viscosity for the mock.
        Ok(1e-5 * (t / d.t_ref).sqrt())
    }

    fn phase_ph(&self, fluid: &str, _p: f64, _h: f64) -> Result<Phase> {
        let _d = self.data(fluid)?;
        Ok(Phase::Gas)
    }

    fn t_dew(&self, fluid: &str, _p: f64) -> Result<f64> {
        let d = self.data(fluid)?;
        // Ideal-gas has no dew point; return the reference temperature.
        Ok(d.t_ref)
    }

    fn t_bubble(&self, fluid: &str, _p: f64) -> Result<f64> {
        let d = self.data(fluid)?;
        Ok(d.t_ref)
    }

    fn fluid_formula(&self, fluid: &str) -> Result<String> {
        let _ = self.data(fluid)?;
        Ok(fluid.to_string())
    }

    fn h_mix_pt(
        &self,
        fluids: &[&str],
        x: &[f64],
        _p: f64,
        t: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        if fluids.is_empty() || fluids.len() != x.len() {
            return Err(crate::error::TESPyError::Network(
                "MockFluidBackend: invalid mixture composition".into(),
            ));
        }
        // Mass-weighted mixture enthalpy.
        let mut h = 0.0;
        let mut sum = 0.0;
        for (name, xi) in fluids.iter().zip(x.iter()) {
            let d = self.data(name)?;
            h += xi * self.h_of_t(&d, t);
            sum += xi;
        }
        if sum == 0.0 {
            return Ok(0.0);
        }
        Ok(h / sum)
    }

    fn t_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        if fluids.is_empty() || fluids.len() != x.len() {
            return Err(crate::error::TESPyError::Network(
                "MockFluidBackend: invalid mixture composition".into(),
            ));
        }
        // Invert the mass-weighted mixture enthalpy by bisection.
        let mut lo = 1.0;
        let mut hi = 5000.0;
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            let h_mid = self.h_mix_pt(fluids, x, p, mid, _rule)?;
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
        _rule: MixingRule,
    ) -> Result<f64> {
        let t = self.t_mix_ph(fluids, x, p, h, _rule)?;
        let mut s = 0.0;
        for (name, xi) in fluids.iter().zip(x.iter()) {
            let d = self.data(name)?;
            s += xi * self.s_of_tp(&d, t, p);
        }
        Ok(s)
    }

    fn v_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        let t = self.t_mix_ph(fluids, x, p, h, _rule)?;
        let mut v = 0.0;
        for (name, xi) in fluids.iter().zip(x.iter()) {
            let d = self.data(name)?;
            v += xi * (d.r * t / p);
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
        if fluids.is_empty() || fluids.len() != x.len() {
            return Err(crate::error::TESPyError::Network(
                "MockFluidBackend: invalid mixture composition".into(),
            ));
        }
        for name in fluids {
            let _ = self.data(name)?;
        }
        Ok(Phase::Gas)
    }

    fn t_dew_mix(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        if fluids.is_empty() || fluids.len() != x.len() {
            return Err(crate::error::TESPyError::Network(
                "MockFluidBackend: invalid mixture composition".into(),
            ));
        }
        for name in fluids {
            let _ = self.data(name)?;
        }
        self.t_dew(fluids[0], p)
    }

    fn t_bubble_mix(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        if fluids.is_empty() || fluids.len() != x.len() {
            return Err(crate::error::TESPyError::Network(
                "MockFluidBackend: invalid mixture composition".into(),
            ));
        }
        for name in fluids {
            let _ = self.data(name)?;
        }
        self.t_bubble(fluids[0], p)
    }

    fn isentropic(
        &self,
        fluid: &str,
        p_in: f64,
        h_in: f64,
        p_out: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        let d = self.data(fluid)?;
        let t_in = self.t_of_h(&d, h_in);
        // Ideal-gas isentropic relation:
        //   T_out = T_in * (p_out / p_in)^(R / cp)
        let ratio = p_out / p_in;
        let t_out = t_in * ratio.powf(d.r / d.cp);
        Ok(self.h_of_t(&d, t_out))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn enthalpy_inverts_temperature() {
        let b = MockFluidBackend::new();
        let d = b.data("water").unwrap();
        let t = 350.0;
        let h = b.h_of_t(&d, t);
        let t2 = b.t_of_h(&d, h);
        assert!((t2 - t).abs() < 1e-9);
    }

    #[test]
    fn t_ph_returns_consistent_bundle() {
        let b = MockFluidBackend::new();
        let bun = b.t_ph("water", 1e5, 0.0).unwrap();
        // h = 0 -> T = t_ref = 293.15
        assert!((bun.t - 293.15).abs() < 1e-9);
        // v = R*T/p
        let d = b.data("water").unwrap();
        assert!((bun.v - d.r * bun.t / 1e5).abs() < 1e-9);
    }

    #[test]
    fn mixture_enthalpy_mass_weighted() {
        let b = MockFluidBackend::new();
        let fluids = ["water", "air"];
        let x = [0.5, 0.5];
        let h_water = b.h_pt("water", 1e5, 300.0).unwrap();
        let h_air = b.h_pt("air", 1e5, 300.0).unwrap();
        let h_mix = b.h_mix_pt(&fluids, &x, 1e5, 300.0, MixingRule::IDEAL).unwrap();
        assert!((h_mix - 0.5 * (h_water + h_air)).abs() < 1e-9);
    }

    #[test]
    fn backend_name_is_mock() {
        let b = MockFluidBackend::new();
        assert_eq!(b.name(), "mock");
    }

    #[test]
    fn isentropic_compression_raises_temperature() {
        let b = MockFluidBackend::new();
        let d = b.data("water").unwrap();
        let t_in = 293.15;
        let h_in = b.h_of_t(&d, t_in);
        // compress 1 -> 5 bar isentropically
        let h_out_s = b.isentropic("water", 1e5, h_in, 5e5, MixingRule::IDEAL).unwrap();
        // outlet temperature must be above inlet for compression
        let t_out = b.t_of_h(&d, h_out_s);
        assert!(t_out > t_in);
    }

    #[test]
    fn register_custom_fluid() {
        let mut b = MockFluidBackend::new();
        b.register_fluid(
            "custom",
            IdealGasData {
                molar_mass: 28.0,
                cp: 1000.0,
                r: 297.0,
                t_ref: 300.0,
                p_ref: 1e5,
                h_ref: 0.0,
                t_min: 100.0,
                t_max: 2000.0,
                p_min: 1e3,
                p_max: 1e7,
                t_crit: 400.0,
                p_crit: 5e6,
            },
        );
        assert_eq!(b.molar_mass("custom"), 28.0);
        assert_eq!(b.name(), "mock");
    }

    #[test]
    fn unsupported_fluid_returns_err() {
        let b = MockFluidBackend::new();
        let u = "unobtainium";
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
        assert!(b.isentropic(u, 1e5, 1e5, 2e5, MixingRule::IDEAL).is_err());
        assert!(b.fluid_formula(u).is_err());
        assert!(b.h_mix_pt(&[u], &[1.0], 1e5, 300.0, MixingRule::IDEAL).is_err());
        assert!(b.t_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.s_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.v_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.phase_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.t_dew_mix(&[u], &[1.0], 1e5, MixingRule::IDEAL).is_err());
        assert!(b.t_bubble_mix(&[u], &[1.0], 1e5, MixingRule::IDEAL).is_err());
        assert_eq!(b.molar_mass(u), 0.0);
    }
}
