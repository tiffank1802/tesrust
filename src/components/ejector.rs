//! Ejector component with selectable thermodynamic models:
//!
//! 1. [`EjectorModelKind::HemConstantPressure`] — 1D Homogeneous Equilibrium
//!    Model (constant-pressure mixing, equations E1–E12).
//! 2. [`EjectorModelKind::Elbel0D`] — 0D empirical efficiency correlation
//!    (Elbel & Hrnjak 2008) in product form:
//!    `eta * (h_m - h(p_d, s_m)) - w * (h(p_d, s_s) - h_s) = 0`.
//! 3. [`EjectorModelKind::KeenanHuang1D`] — 1D gas-dynamic constant-pressure
//!    mixing model with normal shock and diffuser recovery (Keenan 1950 /
//!    Huang et al. 1999).
//!
//! Ports:
//! - `in1`: primary (motive) inlet
//! - `in2`: secondary (suction) inlet
//! - `out1`: mixed discharge outlet

use super::base::{CompId, Component, ComponentBase, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::error::{Result, TESPyError};
use crate::fluid::{FluidBackend, MixingRule, Phase};
use crate::units::Quantity;

/// Operating regime of an ejector in geometry-based predictive mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EjectorRegime {
    /// Double-choking regime: both primary and secondary flows are choked;
    /// `w = w_crit` is insensitive to back pressure (`p_back <= p_crit`).
    Critical,
    /// Single-choking regime: only primary flow is choked; `w` decreases as
    /// back pressure rises (`p_crit < p_back <= p_breakdown`).
    Subcritical,
    /// Back pressure exceeds the maximum zero-entrainment discharge pressure
    /// (`p_back > p_breakdown`); flow breaks down (`w = 0`).
    Breakdown,
}

/// Optional geometric specification for predictive ejector calculations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EjectorGeometry {
    /// Motive nozzle throat cross-sectional area, m² (`> 0`).
    pub a_throat: f64,
    /// Mixing-chamber cross-sectional area, m² (`> a_throat`).
    pub a_mix: f64,
    /// Optional motive nozzle exit cross-sectional area, m².
    pub a_nozzle_exit: Option<f64>,
    /// Optional mixing-chamber length-to-diameter ratio (`L_mix / D_mix`).
    pub mix_length_diameter_ratio: Option<f64>,
    /// Optional nozzle exit position relative to mixing-chamber entrance.
    pub nozzle_exit_position: Option<f64>,
    /// Optional diffuser half/full divergence angle, degrees.
    pub diffuser_angle_deg: Option<f64>,
}

impl EjectorGeometry {
    /// Create a minimal geometry from throat and mixing-chamber areas (m²).
    pub fn new(a_throat: f64, a_mix: f64) -> Self {
        Self {
            a_throat,
            a_mix,
            a_nozzle_exit: None,
            mix_length_diameter_ratio: None,
            nozzle_exit_position: None,
            diffuser_angle_deg: None,
        }
    }

    /// Validate that required and optional geometric dimensions are physical.
    pub fn validate(&self) -> Result<()> {
        if !(self.a_throat.is_finite() && self.a_throat > 0.0) {
            return Err(TESPyError::Component(format!(
                "EjectorGeometry error: a_throat must be finite and > 0 (got {})",
                self.a_throat
            )));
        }
        if !(self.a_mix.is_finite() && self.a_mix > self.a_throat) {
            return Err(TESPyError::Component(format!(
                "EjectorGeometry error: a_mix must be finite and > a_throat (got a_mix={}, a_throat={})",
                self.a_mix, self.a_throat
            )));
        }
        if let Some(a_exit) = self.a_nozzle_exit {
            if !(a_exit.is_finite() && a_exit >= self.a_throat) {
                return Err(TESPyError::Component(format!(
                    "EjectorGeometry error: a_nozzle_exit must be finite and >= a_throat (got {a_exit})"
                )));
            }
        }
        Ok(())
    }
}

/// Mixing-chamber secondary-stream velocity and static pressure configuration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MixingConfig {
    /// Secondary nozzle velocity coefficient `psi_sec` in `(0, 1]`.
    /// Literature range per Šarevski (2016) ch. 3: `0.92–0.98`;
    /// default `0.95` (# TODO: verify source for R718 datacenter envelope).
    pub psi_sec: f64,
    /// Mixing-chamber static pressure ratio `p_mix / p_s` in `(0, 1]`.
    /// Default `1.0` keeps `p_mix = p_s` and `u_s = 0` for backwards compatibility.
    /// Setting `< 1.0` accelerates the secondary stream into the mixing chamber.
    pub mixing_pressure_ratio: f64,
}

impl Default for MixingConfig {
    fn default() -> Self {
        Self {
            // Šarevski (2016) ch. 3 range: 0.92–0.98 (# TODO: verify source for R718 envelope).
            psi_sec: 0.95,
            mixing_pressure_ratio: 1.0,
        }
    }
}

impl MixingConfig {
    /// Create a mixing configuration from `psi_sec` and `p_mix / p_s`.
    pub fn new(psi_sec: f64, mixing_pressure_ratio: f64) -> Self {
        Self {
            psi_sec,
            mixing_pressure_ratio,
        }
    }

    /// Validate that coefficients are finite and within `(0, 1]`.
    pub fn validate(&self) -> Result<()> {
        if !(self.psi_sec.is_finite() && self.psi_sec > 0.0 && self.psi_sec <= 1.0) {
            return Err(TESPyError::Component(format!(
                "MixingConfig error: psi_sec must be finite and in (0, 1] (got {})",
                self.psi_sec
            )));
        }
        if !(self.mixing_pressure_ratio.is_finite()
            && self.mixing_pressure_ratio > 0.0
            && self.mixing_pressure_ratio <= 1.0)
        {
            return Err(TESPyError::Component(format!(
                "MixingConfig error: mixing_pressure_ratio must be finite and in (0, 1] (got {})",
                self.mixing_pressure_ratio
            )));
        }
        Ok(())
    }
}

/// Computed 1D/0D operating point of an ejector.
#[derive(Debug, Clone)]
pub struct EjectorPoint {
    /// Entrainment ratio `w = m_suction / m_motive`.
    pub w: f64,
    /// Predicted discharge pressure (Pa).
    pub p_out: f64,
    /// Discharge specific enthalpy (J/kg).
    pub h_out: f64,
    /// Motive nozzle exit velocity (m/s), if applicable.
    pub u_motive: Option<f64>,
    /// Secondary stream velocity at the mixing plane (m/s), if applicable.
    pub u_suction: Option<f64>,
    /// Mixing-chamber static pressure (Pa), if applicable.
    pub p_mix: Option<f64>,
    /// Mixed stream velocity before diffuser (m/s), if applicable.
    pub u_mix: Option<f64>,
    /// Second-law check: `(1 + w) * s_out >= s_m + w * s_s`.
    pub second_law_ok: bool,
    /// Predicted operating regime when evaluated with geometry.
    pub regime: Option<EjectorRegime>,
    /// Critical back pressure (Pa) separating critical and subcritical regimes.
    pub p_crit: Option<f64>,
    /// Choked motive mass flow rate (kg/s) when evaluated with geometry.
    pub m_motive: Option<f64>,
    /// Predicted suction mass flow rate (kg/s) when evaluated with geometry.
    pub m_suction: Option<f64>,
    /// Mixing-chamber to nozzle-throat area ratio (`A_mix / A_t`).
    pub a_ratio_mix_throat: Option<f64>,
    /// Nozzle-exit to nozzle-throat area ratio (`A_1 / A_t`), if `a_nozzle_exit` is given.
    pub a_ratio_nozzle_exit_throat: Option<f64>,
    /// Specific entropy generation `(1 + w) * s_out - (s_m + w * s_s)` in J/(kg_motive·K).
    pub s_gen_per_kg_motive: Option<f64>,
    /// Static pressure lift `p_out - p_s` (Pa).
    pub pressure_lift: f64,
    /// Equivalent Elbel efficiency `w * (h(p_out, s_s) - h_s) / (h_m - h(p_out, s_m))`.
    pub eta_elbel: Option<f64>,
    /// Mach number at motive nozzle exit (`u_m / a_1`).
    pub mach_nozzle_exit: Option<f64>,
    /// Mach number at mixing plane (`u_mix / a_mix`).
    pub mach_mix: Option<f64>,
    /// Mach number at subsonic diffuser inlet.
    pub mach_diffuser_inlet: Option<f64>,
    /// Vapor quality at motive nozzle exit (if two-phase).
    pub x_nozzle_exit: Option<f64>,
    /// Density at motive nozzle exit (kg/m³).
    pub rho_nozzle_exit: Option<f64>,
    /// Vapor quality at mixing plane (if two-phase).
    pub x_mix: Option<f64>,
    /// Density at mixing plane (kg/m³).
    pub rho_mix: Option<f64>,
    /// Non-fatal modeling warning (e.g., HEM equilibrium assumption).
    pub warning: Option<String>,
}

/// Selectable ejector thermodynamic model.
#[derive(Debug, Clone)]
pub enum EjectorModelKind {
    /// Equilibrium-property 1D model with constant-pressure mixing (E1–E12).
    /// Assumes homogeneous equilibrium (HEM); non-equilibrium / delayed
    /// condensation is not modeled.
    HemConstantPressure {
        eta_nozzle: f64,
        eta_mix: f64,
        eta_diffuser: f64,
    },
    /// 0D Elbel & Hrnjak (2008) efficiency correlation.
    Elbel0D {
        eta: f64,
    },
    /// 1D Keenan (1950) / Huang (1999) constant-pressure mixing + normal shock
    /// using real-fluid sound speed, pseudo-isentropic exponent
    /// `kappa = a^2 / (p * v)` (Šarevski 2016, eq. 3.21), and Šarevski diffuser
    /// enthalpy-recovery efficiency `eta_diffuser`.
    KeenanHuang1D {
        eta_nozzle: f64,
        phi_mix: f64,
        eta_diffuser: f64,
        /// Legacy field kept for API/IO compatibility; `kappa = a^2 / (p * v)` is
        /// now derived from real-fluid properties at the static mixed state.
        gamma: f64,
    },
}

impl EjectorModelKind {
    /// Stable model identifier.
    pub fn id(&self) -> &'static str {
        match self {
            Self::HemConstantPressure { .. } => "hem_constant_pressure",
            Self::Elbel0D { .. } => "elbel_0d",
            Self::KeenanHuang1D { .. } => "keenan_huang_1d",
        }
    }

    /// Validate model parameters (efficiencies in `(0, 1]`, finite; `gamma > 1`).
    pub fn validate(&self) -> Result<()> {
        let check_eff = |name: &str, v: f64| -> Result<()> {
            if !(v.is_finite() && v > 0.0 && v <= 1.0) {
                return Err(TESPyError::Component(format!(
                    "ejector parameter error: {name} must be finite and in (0, 1] (got {v})"
                )));
            }
            Ok(())
        };
        match *self {
            Self::HemConstantPressure {
                eta_nozzle,
                eta_mix,
                eta_diffuser,
            } => {
                check_eff("eta_nozzle", eta_nozzle)?;
                check_eff("eta_mix", eta_mix)?;
                check_eff("eta_diffuser", eta_diffuser)?;
            }
            Self::Elbel0D { eta } => {
                check_eff("eta", eta)?;
            }
            Self::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma,
            } => {
                check_eff("eta_nozzle", eta_nozzle)?;
                check_eff("phi_mix", phi_mix)?;
                check_eff("eta_diffuser", eta_diffuser)?;
                if !(gamma.is_finite() && gamma > 1.0) {
                    return Err(TESPyError::Component(format!(
                        "ejector parameter error: gamma must be finite and > 1.0 (got {gamma})"
                    )));
                }
            }
        }
        Ok(())
    }

    /// Evaluate the ejector model residual for `(p_m, h_m)`, `(p_s, h_s)`,
    /// `(p_out, h_out)` and entrainment ratio `w = m_s / m_m`.
    #[allow(clippy::too_many_arguments)]
    pub fn eval_pressure_residual(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        p_out: f64,
        w: f64,
    ) -> Result<f64> {
        self.eval_pressure_residual_with_mixing(
            backend,
            fluid,
            p_m,
            h_m,
            p_s,
            h_s,
            p_out,
            w,
            MixingConfig::default(),
        )
    }

    /// Evaluate the ejector model residual with an explicit [`MixingConfig`].
    #[allow(clippy::too_many_arguments)]
    pub fn eval_pressure_residual_with_mixing(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        p_out: f64,
        w: f64,
        mixing: MixingConfig,
    ) -> Result<f64> {
        self.validate()?;
        mixing.validate()?;
        if !(p_m.is_finite()
            && h_m.is_finite()
            && p_s.is_finite()
            && h_s.is_finite()
            && p_out.is_finite()
            && w.is_finite()
            && p_m > p_s
            && p_s > 0.0
            && p_out > 0.0
            && w >= 0.0)
        {
            return Err(TESPyError::Component(format!(
                "ejector domain error: require finite inputs, p_m > p_s > 0, p_out > 0, w >= 0 (got p_m={p_m}, p_s={p_s}, p_out={p_out}, w={w})"
            )));
        }
        match *self {
            Self::Elbel0D { eta } => {
                // Normalized product form:
                // (eta * (h_m - h(p_d, s_m)) - w * (h(p_d, s_s) - h_s)) / max(|h_m - h_s|, 1e3)
                let rule = MixingRule::IDEAL_COND;
                let h_m_pd = backend.isentropic(fluid, p_m, h_m, p_out, rule)?;
                let h_s_pd = backend.isentropic(fluid, p_s, h_s, p_out, rule)?;
                let scale = (h_m - h_s).abs().max(1e3);
                Ok((eta * (h_m - h_m_pd) - w * (h_s_pd - h_s)) / scale)
            }
            Self::HemConstantPressure { .. } | Self::KeenanHuang1D { .. } => {
                let pt =
                    self.evaluate_point_with_mixing(backend, fluid, p_m, h_m, p_s, h_s, w, mixing)?;
                Ok((p_out / pt.p_out).ln())
            }
        }
    }

    /// Compute the operating point (`p_out`, `h_out`, internal velocities,
    /// second-law check) for a given entrainment ratio `w` using default mixing
    /// (`p_mix = p_s`, `u_s = 0`).
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_point(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        w: f64,
    ) -> Result<EjectorPoint> {
        self.evaluate_point_with_mixing(
            backend,
            fluid,
            p_m,
            h_m,
            p_s,
            h_s,
            w,
            MixingConfig::default(),
        )
    }

    /// Compute the operating point with an explicit [`MixingConfig`] allowing
    /// `p_mix < p_s` and secondary-stream acceleration `u_s > 0`.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_point_with_mixing(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        w: f64,
        mixing: MixingConfig,
    ) -> Result<EjectorPoint> {
        self.validate()?;
        mixing.validate()?;
        if !(p_m.is_finite()
            && h_m.is_finite()
            && p_s.is_finite()
            && h_s.is_finite()
            && w.is_finite()
            && p_m > p_s
            && p_s > 0.0
            && w >= 0.0)
        {
            return Err(TESPyError::Component(format!(
                "ejector domain error: require finite inputs, p_m > p_s > 0 and w >= 0 (got p_m={p_m}, p_s={p_s}, w={w})"
            )));
        }
        let rule = MixingRule::IDEAL_COND;
        let h_out = (h_m + w * h_s) / (1.0 + w);
        let p_mix = p_s * mixing.mixing_pressure_ratio;

        match *self {
            Self::HemConstantPressure {
                eta_nozzle,
                eta_mix,
                eta_diffuser,
            } => {
                // (E1)-(E3): motive nozzle expansion to p_mix
                let h_1s = backend.isentropic(fluid, p_m, h_m, p_mix, rule)?;
                let dh_noz = (h_m - h_1s).max(0.0);
                let h_1 = h_m - eta_nozzle * dh_noz;
                // (E4): motive exit velocity
                let u_m = (2.0 * (h_m - h_1).max(0.0)).sqrt();
                // Secondary nozzle expansion to p_mix (u_s = 0 when p_mix == p_s)
                let u_s = if p_mix < p_s {
                    let h_2s = backend.isentropic(fluid, p_s, h_s, p_mix, rule)?;
                    mixing.psi_sec * (2.0 * (h_s - h_2s).max(0.0)).sqrt()
                } else {
                    0.0
                };
                // (E6): constant-pressure mixing momentum balance including u_s
                let u_mix = eta_mix * (u_m + w * u_s) / (1.0 + w);
                // (E7)-(E8): mixed static enthalpy
                let h_mix = h_out - 0.5 * u_mix * u_mix;
                // (E9): mixed entropy at p_mix
                let s_mix = backend.s_ph(fluid, p_mix, h_mix)?;
                // (E10): diffuser isentropic target enthalpy
                let h_out_s = h_mix + eta_diffuser * (h_out - h_mix);

                // (E11): root-find p_out in [p_mix, p_m] such that s(p_out, h_out_s) == s_mix
                // s(p, h) decreases with p at fixed h.
                let s_lo = backend.s_ph(fluid, p_mix, h_out_s)?;
                let s_hi = backend.s_ph(fluid, p_m, h_out_s)?;
                if s_lo < s_mix || s_hi > s_mix {
                    return Err(TESPyError::Component(format!(
                        "HemConstantPressure diffuser bracket invalid: s_mix={s_mix:.3}, s(p_mix, h_out_s)={s_lo:.3}, s(p_m, h_out_s)={s_hi:.3}"
                    )));
                }
                let mut lo = p_mix.ln();
                let mut hi = p_m.ln();
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let p_mid = mid.exp();
                    let s_mid = backend.s_ph(fluid, p_mid, h_out_s)?;
                    if s_mid > s_mix {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if (hi - lo).abs() < 1e-12 {
                        break;
                    }
                }
                let p_out = (0.5 * (lo + hi)).exp();
                let (second_law_ok, s_gen_per_kg_motive, eta_elbel) =
                    compute_diagnostics(backend, fluid, p_m, h_m, p_s, h_s, p_out, h_out, w);
                let (rho_nozzle_exit, x_nozzle_exit) =
                    state_rho_and_quality(backend, fluid, p_mix, h_1);
                let (rho_mix, x_mix) = state_rho_and_quality(backend, fluid, p_mix, h_mix);
                let mach_nozzle_exit = backend
                    .sound_speed_ph(fluid, p_mix, h_1)
                    .ok()
                    .map(|a| u_m / a);
                let mach_mix = backend
                    .sound_speed_ph(fluid, p_mix, h_mix)
                    .ok()
                    .map(|a| u_mix / a);
                Ok(EjectorPoint {
                    w,
                    p_out,
                    h_out,
                    u_motive: Some(u_m),
                    u_suction: Some(u_s),
                    p_mix: Some(p_mix),
                    u_mix: Some(u_mix),
                    second_law_ok,
                    regime: None,
                    p_crit: None,
                    m_motive: None,
                    m_suction: None,
                    a_ratio_mix_throat: None,
                    a_ratio_nozzle_exit_throat: None,
                    s_gen_per_kg_motive,
                    pressure_lift: p_out - p_s,
                    eta_elbel,
                    mach_nozzle_exit,
                    mach_mix,
                    mach_diffuser_inlet: mach_mix,
                    x_nozzle_exit,
                    rho_nozzle_exit,
                    x_mix,
                    rho_mix,
                    warning: Some("HEM assumed; non-equilibrium condensation not modeled".into()),
                })
            }
            Self::Elbel0D { eta } => {
                // Solve eta * (h_m - h(p_d, s_m)) - w * (h(p_d, s_s) - h_s) = 0 in [p_s, p_m]
                let f_at = |p_val: f64| -> Result<f64> {
                    let h_m_pd = backend.isentropic(fluid, p_m, h_m, p_val, rule)?;
                    let h_s_pd = backend.isentropic(fluid, p_s, h_s, p_val, rule)?;
                    Ok(eta * (h_m - h_m_pd) - w * (h_s_pd - h_s))
                };
                let f_lo = f_at(p_s)?;
                let f_hi = f_at(p_m)?;
                if f_lo < 0.0 || f_hi > 0.0 {
                    return Err(TESPyError::Component(format!(
                        "Elbel0D bracket invalid: f(p_s)={f_lo:.3}, f(p_m)={f_hi:.3}"
                    )));
                }
                let mut lo = p_s.ln();
                let mut hi = p_m.ln();
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let p_mid = mid.exp();
                    let f = f_at(p_mid)?;
                    if f > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if (hi - lo).abs() < 1e-12 {
                        break;
                    }
                }
                let p_out = (0.5 * (lo + hi)).exp();
                let (second_law_ok, s_gen_per_kg_motive, eta_elbel) =
                    compute_diagnostics(backend, fluid, p_m, h_m, p_s, h_s, p_out, h_out, w);
                Ok(EjectorPoint {
                    w,
                    p_out,
                    h_out,
                    u_motive: None,
                    u_suction: None,
                    p_mix: None,
                    u_mix: None,
                    second_law_ok,
                    regime: None,
                    p_crit: None,
                    m_motive: None,
                    m_suction: None,
                    a_ratio_mix_throat: None,
                    a_ratio_nozzle_exit_throat: None,
                    s_gen_per_kg_motive,
                    pressure_lift: p_out - p_s,
                    eta_elbel,
                    mach_nozzle_exit: None,
                    mach_mix: None,
                    mach_diffuser_inlet: None,
                    x_nozzle_exit: None,
                    rho_nozzle_exit: None,
                    x_mix: None,
                    rho_mix: None,
                    warning: None,
                })
            }
            Self::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma: _,
            } => {
                // 1D gas-dynamic model (Keenan 1950 / Huang et al. 1999 / Šarevski 2016):
                // 1. Primary expansion to p_mix
                let h_1s = backend.isentropic(fluid, p_m, h_m, p_mix, rule)?;
                let dh_noz = (h_m - h_1s).max(0.0);
                let h_1 = h_m - eta_nozzle * dh_noz;
                let u_1y = (2.0 * eta_nozzle * dh_noz).sqrt();
                // Secondary expansion to p_mix (u_s = 0 when p_mix == p_s)
                let u_s = if p_mix < p_s {
                    let h_2s = backend.isentropic(fluid, p_s, h_s, p_mix, rule)?;
                    mixing.psi_sec * (2.0 * (h_s - h_2s).max(0.0)).sqrt()
                } else {
                    0.0
                };

                // 2. Constant-pressure mixing momentum balance including u_s
                let u_mix = phi_mix * (u_1y + w * u_s) / (1.0 + w);
                let h_mix = h_out - 0.5 * u_mix * u_mix;

                // Real-fluid sound speed and pseudo-isentropic exponent kappa = a^2 / (p * v)
                // at the static mixed state (p_mix, h_mix) — Šarevski (2016) eq. 3.21.
                let a_mix = backend.sound_speed_ph(fluid, p_mix, h_mix)?;
                let v_mix = backend.t_ph(fluid, p_mix, h_mix)?.v;
                let kappa = (a_mix * a_mix) / (p_mix * v_mix);
                if !(kappa.is_finite() && kappa > 1.0) {
                    return Err(TESPyError::Component(format!(
                        "KeenanHuang1D domain error: invalid pseudo-isentropic exponent kappa={kappa} at (p_mix={p_mix}, h_mix={h_mix})"
                    )));
                }
                let m_3 = u_mix / a_mix;

                // 3. Normal / pseudo shock (if supersonic M_3 > 1)
                let (p_4, m_4, u_4, h_4) = if m_3 > 1.0 {
                    let m3_sq = m_3 * m_3;
                    let p_ratio = 1.0 + (2.0 * kappa / (kappa + 1.0)) * (m3_sq - 1.0);
                    let p_4 = p_mix * p_ratio;
                    let m4_sq = (1.0 + 0.5 * (kappa - 1.0) * m3_sq)
                        / (kappa * m3_sq - 0.5 * (kappa - 1.0));
                    let m_4 = m4_sq.max(0.0).sqrt();
                    let t_ratio =
                        p_ratio * (2.0 + (kappa - 1.0) * m3_sq) / ((kappa + 1.0) * m3_sq);
                    let u_4 = m_4 * a_mix * t_ratio.sqrt();
                    let h_4 = h_out - 0.5 * u_4 * u_4;
                    (p_4, m_4, u_4, h_4)
                } else {
                    (p_mix, m_3, u_mix, h_mix)
                };
                if !(p_4.is_finite() && p_4 >= p_mix && p_4 < p_m) {
                    return Err(TESPyError::Component(format!(
                        "KeenanHuang1D domain error: post-shock pressure p_4={p_4} Pa outside [{p_mix}, {p_m})"
                    )));
                }

                // 4. Subsonic diffuser recovery (Šarevski eta_d definition:
                // isentropic enthalpy rise over inlet dynamic head).
                let h_out_s = h_4 + eta_diffuser * (h_out - h_4);
                let _ = u_4;
                let s_4 = backend.s_ph(fluid, p_4, h_4)?;
                let s_lo = backend.s_ph(fluid, p_4, h_out_s)?;
                let s_hi = backend.s_ph(fluid, p_m, h_out_s)?;
                if s_lo < s_4 || s_hi > s_4 {
                    return Err(TESPyError::Component(format!(
                        "KeenanHuang1D diffuser bracket invalid: s_4={s_4:.3}, s(p_4, h_out_s)={s_lo:.3}, s(p_m, h_out_s)={s_hi:.3}"
                    )));
                }
                let mut lo = p_4.ln();
                let mut hi = p_m.ln();
                for _ in 0..80 {
                    let mid = 0.5 * (lo + hi);
                    let p_mid = mid.exp();
                    let s_mid = backend.s_ph(fluid, p_mid, h_out_s)?;
                    if s_mid > s_4 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if (hi - lo).abs() < 1e-12 {
                        break;
                    }
                }
                let p_out = (0.5 * (lo + hi)).exp();
                let (second_law_ok, s_gen_per_kg_motive, eta_elbel) =
                    compute_diagnostics(backend, fluid, p_m, h_m, p_s, h_s, p_out, h_out, w);
                let (rho_nozzle_exit, x_nozzle_exit) =
                    state_rho_and_quality(backend, fluid, p_mix, h_1);
                let (rho_mix, x_mix) = state_rho_and_quality(backend, fluid, p_mix, h_mix);
                let mach_nozzle_exit = backend
                    .sound_speed_ph(fluid, p_mix, h_1)
                    .ok()
                    .map(|a| u_1y / a);
                Ok(EjectorPoint {
                    w,
                    p_out,
                    h_out,
                    u_motive: Some(u_1y),
                    u_suction: Some(u_s),
                    p_mix: Some(p_mix),
                    u_mix: Some(u_mix),
                    second_law_ok,
                    regime: None,
                    p_crit: None,
                    m_motive: None,
                    m_suction: None,
                    a_ratio_mix_throat: None,
                    a_ratio_nozzle_exit_throat: None,
                    s_gen_per_kg_motive,
                    pressure_lift: p_out - p_s,
                    eta_elbel,
                    mach_nozzle_exit,
                    mach_mix: Some(m_3),
                    mach_diffuser_inlet: Some(m_4),
                    x_nozzle_exit,
                    rho_nozzle_exit,
                    x_mix,
                    rho_mix,
                    warning: Some("Pseudo-isentropic shock (kappa = a^2/(p*v)) assumed".into()),
                })
            }
        }
    }

    /// Predictive geometry-based operating point (Huang 1999 critical-mode style):
    /// given [`EjectorGeometry`], stagnation inlet states and back pressure `p_back`,
    /// solves for entrainment ratio `w`, discharge pressure `p_out`, critical back
    /// pressure `p_crit`, and operating [`EjectorRegime`].
    #[allow(clippy::too_many_arguments)]
    pub fn predict_with_geometry(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        p_back: f64,
        geom: &EjectorGeometry,
    ) -> Result<EjectorPoint> {
        self.predict_with_geometry_and_mixing(
            backend,
            fluid,
            p_m,
            h_m,
            p_s,
            h_s,
            p_back,
            geom,
            MixingConfig::default(),
        )
    }

    /// Predictive geometry-based operating point with an explicit [`MixingConfig`].
    #[allow(clippy::too_many_arguments)]
    pub fn predict_with_geometry_and_mixing(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        p_back: f64,
        geom: &EjectorGeometry,
        mixing: MixingConfig,
    ) -> Result<EjectorPoint> {
        geom.validate()?;
        mixing.validate()?;
        if !(p_m.is_finite()
            && h_m.is_finite()
            && p_s.is_finite()
            && h_s.is_finite()
            && p_back.is_finite()
            && p_m > p_s
            && p_s > 0.0
            && p_back >= p_s)
        {
            return Err(TESPyError::Component(format!(
                "ejector predictive domain error: require p_m > p_s > 0 and p_back >= p_s (got p_m={p_m}, p_s={p_s}, p_back={p_back})"
            )));
        }

        let eta_n = match *self {
            Self::HemConstantPressure { eta_nozzle, .. }
            | Self::KeenanHuang1D { eta_nozzle, .. } => eta_nozzle,
            Self::Elbel0D { .. } => 1.0,
        };
        let eta_s = mixing.psi_sec * mixing.psi_sec;
        let rule = MixingRule::IDEAL_COND;

        // 1. Primary choked mass flow at the nozzle throat.
        let g_m = hem_max_mass_flux(backend, fluid, p_m, h_m, p_s, eta_n)?;
        let m_m = g_m * geom.a_throat;

        // 2. Primary jet area at the mixing plane (expanded to p_mix).
        let p_mix = p_s * mixing.mixing_pressure_ratio;
        let h_1s = backend.isentropic(fluid, p_m, h_m, p_mix, rule)?;
        let dh_1 = (h_m - h_1s).max(0.0);
        let h_1 = h_m - eta_n * dh_1;
        let u_1 = (2.0 * (h_m - h_1).max(0.0)).sqrt();
        if !(u_1.is_finite() && u_1 > 0.0) {
            return Err(TESPyError::Component(
                "ejector predictive error: primary nozzle exit velocity is zero".into(),
            ));
        }
        let v_1 = backend.t_ph(fluid, p_mix, h_1)?.v;
        let a_1y = m_m * v_1 / u_1;

        // 3. Effective area available for the secondary stream at the hypothetical throat.
        let a_2y = geom.a_mix - a_1y;
        if !(a_2y.is_finite() && a_2y > 0.0) {
            return Err(TESPyError::Component(format!(
                "ejector geometry infeasible: primary jet area a_1y={a_1y:.6e} m2 >= a_mix={:.6e} m2",
                geom.a_mix
            )));
        }

        // 4. Secondary choked mass flow rate and critical entrainment ratio.
        let p_s_low = (0.1 * p_s).max(backend.p_min(fluid) * 1.01);
        if p_s_low >= p_s {
            return Err(TESPyError::Component(format!(
                "ejector predictive domain error: suction pressure p_s={p_s} Pa too close to fluid minimum ({p_s_low} Pa)"
            )));
        }
        let g_s = hem_max_mass_flux(backend, fluid, p_s, h_s, p_s_low, eta_s)?;
        let m_s_crit = g_s * a_2y;
        let w_crit = m_s_crit / m_m;

        // 5. Critical back pressure separating double-choking and single-choking.
        let mut pt_crit =
            self.evaluate_point_with_mixing(backend, fluid, p_m, h_m, p_s, h_s, w_crit, mixing)?;
        let p_crit = pt_crit.p_out;
        let a_ratio = Some(geom.a_mix / geom.a_throat);
        let a_ratio_exit = geom.a_nozzle_exit.map(|a_exit| a_exit / geom.a_throat);

        if p_back <= p_crit {
            pt_crit.p_out = p_back;
            pt_crit.pressure_lift = p_back - p_s;
            let (ok, s_gen, eta_e) =
                compute_diagnostics(backend, fluid, p_m, h_m, p_s, h_s, p_back, pt_crit.h_out, w_crit);
            pt_crit.second_law_ok = ok;
            pt_crit.s_gen_per_kg_motive = s_gen;
            pt_crit.eta_elbel = eta_e;
            pt_crit.regime = Some(EjectorRegime::Critical);
            pt_crit.p_crit = Some(p_crit);
            pt_crit.m_motive = Some(m_m);
            pt_crit.m_suction = Some(m_s_crit);
            pt_crit.a_ratio_mix_throat = a_ratio;
            pt_crit.a_ratio_nozzle_exit_throat = a_ratio_exit;
            return Ok(pt_crit);
        }

        // 6. Check breakdown threshold (zero entrainment).
        let mut pt_zero =
            self.evaluate_point_with_mixing(backend, fluid, p_m, h_m, p_s, h_s, 0.0, mixing)?;
        let p_breakdown = pt_zero.p_out;
        if p_back > p_breakdown {
            pt_zero.regime = Some(EjectorRegime::Breakdown);
            pt_zero.p_crit = Some(p_crit);
            pt_zero.m_motive = Some(m_m);
            pt_zero.m_suction = Some(0.0);
            pt_zero.a_ratio_mix_throat = a_ratio;
            pt_zero.a_ratio_nozzle_exit_throat = a_ratio_exit;
            return Ok(pt_zero);
        }

        // 7. Subcritical regime: bisect w in [0, w_crit] so p_out(w) == p_back.
        // p_out(w) decreases monotonically with w.
        let mut lo = 0.0;
        let mut hi = w_crit;
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let p_mid = self
                .evaluate_point_with_mixing(backend, fluid, p_m, h_m, p_s, h_s, mid, mixing)?
                .p_out;
            if p_mid > p_back {
                lo = mid;
            } else {
                hi = mid;
            }
            if (hi - lo).abs() < 1e-9 {
                break;
            }
        }
        let w = 0.5 * (lo + hi);
        let mut pt =
            self.evaluate_point_with_mixing(backend, fluid, p_m, h_m, p_s, h_s, w, mixing)?;
        pt.regime = Some(EjectorRegime::Subcritical);
        pt.p_crit = Some(p_crit);
        pt.m_motive = Some(m_m);
        pt.m_suction = Some(w * m_m);
        pt.a_ratio_mix_throat = a_ratio;
        pt.a_ratio_nozzle_exit_throat = a_ratio_exit;
        Ok(pt)
    }
}

/// Maximize homogeneous-equilibrium mass flux `G(p) = rho(p, h) * sqrt(2 * (h_in - h))`
/// over `[p_low, p_in]` using golden-section search in `ln(p)`.
fn hem_max_mass_flux(
    backend: &dyn FluidBackend,
    fluid: &str,
    p_in: f64,
    h_in: f64,
    p_low: f64,
    eta: f64,
) -> Result<f64> {
    let rule = MixingRule::IDEAL_COND;
    let flux = |ln_p: f64| -> Result<f64> {
        let p = ln_p.exp();
        let h_s = backend.isentropic(fluid, p_in, h_in, p, rule)?;
        let dh = (h_in - h_s).max(0.0);
        let h = h_in - eta * dh;
        let v = backend.t_ph(fluid, p, h)?.v;
        if !(v.is_finite() && v > 0.0) {
            return Err(TESPyError::Component(format!(
                "invalid specific volume v={v} at p={p} Pa during HEM choking search"
            )));
        }
        Ok((1.0 / v) * (2.0 * (h_in - h).max(0.0)).sqrt())
    };

    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let mut a = p_low.ln();
    let mut b = p_in.ln();
    let mut c = b - INV_PHI * (b - a);
    let mut d = a + INV_PHI * (b - a);
    let mut fc = flux(c)?;
    let mut fd = flux(d)?;

    for _ in 0..40 {
        if fc < fd {
            a = c;
            c = d;
            fc = fd;
            d = a + INV_PHI * (b - a);
            fd = flux(d)?;
        } else {
            b = d;
            d = c;
            fd = fc;
            c = b - INV_PHI * (b - a);
            fc = flux(c)?;
        }
        if (b - a).abs() < 1e-8 {
            break;
        }
    }
    let g_max = fc.max(fd);
    if !(g_max.is_finite() && g_max > 0.0) {
        return Err(TESPyError::Component(format!(
            "HEM choked mass flux search failed (g_max={g_max})"
        )));
    }
    Ok(g_max)
}

fn state_rho_and_quality(
    backend: &dyn FluidBackend,
    fluid: &str,
    p: f64,
    h: f64,
) -> (Option<f64>, Option<f64>) {
    let Ok(bundle) = backend.t_ph(fluid, p, h) else {
        return (None, None);
    };
    let rho = if bundle.v.is_finite() && bundle.v > 0.0 {
        Some(1.0 / bundle.v)
    } else {
        None
    };
    let x = if bundle.phase == Phase::TwoPhase {
        match (backend.h_pq(fluid, p, 0.0), backend.h_pq(fluid, p, 1.0)) {
            (Ok(hf), Ok(hg)) if hg > hf => Some(((h - hf) / (hg - hf)).clamp(0.0, 1.0)),
            _ => None,
        }
    } else {
        None
    };
    (rho, x)
}

#[allow(clippy::too_many_arguments)]
fn compute_diagnostics(
    backend: &dyn FluidBackend,
    fluid: &str,
    p_m: f64,
    h_m: f64,
    p_s: f64,
    h_s: f64,
    p_out: f64,
    h_out: f64,
    w: f64,
) -> (bool, Option<f64>, Option<f64>) {
    let s_gen = match (
        backend.s_ph(fluid, p_m, h_m),
        backend.s_ph(fluid, p_s, h_s),
        backend.s_ph(fluid, p_out, h_out),
    ) {
        (Ok(s_m), Ok(s_s), Ok(s_out)) => {
            let lhs = (1.0 + w) * s_out;
            let rhs = s_m + w * s_s;
            let ok = lhs + 1e-9 * rhs.abs().max(1.0) >= rhs;
            Some((ok, lhs - rhs))
        }
        _ => None,
    };
    let (second_law_ok, s_gen_per_kg_motive) = match s_gen {
        Some((ok, sg)) => (ok, Some(sg)),
        None => (false, None),
    };
    let rule = MixingRule::IDEAL_COND;
    let eta_elbel = match (
        backend.isentropic(fluid, p_m, h_m, p_out, rule),
        backend.isentropic(fluid, p_s, h_s, p_out, rule),
    ) {
        (Ok(h_m_pd), Ok(h_s_pd)) => {
            let denom = h_m - h_m_pd;
            if denom.is_finite() && denom > 0.0 {
                Some(w * (h_s_pd - h_s) / denom)
            } else {
                None
            }
        }
        _ => None,
    };
    (second_law_ok, s_gen_per_kg_motive, eta_elbel)
}

/// Ejector component (`in1` motive, `in2` suction → `out1` discharge).
#[derive(Debug, Clone)]
pub struct Ejector {
    pub base: ComponentBase,
    pub model: EjectorModelKind,
    /// Optional geometry enabling predictive `w` / `p_out` / regime calculations.
    pub geometry: Option<EjectorGeometry>,
    /// Secondary-stream velocity and mixing-chamber pressure configuration.
    pub mixing: MixingConfig,
}

impl Ejector {
    /// Create an ejector with the chosen thermodynamic model.
    pub fn new(id: CompId, label: &str, model: EjectorModelKind) -> Self {
        let mut base = ComponentBase::new(id, label);
        base.params.set(
            "w",
            SimpleDataContainer::with_value(f64::NAN, f64::NAN, None),
        );
        Ejector {
            base,
            model,
            geometry: None,
            mixing: MixingConfig::default(),
        }
    }

    /// Attach an [`EjectorGeometry`] for predictive operating-point calculations.
    pub fn with_geometry(mut self, geometry: EjectorGeometry) -> Self {
        self.geometry = Some(geometry);
        self
    }

    /// Attach a [`MixingConfig`] to enable secondary-stream velocity and `p_mix < p_s`.
    pub fn with_mixing(mut self, mixing: MixingConfig) -> Self {
        self.mixing = mixing;
        self
    }

    /// Predict the operating point (`w`, `p_out`, `regime`, `p_crit`) from the
    /// attached geometry, stagnation inlet states, and back pressure `p_back`.
    #[allow(clippy::too_many_arguments)]
    pub fn predict_point(
        &self,
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        p_back: f64,
    ) -> Result<EjectorPoint> {
        let geom = self.geometry.as_ref().ok_or_else(|| {
            TESPyError::Component("Ejector::predict_point requires geometry to be set".into())
        })?;
        self.model.predict_with_geometry_and_mixing(
            backend,
            fluid,
            p_m,
            h_m,
            p_s,
            h_s,
            p_back,
            geom,
            self.mixing,
        )
    }

    /// Convenience constructor for the default HEM 1D constant-pressure model.
    pub fn hem(id: CompId, label: &str, eta_nozzle: f64, eta_mix: f64, eta_diffuser: f64) -> Self {
        Self::new(
            id,
            label,
            EjectorModelKind::HemConstantPressure {
                eta_nozzle,
                eta_mix,
                eta_diffuser,
            },
        )
    }

    /// Convenience constructor for the 0D Elbel empirical model.
    pub fn elbel(id: CompId, label: &str, eta: f64) -> Self {
        Self::new(id, label, EjectorModelKind::Elbel0D { eta })
    }

    /// Convenience constructor for the 1D Keenan/Huang gas-dynamic model.
    pub fn keenan_huang(
        id: CompId,
        label: &str,
        eta_nozzle: f64,
        phi_mix: f64,
        eta_diffuser: f64,
        gamma: f64,
    ) -> Self {
        Self::new(
            id,
            label,
            EjectorModelKind::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma,
            },
        )
    }

    /// Update the stored `w` parameter in `base.params` from current inlet flows.
    pub fn update_w_param(&mut self, conns: &[Connection]) {
        if self.base.inl.len() < 2 {
            return;
        }
        let m_m = conns[self.base.inl[0].0].base().m;
        let m_s = conns[self.base.inl[1].0].base().m;
        if m_m.is_finite() && m_s.is_finite() && m_m > 0.0 && m_s >= 0.0 {
            let w = m_s / m_m;
            self.base
                .params
                .set("w", SimpleDataContainer::with_value(w, w, None));
        }
    }

    /// Evaluate the internal operating point at the current connection states.
    pub fn operating_point(
        &self,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Result<EjectorPoint> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return Err(TESPyError::Component("Ejector requires in1, in2, out1".into()));
        }
        let m_c = &conns[self.base.inl[0].0];
        let s_c = &conns[self.base.inl[1].0];
        let fluid = m_c
            .base()
            .fluid
            .fluids
            .first()
            .ok_or_else(|| TESPyError::Component("Ejector motive fluid missing".into()))?;
        let s_fluid = s_c
            .base()
            .fluid
            .fluids
            .first()
            .ok_or_else(|| TESPyError::Component("Ejector suction fluid missing".into()))?;
        if !fluid.eq_ignore_ascii_case(s_fluid) {
            return Err(TESPyError::Component(format!(
                "Ejector fluid mismatch: motive='{fluid}', suction='{s_fluid}'"
            )));
        }
        let w = s_c.base().m / m_c.base().m;
        self.model.evaluate_point_with_mixing(
            backend,
            fluid,
            m_c.base().p,
            m_c.base().h,
            s_c.base().p,
            s_c.base().h,
            w,
            self.mixing,
        )
    }
}

impl Component for Ejector {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "Ejector"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn equation_keys(&self) -> Vec<EquationKey> {
        vec![
            EquationKey::MassFlowEquality,
            EquationKey::EnergyBalance,
            EquationKey::EjectorModel,
        ]
    }

    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return None;
        }
        let m_c = &conns[self.base.inl[0].0];
        let s_c = &conns[self.base.inl[1].0];
        let o_c = &conns[self.base.outl[0].0];

        match key {
            EquationKey::MassFlowEquality => Some(o_c.base().m - (m_c.base().m + s_c.base().m)),
            EquationKey::EnergyBalance => Some(
                o_c.base().m * o_c.base().h
                    - (m_c.base().m * m_c.base().h + s_c.base().m * s_c.base().h),
            ),
            EquationKey::EjectorModel => {
                if m_c.base().m <= 0.0 || s_c.base().m < 0.0 {
                    return None;
                }
                let fluid = m_c.base().fluid.fluids.first()?;
                let s_fluid = s_c.base().fluid.fluids.first()?;
                if !fluid.eq_ignore_ascii_case(s_fluid) {
                    return None;
                }
                let w = s_c.base().m / m_c.base().m;
                self.model
                    .eval_pressure_residual_with_mixing(
                        backend,
                        fluid,
                        m_c.base().p,
                        m_c.base().h,
                        s_c.base().p,
                        s_c.base().h,
                        o_c.base().p,
                        w,
                        self.mixing,
                    )
                    .ok()
            }
            _ => None,
        }
    }

    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if self.base.inl.len() < 2 || self.base.outl.is_empty() {
            return None;
        }
        let i1 = self.base.inl[0];
        let i2 = self.base.inl[1];
        let o1 = self.base.outl[0];
        let c1 = conns[i1.0].base();
        let c2 = conns[i2.0].base();
        let co = conns[o1.0].base();
        match key {
            EquationKey::MassFlowEquality => Some((
                vec![
                    (i1, Quantity::MassFlow, -1.0),
                    (i2, Quantity::MassFlow, -1.0),
                    (o1, Quantity::MassFlow, 1.0),
                ],
                None,
            )),
            EquationKey::EnergyBalance => Some((
                vec![
                    (i1, Quantity::MassFlow, -c1.h),
                    (i1, Quantity::Enthalpy, -c1.m),
                    (i2, Quantity::MassFlow, -c2.h),
                    (i2, Quantity::Enthalpy, -c2.m),
                    (o1, Quantity::MassFlow, co.h),
                    (o1, Quantity::Enthalpy, co.m),
                ],
                None,
            )),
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
            EquationKey::EnergyBalance => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Enthalpy),
                (i2, Quantity::MassFlow),
                (i2, Quantity::Enthalpy),
                (o1, Quantity::MassFlow),
                (o1, Quantity::Enthalpy),
            ],
            EquationKey::EjectorModel => vec![
                (i1, Quantity::MassFlow),
                (i1, Quantity::Pressure),
                (i1, Quantity::Enthalpy),
                (i2, Quantity::MassFlow),
                (i2, Quantity::Pressure),
                (i2, Quantity::Enthalpy),
                (o1, Quantity::Pressure),
            ],
            _ => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::connections::ConnectionBase;
    use crate::data::FluidComposition;
    use crate::fluid::MockFluidBackend;

    fn make_ejector_conns(p_m: f64, h_m: f64, p_s: f64, h_s: f64, w: f64) -> Vec<Connection> {
        let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
        let mut c_m = Connection::new(ConnectionBase::new(
            ConnId(0), "motive", (CompId(0), "out1".into()), (CompId(2), "in1".into()),
        ));
        c_m.set_m(1.0);
        c_m.set_p(p_m);
        c_m.set_h(h_m);
        c_m.base_mut().fluid = fl.clone();

        let mut c_s = Connection::new(ConnectionBase::new(
            ConnId(1), "suction", (CompId(1), "out1".into()), (CompId(2), "in2".into()),
        ));
        c_s.set_m(w);
        c_s.set_p(p_s);
        c_s.set_h(h_s);
        c_s.base_mut().fluid = fl.clone();

        let mut c_o = Connection::new(ConnectionBase::new(
            ConnId(2), "out", (CompId(2), "out1".into()), (CompId(3), "in1".into()),
        ));
        c_o.set_m(1.0 + w);
        c_o.set_p(0.5 * (p_m + p_s));
        c_o.set_h((h_m + w * h_s) / (1.0 + w));
        c_o.base_mut().fluid = fl;

        vec![c_m, c_s, c_o]
    }

    #[test]
    fn all_three_ejector_models_produce_valid_pressure_lift() {
        let backend = MockFluidBackend::new();
        let p_m = 500_000.0;
        let h_m = 2_800_000.0;
        let p_s = 100_000.0;
        let h_s = 2_600_000.0;
        let w = 0.5;

        for mut ej in [
            Ejector::hem(CompId(2), "ej_hem", 0.85, 0.85, 0.85),
            Ejector::elbel(CompId(2), "ej_elbel", 0.25),
            Ejector::keenan_huang(CompId(2), "ej_kh", 0.85, 0.85, 0.85, 1.33),
        ] {
            ej.base.inl = vec![ConnId(0), ConnId(1)];
            ej.base.outl = vec![ConnId(2)];
            let mut conns = make_ejector_conns(p_m, h_m, p_s, h_s, w);
            let pt = ej.operating_point(&conns, &backend).unwrap();
            assert!(
                pt.p_out > p_s && pt.p_out < p_m,
                "{}: expected p_s < p_out < p_m, got {}",
                ej.model.id(),
                pt.p_out
            );
            assert!((pt.h_out - (h_m + w * h_s) / (1.0 + w)).abs() < 1e-6);

            // At the solved p_out, all residuals must be ~0.
            conns[2].base_mut().p = pt.p_out;
            assert_eq!(ej.eval_residual(&EquationKey::MassFlowEquality, &conns, &backend), Some(0.0));
            assert!(ej.eval_residual(&EquationKey::EnergyBalance, &conns, &backend).unwrap().abs() < 1e-6);
            assert!(ej.eval_residual(&EquationKey::EjectorModel, &conns, &backend).unwrap().abs() < 1e-3);
        }
    }

    #[test]
    fn geometry_predictive_mode_reproduces_critical_subcritical_and_breakdown() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";
        // Saturated motive at 120 °C, saturated suction at 5 °C.
        let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();

        let geom = EjectorGeometry::new(1e-4, 1.5e-2);
        let ej = Ejector::hem(CompId(0), "ej_pred", 0.9, 0.95, 0.9).with_geometry(geom);

        // Probe critical and breakdown pressures first.
        let probe = ej
            .predict_point(&backend, fluid, p_m, h_m, p_s, h_s, p_s)
            .unwrap();
        let p_crit = probe.p_crit.expect("p_crit must be reported");
        let w_crit = probe.w;
        let p_breakdown = ej
            .model
            .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, 0.0)
            .unwrap()
            .p_out;
        assert!(p_crit > p_s, "expected p_crit ({p_crit}) > p_s ({p_s})");
        assert!(
            p_breakdown > p_crit,
            "expected p_breakdown ({p_breakdown}) > p_crit ({p_crit})"
        );
        assert!(w_crit > 0.0, "expected w_crit > 0, got {w_crit}");

        // Critical plateau: two distinct back pressures below p_crit share w == w_crit.
        let c1 = ej
            .predict_point(&backend, fluid, p_m, h_m, p_s, h_s, p_s + 0.25 * (p_crit - p_s))
            .unwrap();
        let c2 = ej
            .predict_point(&backend, fluid, p_m, h_m, p_s, h_s, p_s + 0.75 * (p_crit - p_s))
            .unwrap();
        assert_eq!(c1.regime, Some(EjectorRegime::Critical));
        assert_eq!(c2.regime, Some(EjectorRegime::Critical));
        assert!((c1.w - w_crit).abs() < 1e-12);
        assert!((c2.w - w_crit).abs() < 1e-12);
        assert_eq!(c1.a_ratio_mix_throat, Some(150.0));

        // Subcritical: w decreases monotonically as back pressure rises.
        let s1 = ej
            .predict_point(
                &backend,
                fluid,
                p_m,
                h_m,
                p_s,
                h_s,
                p_crit + 0.25 * (p_breakdown - p_crit),
            )
            .unwrap();
        let s2 = ej
            .predict_point(
                &backend,
                fluid,
                p_m,
                h_m,
                p_s,
                h_s,
                p_crit + 0.75 * (p_breakdown - p_crit),
            )
            .unwrap();
        assert_eq!(s1.regime, Some(EjectorRegime::Subcritical));
        assert_eq!(s2.regime, Some(EjectorRegime::Subcritical));
        assert!(s1.w < w_crit && s2.w < s1.w && s2.w > 0.0);

        // Breakdown: back pressure above zero-entrainment discharge pressure.
        let b = ej
            .predict_point(&backend, fluid, p_m, h_m, p_s, h_s, p_breakdown * 1.1)
            .unwrap();
        assert_eq!(b.regime, Some(EjectorRegime::Breakdown));
        assert_eq!(b.w, 0.0);
        assert_eq!(b.m_suction, Some(0.0));
        assert!(b.m_motive.unwrap() > 0.0);
    }

    #[test]
    fn secondary_velocity_and_mixing_pressure_reduce_to_baseline_and_accelerate_suction() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";
        // Worked example envelope: 120 °C saturated motive, 5 °C saturated suction, w = 0.288.
        let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();
        let w = 0.288;

        let ej_base = Ejector::hem(CompId(0), "ej_base", 0.9, 0.95, 0.9);
        let pt_base = ej_base
            .model
            .evaluate_point_with_mixing(
                &backend,
                fluid,
                p_m,
                h_m,
                p_s,
                h_s,
                w,
                MixingConfig::default(),
            )
            .unwrap();
        assert_eq!(pt_base.u_suction, Some(0.0));
        assert_eq!(pt_base.p_mix, Some(p_s));
        assert!(pt_base.second_law_ok);

        let ej_acc = Ejector::hem(CompId(1), "ej_acc", 0.9, 0.95, 0.9)
            .with_mixing(MixingConfig::new(0.95, 0.85));
        let pt_acc = ej_acc
            .model
            .evaluate_point_with_mixing(&backend, fluid, p_m, h_m, p_s, h_s, w, ej_acc.mixing)
            .unwrap();
        assert!(pt_acc.p_mix.unwrap() < p_s);
        assert!(pt_acc.u_suction.unwrap() > 0.0);
        assert!(pt_acc.u_mix.unwrap() > 0.0);
        assert!(pt_acc.p_out > p_s);
        assert!(pt_acc.second_law_ok);
        assert!(
            (pt_acc.p_mix.unwrap() - 0.85 * p_s).abs() < 1e-9,
            "expected p_mix = 0.85 * p_s"
        );
        eprintln!(
            "R718 120C/5C w=0.288 | base: p_mix={:.1} Pa, u_s={:.2} m/s, u_mix={:.2} m/s, p_out={:.1} Pa | acc(0.85): p_mix={:.1} Pa, u_s={:.2} m/s, u_mix={:.2} m/s, p_out={:.1} Pa",
            pt_base.p_mix.unwrap(),
            pt_base.u_suction.unwrap(),
            pt_base.u_mix.unwrap(),
            pt_base.p_out,
            pt_acc.p_mix.unwrap(),
            pt_acc.u_suction.unwrap(),
            pt_acc.u_mix.unwrap(),
            pt_acc.p_out,
        );
    }

    #[test]
    fn real_fluid_sound_speed_mach_and_quality_diagnostics() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";

        // Superheated steam sound speed check (~560–590 m/s at 10 kPa, 550 K).
        let h_sup = backend.h_pt(fluid, 10_000.0, 550.0).unwrap();
        let a_sup = backend.sound_speed_ph(fluid, 10_000.0, h_sup).unwrap();
        assert!(
            (500.0..620.0).contains(&a_sup),
            "unexpected superheated steam sound speed: {a_sup} m/s"
        );

        // Worked example: 120 °C saturated motive, 5 °C saturated suction, w = 0.288.
        let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();

        let ej = Ejector::hem(CompId(0), "ej_diag", 0.9, 0.95, 0.9);
        let pt = ej
            .model
            .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, 0.288)
            .unwrap();
        let u_m = pt.u_motive.unwrap();
        let x_1 = pt.x_nozzle_exit.expect("two-phase nozzle exit quality");
        let mach_1 = pt.mach_nozzle_exit.expect("nozzle exit Mach number");
        let mach_mix = pt.mach_mix.expect("mixing plane Mach number");

        assert!(u_m > 1000.0, "expected u_m ~ 1141 m/s, got {u_m}");
        assert!((0.78..0.86).contains(&x_1), "expected x_1 ~ 0.817, got {x_1}");
        assert!(mach_1 > 1.0, "expected supersonic nozzle exit, got M={mach_1}");
        assert!(pt.rho_nozzle_exit.unwrap() > 0.0);
        assert!(pt.rho_mix.unwrap() > 0.0);
        assert!(
            pt.warning
                .as_deref()
                .is_some_and(|w| w.contains("HEM assumed")),
            "expected HEM warning diagnostic"
        );

        eprintln!(
            "R718 diag | a_sup(10kPa,550K)={a_sup:.2} m/s | u_m={u_m:.2} m/s, x_1={x_1:.4}, rho_1={:.5} kg/m3, M_1={mach_1:.3} | x_mix={:?}, rho_mix={:.5} kg/m3, M_mix={mach_mix:.3}, p_out={:.1} Pa",
            pt.rho_nozzle_exit.unwrap(),
            pt.x_mix,
            pt.rho_mix.unwrap(),
            pt.p_out,
        );
    }

    #[test]
    fn keenan_huang_uses_real_fluid_sound_speed_kappa_and_sarevski_diffuser() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";
        let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();
        let w = 0.288;

        let ej_a = Ejector::keenan_huang(CompId(0), "ej_kh_a", 0.9, 0.95, 0.75, 1.33);
        let ej_b = Ejector::keenan_huang(CompId(1), "ej_kh_b", 0.9, 0.95, 0.75, 1.67);
        let pt_a = ej_a
            .model
            .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, w)
            .unwrap();
        let pt_b = ej_b
            .model
            .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, w)
            .unwrap();

        assert!(pt_a.p_out > p_s && pt_a.p_out < p_m);
        assert!(pt_a.second_law_ok);
        assert!(pt_a.mach_mix.unwrap() > 1.0);
        assert!(pt_a.mach_diffuser_inlet.unwrap() < 1.0);
        // Changing the legacy gamma field must have no effect on the real-fluid result.
        assert!((pt_a.p_out - pt_b.p_out).abs() < 1e-12);
        assert!(
            pt_a.warning
                .as_deref()
                .is_some_and(|w| w.contains("Pseudo-isentropic shock")),
            "expected shock warning diagnostic"
        );
        eprintln!(
            "KeenanHuang1D R718 | M_mix={:.3}, M_4={:.3}, u_m={:.2} m/s, u_mix={:.2} m/s, p_out={:.1} Pa, 2nd_law={}",
            pt_a.mach_mix.unwrap(),
            pt_a.mach_diffuser_inlet.unwrap(),
            pt_a.u_motive.unwrap(),
            pt_a.u_mix.unwrap(),
            pt_a.p_out,
            pt_a.second_law_ok,
        );
    }

    #[test]
    fn validation_residual_scaling_and_fluid_identity_checks() {
        let backend = MockFluidBackend::new();

        // Invalid parameters must return Err.
        assert!(EjectorModelKind::HemConstantPressure {
            eta_nozzle: 0.0,
            eta_mix: 0.9,
            eta_diffuser: 0.9,
        }
        .validate()
        .is_err());
        assert!(EjectorModelKind::HemConstantPressure {
            eta_nozzle: 0.9,
            eta_mix: 1.2,
            eta_diffuser: 0.9,
        }
        .validate()
        .is_err());
        assert!(EjectorModelKind::Elbel0D { eta: f64::NAN }
            .validate()
            .is_err());
        assert!(EjectorModelKind::KeenanHuang1D {
            eta_nozzle: 0.9,
            phi_mix: 0.9,
            eta_diffuser: 0.75,
            gamma: 1.0,
        }
        .validate()
        .is_err());

        let p_m = 500_000.0;
        let h_m = 2_800_000.0;
        let p_s = 100_000.0;
        let h_s = 2_600_000.0;
        let w = 0.5;

        // Normalized residuals are dimensionless and ~0 at solved p_out.
        for mut ej in [
            Ejector::hem(CompId(2), "hem", 0.85, 0.85, 0.85),
            Ejector::elbel(CompId(2), "elbel", 0.25),
            Ejector::keenan_huang(CompId(2), "kh", 0.85, 0.85, 0.75, 1.33),
        ] {
            ej.base.inl = vec![ConnId(0), ConnId(1)];
            ej.base.outl = vec![ConnId(2)];
            let mut conns = make_ejector_conns(p_m, h_m, p_s, h_s, w);
            let pt = ej.operating_point(&conns, &backend).unwrap();
            conns[2].base_mut().p = pt.p_out;
            let res = ej
                .eval_residual(&EquationKey::EjectorModel, &conns, &backend)
                .unwrap();
            assert!(
                res.abs() < 1e-6,
                "{}: expected |res| < 1e-6, got {res}",
                ej.model.id()
            );

            // update_w_param updates base.params["w"] from NaN to actual w.
            assert!(ej.base.params.get("w").unwrap().val.unwrap().is_nan());
            ej.update_w_param(&conns);
            assert!((ej.base.params.get("w").unwrap().val.unwrap() - w).abs() < 1e-12);
        }

        // Mismatched motive/suction fluids must fail cleanly.
        let mut ej = Ejector::hem(CompId(2), "hem_mismatch", 0.85, 0.85, 0.85);
        ej.base.inl = vec![ConnId(0), ConnId(1)];
        ej.base.outl = vec![ConnId(2)];
        let mut conns = make_ejector_conns(p_m, h_m, p_s, h_s, w);
        conns[1].base_mut().fluid = FluidComposition::from_map(&[("air".into(), 1.0)]);
        assert!(ej.operating_point(&conns, &backend).is_err());
        assert!(ej
            .eval_residual(&EquationKey::EjectorModel, &conns, &backend)
            .is_none());
    }

    /// Specific entropy generation per kg of motive flow, J/(kg_motive·K).
    fn specific_entropy_generation(
        backend: &dyn FluidBackend,
        fluid: &str,
        p_m: f64,
        h_m: f64,
        p_s: f64,
        h_s: f64,
        pt: &EjectorPoint,
    ) -> f64 {
        let s_m = backend.s_ph(fluid, p_m, h_m).unwrap();
        let s_s = backend.s_ph(fluid, p_s, h_s).unwrap();
        let s_out = backend.s_ph(fluid, pt.p_out, pt.h_out).unwrap();
        (1.0 + pt.w) * s_out - (s_m + pt.w * s_s)
    }

    #[test]
    fn worked_example_r718_120c_5c_matches_spec_and_entropy_generation() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";
        // Kevin's worked example (docs/ejector_model.md):
        // saturated motive 120 °C, saturated suction 5 °C,
        // eta_n = 0.9, eta_mix = 0.95, eta_d = 0.9, w = 0.288.
        let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();
        let w = 0.288;

        let ej = Ejector::hem(CompId(0), "ej_spec", 0.9, 0.95, 0.9);
        let pt = ej
            .model
            .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, w)
            .unwrap();
        let u_m = pt.u_motive.unwrap();
        let x_1 = pt.x_nozzle_exit.unwrap();
        let t_out_c = backend.t_ph(fluid, pt.p_out, pt.h_out).unwrap().t - 273.15;
        let s_gen = specific_entropy_generation(&backend, fluid, p_m, h_m, p_s, h_s, &pt);

        assert!(
            ((u_m - 1141.0) / 1141.0).abs() < 0.01,
            "expected u_m ~ 1141 m/s, got {u_m}"
        );
        assert!(
            (x_1 - 0.817).abs() < 0.01,
            "expected x_1 ~ 0.817, got {x_1}"
        );
        assert!(
            ((pt.p_out - 9600.0) / 9600.0).abs() < 0.01,
            "expected p_out ~ 9600 Pa, got {}",
            pt.p_out
        );
        assert!(
            (t_out_c - 87.0).abs() < 2.0,
            "expected T_out ~ 87 °C, got {t_out_c:.2} °C"
        );
        assert!(pt.second_law_ok);
        assert!(s_gen > 0.0, "expected positive entropy generation, got {s_gen}");
        assert!(pt.s_gen_per_kg_motive.unwrap() > 0.0);
        assert!(pt.pressure_lift > 0.0);
        assert!(pt.eta_elbel.is_some());

        eprintln!(
            "Worked example R718 120C/5C w=0.288 | u_m={u_m:.2} m/s, x_1={x_1:.4}, p_out={:.1} Pa, T_out={t_out_c:.2} C, s_gen={s_gen:.2} J/(kg_m*K)",
            pt.p_out
        );
    }

    #[test]
    fn limiting_cases_and_monotonicity_in_w() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";
        let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();

        let ws = [0.0, 0.05, 0.15, 0.30, 0.60, 1.0, 2.0];
        for model in [
            EjectorModelKind::HemConstantPressure {
                eta_nozzle: 0.9,
                eta_mix: 0.95,
                eta_diffuser: 0.9,
            },
            EjectorModelKind::Elbel0D { eta: 0.25 },
        ] {
            let mut prev_p = f64::INFINITY;
            for w in ws {
                let pt = model
                    .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, w)
                    .unwrap();
                assert!(
                    pt.p_out < prev_p,
                    "{}: expected p_out strictly decreasing with w (w={w}, p_out={}, prev={prev_p})",
                    model.id(),
                    pt.p_out
                );
                let s_gen = specific_entropy_generation(&backend, fluid, p_m, h_m, p_s, h_s, &pt);
                assert!(pt.second_law_ok && s_gen >= -1e-6);
                prev_p = pt.p_out;
            }
            // Large w limit: discharge pressure approaches suction pressure.
            let pt_large = model
                .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, 5.0)
                .unwrap();
            assert!(
                pt_large.p_out / p_s < 1.5,
                "{}: expected p_out -> p_s at w=5.0, got ratio {}",
                model.id(),
                pt_large.p_out / p_s
            );
        }

        // Ideal efficiencies (1.0) must beat lossy efficiencies (0.85).
        let pt_lossy = EjectorModelKind::HemConstantPressure {
            eta_nozzle: 0.85,
            eta_mix: 0.85,
            eta_diffuser: 0.85,
        }
        .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, 0.288)
        .unwrap();
        let pt_ideal = EjectorModelKind::HemConstantPressure {
            eta_nozzle: 1.0,
            eta_mix: 1.0,
            eta_diffuser: 1.0,
        }
        .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, 0.288)
        .unwrap();
        assert!(pt_ideal.p_out > pt_lossy.p_out);
        assert!(pt_ideal.second_law_ok);
        assert!(specific_entropy_generation(&backend, fluid, p_m, h_m, p_s, h_s, &pt_ideal) >= 0.0);
    }

    #[test]
    fn r718_datacenter_envelope_10c_35c_all_models() {
        use crate::fluid::IF97Backend;

        let backend = IF97Backend::new();
        let fluid = "water";
        // Saturated suction at 10 °C (~1.23 kPa), saturated motive at 90 °C (~70.1 kPa).
        let p_m = IF97Backend::psat_t(90.0 + 273.15).unwrap();
        let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
        let p_s = IF97Backend::psat_t(10.0 + 273.15).unwrap();
        let h_s = IF97Backend::h_vap_sat(p_s).unwrap();
        let w = 0.25;

        for model in [
            EjectorModelKind::HemConstantPressure {
                eta_nozzle: 0.9,
                eta_mix: 0.95,
                eta_diffuser: 0.75,
            },
            EjectorModelKind::Elbel0D { eta: 0.25 },
            EjectorModelKind::KeenanHuang1D {
                eta_nozzle: 0.9,
                phi_mix: 0.95,
                eta_diffuser: 0.75,
                gamma: 1.33,
            },
        ] {
            let pt = model
                .evaluate_point(&backend, fluid, p_m, h_m, p_s, h_s, w)
                .unwrap();
            let s_gen = specific_entropy_generation(&backend, fluid, p_m, h_m, p_s, h_s, &pt);
            assert!(
                pt.p_out > p_s && pt.p_out < p_m,
                "{}: expected p_s < p_out < p_m, got {}",
                model.id(),
                pt.p_out
            );
            assert!(pt.second_law_ok);
            assert!(s_gen >= 0.0, "{}: negative s_gen={s_gen}", model.id());
        }
    }

    #[test]
    #[ignore = "TODO: verify exact experimental numbers from Huang et al. (1999), Int. J. Refrigeration 22(5), 354-364 (R141b)"]
    fn literature_benchmark_huang_1999_r141b() {
        // TODO: add CoolProp-backed R141b test once exact table rows are verified.
    }

    #[test]
    #[ignore = "TODO: verify exact experimental numbers from Elbel & Hrnjak (2008), Int. J. Refrigeration 31(3), 411-422 (CO2)"]
    fn literature_benchmark_elbel_2008_co2() {
        // TODO: add CoolProp-backed CO2 test once exact table rows are verified.
    }
}
