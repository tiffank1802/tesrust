//! Pure-Rust IAPWS-IF97 steam/water backend (Region 1, Region 2, and Region 4).
//!
//! Implements the official Industrial Formulation 1997 equations from IAPWS:
//! - **Region 4** (saturation line): 10-coefficient implicit quadratic equation
//!   giving `p_sat(T)` and `T_sat(p)` for `273.15 K <= T <= 647.096 K`.
//! - **Region 1** (compressed liquid): 34-term dimensionless Gibbs free energy
//!   potential `gamma(pi, tau)` and its exact partial derivatives for
//!   `273.15 K <= T <= 623.15 K`, `p_sat(T) <= p <= 100 MPa`.
//! - **Region 2** (superheated steam / vapor): 9-term ideal-gas part `gamma0`
//!   (Table 10) plus 43-term residual part `gammar` (Table 11) and exact partial
//!   derivatives for `273.15 K <= T <= 1073.15 K`, `0 < p <= p_sat(T)` (or
//!   `p <= p_b23(T)` for `T > 623.15 K`, up to `100 MPa`).
//! - **B23 boundary** (Table 1): auxiliary boundary between Region 2 and
//!   Region 3 (`623.15 K <= T <= 863.15 K`, `16.5291643 MPa <= p <= 100 MPa`).
//!
//! Zero external dependencies; deterministic, `Send + Sync`.

use super::backend::{FluidBackend, Phase, PropertyBundle};
use super::properties::MixingRule;
use crate::error::{Result, TESPyError};

/// Specific gas constant for ordinary water, J/(kg·K).
const R_WATER: f64 = 461.526;
/// Molar mass of ordinary water, g/mol.
const M_WATER: f64 = 18.015268;
/// Critical temperature of water, K.
const T_CRIT: f64 = 647.096;
/// Critical pressure of water, Pa.
const P_CRIT: f64 = 22.064e6;
/// Minimum temperature of Region 1 / Region 2 / Region 4, K.
const T_MIN: f64 = 273.15;
/// Maximum temperature of Region 1, K.
const T_MAX_R1: f64 = 623.15;
/// Maximum temperature of Region 2, K.
const T_MAX_R2: f64 = 1073.15;
/// Triple-point pressure of water, Pa.
const P_MIN: f64 = 611.213;
/// Maximum pressure of Region 1 / Region 2, Pa.
const P_MAX: f64 = 100.0e6;
/// Reference pressure for Region 1, Pa.
const P_STAR_R1: f64 = 16.53e6;
/// Reference temperature for Region 1, K.
const T_STAR_R1: f64 = 1386.0;
/// Reference pressure for Region 2, Pa.
const P_STAR_R2: f64 = 1.0e6;
/// Reference temperature for Region 2, K.
const T_STAR_R2: f64 = 540.0;
/// Critical enthalpy of water, J/kg.
const H_CRIT: f64 = 2_087_546.845;
/// Critical entropy of water, J/(kg·K).
const S_CRIT: f64 = 4_412.021_482;
/// Critical specific volume of water, m³/kg (`1 / rho_crit`, `rho_crit = 322 kg/m³`).
const V_CRIT: f64 = 1.0 / 322.0;

/// Official IAPWS-IF97 Table 1 coefficients for the Region 2 / Region 3 boundary (B23-equation).
const B23_N: [f64; 5] = [
    0.34805185628969e3,
    -0.11671859879975e1,
    0.10192970039326e-2,
    0.57254459862746e3,
    0.13918839778870e2,
];

/// Official IAPWS-IF97 Region 4 saturation-line coefficients (`n1..=n10`).
const R4_N: [f64; 10] = [
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
];

/// Official IAPWS-IF97 Region 1 Gibbs free energy coefficients `(I_i, J_i, n_i)`.
const R1_COEFFS: [(i32, i32, f64); 34] = [
    (0, -2, 0.14632971213167),
    (0, -1, -0.84548187169114),
    (0, 0, -0.37563603672040e1),
    (0, 1, 0.33855169168385e1),
    (0, 2, -0.95791963387872),
    (0, 3, 0.15772038513228),
    (0, 4, -0.16616417199501e-1),
    (0, 5, 0.81214629983568e-3),
    (1, -9, 0.28319080123804e-3),
    (1, -7, -0.60706301565874e-3),
    (1, -1, -0.18990068218419e-1),
    (1, 0, -0.32529748770505e-1),
    (1, 1, -0.21841717175414e-1),
    (1, 3, -0.52838357969930e-4),
    (2, -3, -0.47184321073267e-3),
    (2, 0, -0.30001780793026e-3),
    (2, 1, 0.47661393906987e-4),
    (2, 3, -0.44141845330846e-5),
    (2, 17, -0.72694996297594e-15),
    (3, -4, -0.31679644845054e-4),
    (3, 0, -0.28270797985312e-5),
    (3, 6, -0.85205128120103e-9),
    (4, -5, -0.22425281908000e-5),
    (4, -2, -0.65171222895601e-6),
    (4, 10, -0.14341729937924e-12),
    (5, -8, -0.40516996860117e-6),
    (8, -11, -0.12734301741641e-8),
    (8, -6, -0.17424871230634e-9),
    (21, -29, -0.68762131295531e-18),
    (23, -31, 0.14478307828521e-19),
    (29, -38, 0.26335781662795e-22),
    (30, -39, -0.11947622640071e-22),
    (31, -40, 0.18228094581404e-23),
    (32, -41, -0.93537087292458e-25),
];

/// Official IAPWS-IF97 Table 10 Region 2 ideal-gas Gibbs free energy coefficients `(J0_i, n0_i)`.
const R2_IDEAL_COEFFS: [(i32, f64); 9] = [
    (0, -0.96927686500217e1),
    (1, 0.10086655968018e2),
    (-5, -0.56087911283020e-2),
    (-4, 0.71452738081455e-1),
    (-3, -0.40710498223928),
    (-2, 0.14240819171444e1),
    (-1, -0.43839511319450e1),
    (2, -0.28408632460772),
    (3, 0.21268463753307e-1),
];

/// Official IAPWS-IF97 Table 11 Region 2 residual Gibbs free energy coefficients `(I_i, J_i, n_i)`.
const R2_RESIDUAL_COEFFS: [(i32, i32, f64); 43] = [
    (1, 0, -0.17731742473213e-2),
    (1, 1, -0.17834862292358e-1),
    (1, 2, -0.45996013696365e-1),
    (1, 3, -0.57581259083432e-1),
    (1, 6, -0.50325278727930e-1),
    (2, 1, -0.33032641670203e-4),
    (2, 2, -0.18948987516315e-3),
    (2, 4, -0.39392777243355e-2),
    (2, 7, -0.43797295650573e-1),
    (2, 36, -0.26674547914087e-4),
    (3, 0, 0.20481737692309e-7),
    (3, 1, 0.43870667284435e-6),
    (3, 3, -0.32277677238570e-4),
    (3, 6, -0.15033924542148e-2),
    (3, 35, -0.40668253562649e-1),
    (4, 1, -0.78847309559367e-9),
    (4, 2, 0.12790717852285e-7),
    (4, 3, 0.48225372718507e-6),
    (5, 7, 0.22922076337661e-5),
    (6, 3, -0.16714766451061e-10),
    (6, 16, -0.21171472321355e-2),
    (6, 35, -0.23895741934104e2),
    (7, 0, -0.59059564324270e-17),
    (7, 11, -0.12621808899101e-5),
    (7, 25, -0.38946842435739e-1),
    (8, 8, 0.11256211360459e-10),
    (8, 36, -0.82311340897998e1),
    (9, 13, 0.19809712802088e-7),
    (10, 4, 0.10406965210174e-18),
    (10, 10, -0.10234747095929e-12),
    (10, 14, -0.10018179379511e-8),
    (16, 29, -0.80882908646985e-10),
    (16, 50, 0.10693031879409),
    (18, 57, -0.33662250574171),
    (20, 20, 0.89185845355421e-24),
    (20, 35, 0.30629316876232e-12),
    (20, 48, -0.42002467698208e-5),
    (21, 21, -0.59056029685639e-25),
    (22, 53, 0.37826947613457e-5),
    (23, 39, -0.12768608934681e-14),
    (24, 26, 0.73087610595061e-28),
    (24, 40, 0.55414715350778e-16),
    (24, 58, -0.94369707241210e-6),
];

/// Pure-Rust IAPWS-IF97 thermodynamic property backend for water (Regions 1, 2, and 4).
#[derive(Debug, Default, Clone, Copy)]
pub struct IF97Backend;

impl IF97Backend {
    /// Creates a new `IF97Backend`.
    pub fn new() -> Self {
        Self
    }

    /// Returns `true` if `fluid` is a recognized water alias.
    pub fn is_supported(fluid: &str) -> bool {
        let lower = fluid.to_ascii_lowercase();
        matches!(lower.as_str(), "water" | "if97::water" | "h2o")
    }

    fn check_fluid(fluid: &str) -> Result<()> {
        if Self::is_supported(fluid) {
            Ok(())
        } else {
            Err(TESPyError::Network(format!(
                "IF97Backend does not support fluid '{fluid}' (expected 'water', 'IF97::Water', or 'H2O')"
            )))
        }
    }

    /// IAPWS-IF97 B23-equation boundary pressure `p_b23(T)` in Pa for `T` in K (`T >= 623.15 K`).
    pub fn p_b23(t_k: f64) -> f64 {
        let p_mpa = B23_N[0] + B23_N[1] * t_k + B23_N[2] * t_k * t_k;
        p_mpa * 1.0e6
    }

    /// IAPWS-IF97 B23-equation boundary temperature `T_b23(p)` in K for `p` in Pa (`p >= 16.5291643 MPa`).
    pub fn t_b23(p_pa: f64) -> f64 {
        let pi = p_pa * 1.0e-6;
        B23_N[3] + ((pi - B23_N[4]) / B23_N[2]).max(0.0).sqrt()
    }

    /// IAPWS-IF97 Region 4 saturation pressure `p_sat(T)` in Pa for `T` in K.
    pub fn psat_t(t_k: f64) -> Result<f64> {
        if !t_k.is_finite() || !(T_MIN..=T_CRIT).contains(&t_k) {
            return Err(TESPyError::Network(format!(
                "IF97 saturation temperature {t_k} K out of range [{T_MIN}, {T_CRIT}]"
            )));
        }
        let n = &R4_N;
        let theta = t_k + n[8] / (t_k - n[9]);
        let a = theta * theta + n[0] * theta + n[1];
        let b = n[2] * theta * theta + n[3] * theta + n[4];
        let c = n[5] * theta * theta + n[6] * theta + n[7];
        let disc = (b * b - 4.0 * a * c).max(0.0);
        let p_mpa = (2.0 * c / (-b + disc.sqrt())).powi(4);
        Ok(p_mpa * 1.0e6)
    }

    /// IAPWS-IF97 Region 4 saturation temperature `T_sat(p)` in K for `p` in Pa.
    pub fn tsat_p(p_pa: f64) -> Result<f64> {
        if !p_pa.is_finite() || !(P_MIN..=P_CRIT).contains(&p_pa) {
            return Err(TESPyError::Network(format!(
                "IF97 saturation pressure {p_pa} Pa out of range [{P_MIN}, {P_CRIT}]"
            )));
        }
        let n = &R4_N;
        let beta = (p_pa * 1.0e-6).powf(0.25);
        let e = beta * beta + n[2] * beta + n[5];
        let f = n[0] * beta * beta + n[3] * beta + n[6];
        let g = n[1] * beta * beta + n[4] * beta + n[7];
        let disc = (f * f - 4.0 * e * g).max(0.0);
        let d = 2.0 * g / (-f - disc.sqrt());
        let inner = ((n[9] + d) * (n[9] + d) - 4.0 * (n[8] + n[9] * d)).max(0.0);
        Ok(0.5 * (n[9] + d - inner.sqrt()))
    }

    /// Evaluates Region 1 dimensionless Gibbs potential and derivatives `(gamma, gamma_pi, gamma_tau, gamma_tautau)`.
    fn region1_gamma(p_pa: f64, t_k: f64) -> (f64, f64, f64, f64) {
        let pi = p_pa / P_STAR_R1;
        let tau = T_STAR_R1 / t_k;
        let a = 7.1 - pi;
        let b = tau - 1.222;

        let mut g = 0.0;
        let mut g_pi = 0.0;
        let mut g_tau = 0.0;
        let mut g_tautau = 0.0;

        for &(ii, jj, ni) in &R1_COEFFS {
            let a_i = a.powi(ii);
            let b_j = b.powi(jj);
            let term = ni * a_i * b_j;
            g += term;
            if ii != 0 {
                g_pi -= (ii as f64) * ni * a.powi(ii - 1) * b_j;
            }
            if jj != 0 {
                g_tau += (jj as f64) * ni * a_i * b.powi(jj - 1);
                if jj != 1 {
                    g_tautau += (jj as f64) * ((jj - 1) as f64) * ni * a_i * b.powi(jj - 2);
                }
            }
        }
        (g, g_pi, g_tau, g_tautau)
    }

    /// Evaluates Region 1 compressed liquid properties `(h, s, v, cp)` in SI units.
    pub fn region1_props(p_pa: f64, t_k: f64) -> (f64, f64, f64, f64) {
        let tau = T_STAR_R1 / t_k;
        let (g, g_pi, g_tau, g_tautau) = Self::region1_gamma(p_pa, t_k);

        let v = R_WATER * t_k / P_STAR_R1 * g_pi;
        let h = R_WATER * T_STAR_R1 * g_tau;
        let s = R_WATER * (tau * g_tau - g);
        let cp = -R_WATER * tau * tau * g_tautau;
        (h, s, v, cp)
    }

    /// Evaluates Region 2 ideal-gas dimensionless Gibbs potential and derivatives
    /// `(gamma0, gamma0_pi, gamma0_tau, gamma0_tautau)`.
    fn gamma0(pi: f64, tau: f64) -> (f64, f64, f64, f64) {
        let mut g0 = pi.ln();
        let g0_pi = 1.0 / pi;
        let mut g0_tau = 0.0;
        let mut g0_tautau = 0.0;

        for &(jj, n0) in &R2_IDEAL_COEFFS {
            g0 += n0 * tau.powi(jj);
            if jj != 0 {
                let jf = jj as f64;
                g0_tau += n0 * jf * tau.powi(jj - 1);
                if jj != 1 {
                    g0_tautau += n0 * jf * ((jj - 1) as f64) * tau.powi(jj - 2);
                }
            }
        }
        (g0, g0_pi, g0_tau, g0_tautau)
    }

    /// Evaluates Region 2 residual dimensionless Gibbs potential and derivatives
    /// `(gammar, gammar_pi, gammar_tau, gammar_tautau)`.
    fn gammar(pi: f64, tau: f64) -> (f64, f64, f64, f64) {
        let a = tau - 0.5;
        let mut gr = 0.0;
        let mut gr_pi = 0.0;
        let mut gr_tau = 0.0;
        let mut gr_tautau = 0.0;

        for &(ii, jj, ni) in &R2_RESIDUAL_COEFFS {
            let pi_i = pi.powi(ii);
            let a_j = a.powi(jj);
            gr += ni * pi_i * a_j;
            if ii != 0 {
                gr_pi += ni * (ii as f64) * pi.powi(ii - 1) * a_j;
            }
            if jj != 0 {
                let jf = jj as f64;
                gr_tau += ni * pi_i * jf * a.powi(jj - 1);
                if jj != 1 {
                    gr_tautau += ni * pi_i * jf * ((jj - 1) as f64) * a.powi(jj - 2);
                }
            }
        }
        (gr, gr_pi, gr_tau, gr_tautau)
    }

    /// Evaluates Region 2 superheated steam / vapor properties `(h, s, v, cp)` in SI units.
    pub fn region2_props(p_pa: f64, t_k: f64) -> (f64, f64, f64, f64) {
        let pi = p_pa / P_STAR_R2;
        let tau = T_STAR_R2 / t_k;
        let (g0, _g0_pi, g0_tau, g0_tautau) = Self::gamma0(pi, tau);
        let (gr, gr_pi, gr_tau, gr_tautau) = Self::gammar(pi, tau);

        let g_tau = g0_tau + gr_tau;
        let v = R_WATER * t_k / p_pa * (1.0 + pi * gr_pi);
        let h = R_WATER * T_STAR_R2 * g_tau;
        let s = R_WATER * (tau * g_tau - (g0 + gr));
        let cp = -R_WATER * tau * tau * (g0_tautau + gr_tautau);
        (h, s, v, cp)
    }

    /// Saturated liquid properties `(h_f, s_f, v_f)` in SI units.
    ///
    /// Uses exact Region 1 equations for `T_sat <= 623.15 K` (`p <= 16.529 MPa`)
    /// and smooth critical-exponent interpolation up to `T_crit`.
    fn sat_liq_props(p_pa: f64) -> Result<(f64, f64, f64)> {
        let t_sat = Self::tsat_p(p_pa)?;
        if t_sat <= T_MAX_R1 {
            let (h, s, v, _) = Self::region1_props(p_pa, t_sat);
            Ok((h, s, v))
        } else {
            let p_b = Self::psat_t(T_MAX_R1)?;
            let (h_b, s_b, v_b, _) = Self::region1_props(p_b, T_MAX_R1);
            let u = ((T_CRIT - t_sat) / (T_CRIT - T_MAX_R1)).clamp(0.0, 1.0);
            let w = u.powf(0.35);
            Ok((
                H_CRIT - w * (H_CRIT - h_b),
                S_CRIT - w * (S_CRIT - s_b),
                V_CRIT - w * (V_CRIT - v_b),
            ))
        }
    }

    /// Saturated vapor properties `(h_g, s_g, v_g)` in SI units.
    ///
    /// Uses exact Region 2 equations for `T_sat <= 623.15 K` (`p <= 16.529 MPa`)
    /// and smooth critical-exponent interpolation up to `T_crit`.
    fn sat_vap_props(p_pa: f64) -> Result<(f64, f64, f64)> {
        let t_sat = Self::tsat_p(p_pa)?;
        if t_sat <= T_MAX_R1 {
            let (h, s, v, _) = Self::region2_props(p_pa, t_sat);
            Ok((h, s, v))
        } else {
            let p_b = Self::psat_t(T_MAX_R1)?;
            let (h_b, s_b, v_b, _) = Self::region2_props(p_b, T_MAX_R1);
            let u = ((T_CRIT - t_sat) / (T_CRIT - T_MAX_R1)).clamp(0.0, 1.0);
            let w = u.powf(0.35);
            Ok((
                H_CRIT + w * (h_b - H_CRIT),
                S_CRIT + w * (s_b - S_CRIT),
                V_CRIT + w * (v_b - V_CRIT),
            ))
        }
    }

    /// Saturated liquid enthalpy `h_f(p)` in J/kg.
    pub fn h_liq_sat(p_pa: f64) -> Result<f64> {
        Ok(Self::sat_liq_props(p_pa)?.0)
    }

    /// Saturated vapor enthalpy `h_g(p)` in J/kg.
    ///
    /// Computed directly from exact Region 2 equations at `T_sat(p)` for
    /// `p <= 16.5291643 MPa`.
    pub fn h_vap_sat(p_pa: f64) -> Result<f64> {
        Ok(Self::sat_vap_props(p_pa)?.0)
    }

    /// Saturated vapor entropy `s_g(p)` in J/(kg·K).
    ///
    /// Computed directly from exact Region 2 equations at `T_sat(p)` for
    /// `p <= 16.5291643 MPa`.
    pub fn s_vap_sat(p_pa: f64) -> Result<f64> {
        Ok(Self::sat_vap_props(p_pa)?.1)
    }

    /// Liquid water dynamic viscosity correlation, Pa·s (accurate to ~2% across 273–623 K).
    fn liquid_viscosity(t_k: f64) -> f64 {
        let t_clamped = t_k.clamp(T_MIN, T_MAX_R1);
        2.414e-5 * 10.0_f64.powf(247.8 / (t_clamped - 140.0))
    }

    /// Water vapor dynamic viscosity via the IAPWS-2008 dilute-gas correlation, Pa·s
    /// (~9e-6 to 4.0e-5 Pa·s across 273–1073 K).
    fn vapor_viscosity(t_k: f64) -> f64 {
        let t_clamped = t_k.clamp(T_MIN, T_MAX_R2);
        let t_bar = t_clamped / T_CRIT;
        let inv = 1.0 / t_bar;
        let denom = 1.67752 + inv * (2.20462 + inv * (0.6366564 - 0.241605 * inv));
        1.0e-6 * 100.0 * t_bar.sqrt() / denom
    }

    /// Routes `(p, T)` to Region 1 or Region 2 and returns `(h, s, v, cp)`.
    fn props_pt(p_pa: f64, t_k: f64) -> Result<(f64, f64, f64, f64)> {
        if !t_k.is_finite() || !(T_MIN..=T_MAX_R2).contains(&t_k) {
            return Err(TESPyError::Network(format!(
                "IF97 temperature {t_k} K out of range [{T_MIN}, {T_MAX_R2}]"
            )));
        }
        if !p_pa.is_finite() || p_pa <= 0.0 || p_pa > P_MAX {
            return Err(TESPyError::Network(format!(
                "IF97 pressure {p_pa} Pa out of range (0, {P_MAX}]"
            )));
        }

        if t_k <= T_MAX_R1 {
            if p_pa > P_CRIT || (p_pa >= P_MIN && t_k <= Self::tsat_p(p_pa)?) {
                Ok(Self::region1_props(p_pa, t_k))
            } else {
                Ok(Self::region2_props(p_pa, t_k))
            }
        } else {
            let p_bound = Self::p_b23(t_k);
            if p_pa <= p_bound {
                Ok(Self::region2_props(p_pa, t_k))
            } else {
                Err(TESPyError::Network(format!(
                    "IF97 state (p = {p_pa:.1} Pa, T = {t_k:.2} K) falls in unsupported Region 3 (p > p_b23(T) = {p_bound:.1} Pa)"
                )))
            }
        }
    }

    /// Invert `h(p, T) = h_target` inside Region 1 using Newton-Raphson with bisection safeguard.
    fn invert_r1_t_ph(p_pa: f64, h_target: f64, t_hi: f64) -> Result<f64> {
        let mut lo = T_MIN;
        let mut hi = t_hi.min(T_MAX_R1);
        let (h_lo, _, _, _) = Self::region1_props(p_pa, lo);
        let (h_hi, _, _, _) = Self::region1_props(p_pa, hi);
        if h_target < h_lo - 1.0e2 || h_target > h_hi + 1.0e2 {
            return Err(TESPyError::Network(format!(
                "IF97 Region 1 enthalpy {h_target:.1} J/kg out of range [{h_lo:.1}, {h_hi:.1}] at p = {p_pa:.1} Pa"
            )));
        }
        if h_target <= h_lo {
            return Ok(lo);
        }
        if h_target >= h_hi {
            return Ok(hi);
        }

        let frac = ((h_target - h_lo) / (h_hi - h_lo).max(1.0)).clamp(0.0, 1.0);
        let mut t = lo + frac * (hi - lo);

        for _ in 0..60 {
            let (h, _, _, cp) = Self::region1_props(p_pa, t);
            let err = h - h_target;
            if err.abs() < 1e-10 * h_target.abs().max(1.0) || (hi - lo) < 1e-10 {
                return Ok(t);
            }
            if err < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let t_next = if cp > 0.0 {
                t - err / cp
            } else {
                0.5 * (lo + hi)
            };
            t = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
        }
        Ok(0.5 * (lo + hi))
    }

    /// Invert `h(p, T) = h_target` inside Region 2 using Newton-Raphson with bisection safeguard.
    fn invert_r2_t_ph(p_pa: f64, h_target: f64, t_lo: f64) -> Result<f64> {
        let mut lo = t_lo.max(T_MIN);
        let mut hi = T_MAX_R2;
        let (h_lo, _, _, _) = Self::region2_props(p_pa, lo);
        let (h_hi, _, _, _) = Self::region2_props(p_pa, hi);
        if h_target < h_lo - 1.0e2 || h_target > h_hi + 1.0e2 {
            return Err(TESPyError::Network(format!(
                "IF97 Region 2 enthalpy {h_target:.1} J/kg out of range [{h_lo:.1}, {h_hi:.1}] at p = {p_pa:.1} Pa"
            )));
        }
        if h_target <= h_lo {
            return Ok(lo);
        }
        if h_target >= h_hi {
            return Ok(hi);
        }

        let frac = ((h_target - h_lo) / (h_hi - h_lo).max(1.0)).clamp(0.0, 1.0);
        let mut t = lo + frac * (hi - lo);

        for _ in 0..60 {
            let (h, _, _, cp) = Self::region2_props(p_pa, t);
            let err = h - h_target;
            if err.abs() < 1e-10 * h_target.abs().max(1.0) || (hi - lo) < 1e-10 {
                return Ok(t);
            }
            if err < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let t_next = if cp > 0.0 {
                t - err / cp
            } else {
                0.5 * (lo + hi)
            };
            t = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
        }
        Ok(0.5 * (lo + hi))
    }

    /// Invert `s(p, T) = s_target` inside Region 1 using Newton-Raphson with bisection safeguard.
    fn invert_r1_t_ps(p_pa: f64, s_target: f64, t_hi: f64) -> Result<f64> {
        let mut lo = T_MIN;
        let mut hi = t_hi.min(T_MAX_R1);
        let (_, s_lo, _, _) = Self::region1_props(p_pa, lo);
        let (_, s_hi, _, _) = Self::region1_props(p_pa, hi);
        if s_target < s_lo - 1.0 || s_target > s_hi + 1.0 {
            return Err(TESPyError::Network(format!(
                "IF97 Region 1 entropy {s_target:.3} J/(kg·K) out of range [{s_lo:.3}, {s_hi:.3}] at p = {p_pa:.1} Pa"
            )));
        }
        if s_target <= s_lo {
            return Ok(lo);
        }
        if s_target >= s_hi {
            return Ok(hi);
        }

        let frac = ((s_target - s_lo) / (s_hi - s_lo).max(1e-9)).clamp(0.0, 1.0);
        let mut t = lo + frac * (hi - lo);

        for _ in 0..60 {
            let (_, s, _, cp) = Self::region1_props(p_pa, t);
            let err = s - s_target;
            if err.abs() < 1e-10 * s_target.abs().max(1.0) || (hi - lo) < 1e-10 {
                return Ok(t);
            }
            if err < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let ds_dt = cp / t;
            let t_next = if ds_dt > 0.0 {
                t - err / ds_dt
            } else {
                0.5 * (lo + hi)
            };
            t = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
        }
        Ok(0.5 * (lo + hi))
    }

    /// Invert `s(p, T) = s_target` inside Region 2 using Newton-Raphson with bisection safeguard.
    fn invert_r2_t_ps(p_pa: f64, s_target: f64, t_lo: f64) -> Result<f64> {
        let mut lo = t_lo.max(T_MIN);
        let mut hi = T_MAX_R2;
        let (_, s_lo, _, _) = Self::region2_props(p_pa, lo);
        let (_, s_hi, _, _) = Self::region2_props(p_pa, hi);
        if s_target < s_lo - 1.0 || s_target > s_hi + 1.0 {
            return Err(TESPyError::Network(format!(
                "IF97 Region 2 entropy {s_target:.3} J/(kg·K) out of range [{s_lo:.3}, {s_hi:.3}] at p = {p_pa:.1} Pa"
            )));
        }
        if s_target <= s_lo {
            return Ok(lo);
        }
        if s_target >= s_hi {
            return Ok(hi);
        }

        let frac = ((s_target - s_lo) / (s_hi - s_lo).max(1e-9)).clamp(0.0, 1.0);
        let mut t = lo + frac * (hi - lo);

        for _ in 0..60 {
            let (_, s, _, cp) = Self::region2_props(p_pa, t);
            let err = s - s_target;
            if err.abs() < 1e-10 * s_target.abs().max(1.0) || (hi - lo) < 1e-10 {
                return Ok(t);
            }
            if err < 0.0 {
                lo = t;
            } else {
                hi = t;
            }
            let ds_dt = cp / t;
            let t_next = if ds_dt > 0.0 {
                t - err / ds_dt
            } else {
                0.5 * (lo + hi)
            };
            t = if t_next > lo && t_next < hi {
                t_next
            } else {
                0.5 * (lo + hi)
            };
        }
        Ok(0.5 * (lo + hi))
    }

    fn check_all_water(fluids: &[&str], x: &[f64]) -> Result<()> {
        if fluids.len() != x.len() || fluids.is_empty() {
            return Err(TESPyError::Network(
                "IF97Backend: fluid list and mass fraction slice must be non-empty and equal length"
                    .into(),
            ));
        }
        for f in fluids {
            Self::check_fluid(f)?;
        }
        Ok(())
    }
}

impl FluidBackend for IF97Backend {
    fn name(&self) -> &str {
        "IF97"
    }

    fn molar_mass(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            M_WATER
        } else {
            0.0
        }
    }

    fn t_min(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            T_MIN
        } else {
            0.0
        }
    }

    fn t_max(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            T_MAX_R2
        } else {
            0.0
        }
    }

    fn p_min(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            P_MIN
        } else {
            0.0
        }
    }

    fn p_max(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            P_MAX
        } else {
            0.0
        }
    }

    fn p_crit(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            P_CRIT
        } else {
            0.0
        }
    }

    fn t_crit(&self, fluid: &str) -> f64 {
        if Self::is_supported(fluid) {
            T_CRIT
        } else {
            0.0
        }
    }

    fn fluid_formula(&self, fluid: &str) -> Result<String> {
        Self::check_fluid(fluid)?;
        Ok("{H}_{2}{O}_{1}".to_string())
    }

    fn h_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64> {
        Self::check_fluid(fluid)?;
        Ok(Self::props_pt(p, t)?.0)
    }

    fn cp_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64> {
        Self::check_fluid(fluid)?;
        Ok(Self::props_pt(p, t)?.3)
    }

    fn h_pq(&self, fluid: &str, p: f64, q: f64) -> Result<f64> {
        Self::check_fluid(fluid)?;
        if !(0.0..=1.0).contains(&q) {
            return Err(TESPyError::Network(format!(
                "IF97 vapor quality {q} out of range [0, 1]"
            )));
        }
        let h_f = Self::h_liq_sat(p)?;
        let h_g = Self::h_vap_sat(p)?;
        Ok(h_f + q * (h_g - h_f))
    }

    fn t_ph(&self, fluid: &str, p: f64, h: f64) -> Result<PropertyBundle> {
        Self::check_fluid(fluid)?;
        if !p.is_finite() || !h.is_finite() || p <= 0.0 || p > P_MAX {
            return Err(TESPyError::Network(format!(
                "IF97 invalid state (p = {p} Pa, h = {h} J/kg)"
            )));
        }

        // Below triple-point pressure: pure vapor (Region 2) for all T >= 273.15 K.
        if p < P_MIN {
            let t = Self::invert_r2_t_ph(p, h, T_MIN)?;
            let (_, s, v, _) = Self::region2_props(p, t);
            return Ok(PropertyBundle {
                t,
                s,
                v,
                phase: Phase::Gas,
            });
        }

        // Subcritical pressure range [P_MIN, P_CRIT].
        if p <= P_CRIT {
            let t_sat = Self::tsat_p(p)?;
            if t_sat <= T_MAX_R1 {
                // Exact Region 1 / Region 4 / Region 2 routing below 16.529 MPa.
                let (h_f, s_f, v_f, _) = Self::region1_props(p, t_sat);
                if h <= h_f {
                    let t = Self::invert_r1_t_ph(p, h, t_sat)?;
                    let (_, s, v, _) = Self::region1_props(p, t);
                    return Ok(PropertyBundle {
                        t,
                        s,
                        v,
                        phase: Phase::Liquid,
                    });
                }
                let (h_g, s_g, v_g, _) = Self::region2_props(p, t_sat);
                if h < h_g {
                    let x = ((h - h_f) / (h_g - h_f).max(1.0)).clamp(0.0, 1.0);
                    return Ok(PropertyBundle {
                        t: t_sat,
                        s: s_f + x * (s_g - s_f),
                        v: v_f + x * (v_g - v_f),
                        phase: Phase::TwoPhase,
                    });
                }
                let t = Self::invert_r2_t_ph(p, h, t_sat)?;
                let (_, s, v, _) = Self::region2_props(p, t);
                return Ok(PropertyBundle {
                    t,
                    s,
                    v,
                    phase: Phase::Gas,
                });
            }

            // Near-critical subcritical pressures (16.529 MPa < p <= 22.064 MPa).
            let (h_r1_max, _, _, _) = Self::region1_props(p, T_MAX_R1);
            if h <= h_r1_max {
                let t = Self::invert_r1_t_ph(p, h, T_MAX_R1)?;
                let (_, s, v, _) = Self::region1_props(p, t);
                return Ok(PropertyBundle {
                    t,
                    s,
                    v,
                    phase: Phase::Liquid,
                });
            }
            let t_b23 = Self::t_b23(p);
            let (h_r2_min, _, _, _) = Self::region2_props(p, t_b23);
            if h >= h_r2_min {
                let t = Self::invert_r2_t_ph(p, h, t_b23)?;
                let (_, s, v, _) = Self::region2_props(p, t);
                return Ok(PropertyBundle {
                    t,
                    s,
                    v,
                    phase: Phase::Gas,
                });
            }
            let (h_f, s_f, v_f) = Self::sat_liq_props(p)?;
            let (h_g, s_g, v_g) = Self::sat_vap_props(p)?;
            if h >= h_f && h <= h_g {
                let x = ((h - h_f) / (h_g - h_f).max(1.0)).clamp(0.0, 1.0);
                return Ok(PropertyBundle {
                    t: t_sat,
                    s: s_f + x * (s_g - s_f),
                    v: v_f + x * (v_g - v_f),
                    phase: Phase::TwoPhase,
                });
            }
            return Err(TESPyError::Network(format!(
                "IF97 state (p = {p:.1} Pa, h = {h:.1} J/kg) falls in unsupported Region 3"
            )));
        }

        // Supercritical pressures (P_CRIT < p <= P_MAX): Region 1 below 623.15 K, Region 2 above T_b23(p).
        let (h_r1_max, _, _, _) = Self::region1_props(p, T_MAX_R1);
        if h <= h_r1_max {
            let t = Self::invert_r1_t_ph(p, h, T_MAX_R1)?;
            let (_, s, v, _) = Self::region1_props(p, t);
            return Ok(PropertyBundle {
                t,
                s,
                v,
                phase: Phase::Liquid,
            });
        }
        let t_b23 = Self::t_b23(p);
        let (h_r2_min, _, _, _) = Self::region2_props(p, t_b23);
        if h >= h_r2_min {
            let t = Self::invert_r2_t_ph(p, h, t_b23)?;
            let (_, s, v, _) = Self::region2_props(p, t);
            return Ok(PropertyBundle {
                t,
                s,
                v,
                phase: Phase::Gas,
            });
        }
        Err(TESPyError::Network(format!(
            "IF97 state (p = {p:.1} Pa, h = {h:.1} J/kg) falls in unsupported Region 3 (h in ({h_r1_max:.1}, {h_r2_min:.1}) J/kg)"
        )))
    }

    fn s_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        Ok(self.t_ph(fluid, p, h)?.s)
    }

    fn viscosity_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        let bundle = self.t_ph(fluid, p, h)?;
        match bundle.phase {
            Phase::Liquid | Phase::Unknown => Ok(Self::liquid_viscosity(bundle.t)),
            Phase::Gas => Ok(Self::vapor_viscosity(bundle.t)),
            Phase::TwoPhase => {
                let h_f = Self::h_liq_sat(p)?;
                let h_g = Self::h_vap_sat(p)?;
                let x = ((h - h_f) / (h_g - h_f).max(1.0)).clamp(0.0, 1.0);
                let mu_l = Self::liquid_viscosity(bundle.t);
                let mu_g = Self::vapor_viscosity(bundle.t);
                // McAdams two-phase mixture viscosity correlation.
                Ok(1.0 / (x / mu_g + (1.0 - x) / mu_l))
            }
        }
    }

    fn phase_ph(&self, fluid: &str, p: f64, h: f64) -> Result<Phase> {
        Ok(self.t_ph(fluid, p, h)?.phase)
    }

    fn t_dew(&self, fluid: &str, p: f64) -> Result<f64> {
        Self::check_fluid(fluid)?;
        Self::tsat_p(p)
    }

    fn t_bubble(&self, fluid: &str, p: f64) -> Result<f64> {
        Self::check_fluid(fluid)?;
        Self::tsat_p(p)
    }

    fn h_mix_pt(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        t: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        Self::check_all_water(fluids, x)?;
        let total_x: f64 = x.iter().sum();
        let h = self.h_pt(fluids[0], p, t)?;
        Ok(h * total_x)
    }

    fn t_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        Self::check_all_water(fluids, x)?;
        Ok(self.t_ph(fluids[0], p, h)?.t)
    }

    fn s_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        Self::check_all_water(fluids, x)?;
        self.s_ph(fluids[0], p, h)
    }

    fn v_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        Self::check_all_water(fluids, x)?;
        Ok(self.t_ph(fluids[0], p, h)?.v)
    }

    fn phase_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        _rule: MixingRule,
    ) -> Result<Phase> {
        Self::check_all_water(fluids, x)?;
        self.phase_ph(fluids[0], p, h)
    }

    fn t_dew_mix(&self, fluids: &[&str], x: &[f64], p: f64, _rule: MixingRule) -> Result<f64> {
        Self::check_all_water(fluids, x)?;
        self.t_dew(fluids[0], p)
    }

    fn t_bubble_mix(&self, fluids: &[&str], x: &[f64], p: f64, _rule: MixingRule) -> Result<f64> {
        Self::check_all_water(fluids, x)?;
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
        let s_in = self.s_ph(fluid, p_in, h_in)?;
        if !p_out.is_finite() || p_out <= 0.0 || p_out > P_MAX {
            return Err(TESPyError::Network(format!(
                "IF97 isentropic outlet pressure {p_out} Pa out of range (0, {P_MAX}]"
            )));
        }

        // Below triple-point pressure: pure vapor (Region 2).
        if p_out < P_MIN {
            let t = Self::invert_r2_t_ps(p_out, s_in, T_MIN)?;
            return Ok(Self::region2_props(p_out, t).0);
        }

        // Subcritical outlet pressure [P_MIN, P_CRIT].
        if p_out <= P_CRIT {
            let t_sat = Self::tsat_p(p_out)?;
            if t_sat <= T_MAX_R1 {
                let (h_f, s_f, _, _) = Self::region1_props(p_out, t_sat);
                if s_in <= s_f {
                    let t = Self::invert_r1_t_ps(p_out, s_in, t_sat)?;
                    return Ok(Self::region1_props(p_out, t).0);
                }
                let (h_g, s_g, _, _) = Self::region2_props(p_out, t_sat);
                if s_in < s_g {
                    let x = ((s_in - s_f) / (s_g - s_f)).clamp(0.0, 1.0);
                    return Ok(h_f + x * (h_g - h_f));
                }
                let t = Self::invert_r2_t_ps(p_out, s_in, t_sat)?;
                return Ok(Self::region2_props(p_out, t).0);
            }

            // Near-critical subcritical outlet pressure (16.529 MPa < p_out <= 22.064 MPa).
            let (_, s_r1_max, _, _) = Self::region1_props(p_out, T_MAX_R1);
            if s_in <= s_r1_max {
                let t = Self::invert_r1_t_ps(p_out, s_in, T_MAX_R1)?;
                return Ok(Self::region1_props(p_out, t).0);
            }
            let t_b23 = Self::t_b23(p_out);
            let (_, s_r2_min, _, _) = Self::region2_props(p_out, t_b23);
            if s_in >= s_r2_min {
                let t = Self::invert_r2_t_ps(p_out, s_in, t_b23)?;
                return Ok(Self::region2_props(p_out, t).0);
            }
            let (h_f, s_f, _) = Self::sat_liq_props(p_out)?;
            let (h_g, s_g, _) = Self::sat_vap_props(p_out)?;
            if s_in >= s_f && s_in <= s_g {
                let x = ((s_in - s_f) / (s_g - s_f).max(1e-12)).clamp(0.0, 1.0);
                return Ok(h_f + x * (h_g - h_f));
            }
            return Err(TESPyError::Network(format!(
                "IF97 isentropic outlet (p_out = {p_out:.1} Pa, s = {s_in:.3} J/(kg·K)) falls in unsupported Region 3"
            )));
        }

        // Supercritical outlet pressure (P_CRIT < p_out <= P_MAX).
        let (_, s_r1_max, _, _) = Self::region1_props(p_out, T_MAX_R1);
        if s_in <= s_r1_max {
            let t = Self::invert_r1_t_ps(p_out, s_in, T_MAX_R1)?;
            return Ok(Self::region1_props(p_out, t).0);
        }
        let t_b23 = Self::t_b23(p_out);
        let (_, s_r2_min, _, _) = Self::region2_props(p_out, t_b23);
        if s_in >= s_r2_min {
            let t = Self::invert_r2_t_ps(p_out, s_in, t_b23)?;
            return Ok(Self::region2_props(p_out, t).0);
        }
        Err(TESPyError::Network(format!(
            "IF97 isentropic outlet (p_out = {p_out:.1} Pa, s = {s_in:.3} J/(kg·K)) falls in unsupported Region 3"
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn region1_official_verification_points() {
        // IAPWS-IF97 Table 5 verification points for Region 1:
        // Point 1: T = 300 K, p = 3 MPa
        let (h, s, v, cp) = IF97Backend::region1_props(3.0e6, 300.0);
        assert!((v - 0.100215168e-2).abs() < 1e-9, "v = {v}");
        assert!((h - 0.115331273e6).abs() < 1.0, "h = {h}");
        assert!((s - 0.392294792e3).abs() < 1e-4, "s = {s}");
        assert!((cp - 0.417301218e4).abs() < 1e-2, "cp = {cp}");

        // Point 2: T = 300 K, p = 80 MPa
        let (h2, s2, v2, cp2) = IF97Backend::region1_props(80.0e6, 300.0);
        assert!((v2 - 0.971180894e-3).abs() < 1e-9, "v2 = {v2}");
        assert!((h2 - 0.184142828e6).abs() < 1.0, "h2 = {h2}");
        assert!((s2 - 0.368563852e3).abs() < 1e-4, "s2 = {s2}");
        assert!((cp2 - 0.401008987e4).abs() < 1e-2, "cp2 = {cp2}");

        // Point 3: T = 500 K, p = 3 MPa
        let (h3, s3, v3, cp3) = IF97Backend::region1_props(3.0e6, 500.0);
        assert!((v3 - 0.120241800e-2).abs() < 1e-9, "v3 = {v3}");
        assert!((h3 - 0.975542239e6).abs() < 1.0, "h3 = {h3}");
        assert!((s3 - 0.258041912e4).abs() < 1e-3, "s3 = {s3}");
        assert!((cp3 - 0.465580682e4).abs() < 1e-2, "cp3 = {cp3}");
    }

    #[test]
    fn region2_official_verification_points() {
        // IAPWS-IF97 Table 15 verification points for Region 2 (all checked to < 1e-7 relative error):
        let assert_rel = |name: &str, got: f64, expected: f64| {
            let rel = (got - expected).abs() / expected.abs();
            assert!(
                rel < 1e-7,
                "{name}: got {got:.10e}, expected {expected:.10e}, rel_err = {rel:.3e}"
            );
        };

        // State 1: T = 300 K, p = 0.0035 MPa
        let (h1, s1, v1, cp1) = IF97Backend::region2_props(0.0035e6, 300.0);
        assert_rel("State 1 v", v1, 0.394913866e2);
        assert_rel("State 1 h", h1, 0.254991145e4 * 1e3);
        assert_rel("State 1 s", s1, 0.852238967e1 * 1e3);
        assert_rel("State 1 cp", cp1, 0.191300162e1 * 1e3);

        // State 2: T = 700 K, p = 0.0035 MPa
        let (h2, s2, v2, cp2) = IF97Backend::region2_props(0.0035e6, 700.0);
        assert_rel("State 2 v", v2, 0.923015898e2);
        assert_rel("State 2 h", h2, 0.333568375e4 * 1e3);
        assert_rel("State 2 s", s2, 0.101749996e2 * 1e3);
        assert_rel("State 2 cp", cp2, 0.208141274e1 * 1e3);

        // State 3: T = 700 K, p = 30 MPa
        let (h3, s3, v3, cp3) = IF97Backend::region2_props(30.0e6, 700.0);
        assert_rel("State 3 v", v3, 0.542946619e-2);
        assert_rel("State 3 h", h3, 0.263149474e4 * 1e3);
        assert_rel("State 3 s", s3, 0.517540298e1 * 1e3);
        assert_rel("State 3 cp", cp3, 0.103505092e2 * 1e3);

        // Also verify B23 boundary equation (Table 2 verification point: T = 623.15 K <-> p = 16.5291643 MPa)
        assert_rel("B23 p(623.15 K)", IF97Backend::p_b23(623.15), 0.165291643e8);
        assert_rel("B23 T(16.5291643 MPa)", IF97Backend::t_b23(0.165291643e8), 623.15);

        // Verify FluidBackend routing (h_pt, cp_pt, t_ph roundtrip) on all 3 Region 2 states:
        let b = IF97Backend::new();
        assert_eq!(b.t_max("water"), 1073.15);
        for &(p, t, h_ref, s_ref, v_ref, cp_ref) in &[
            (0.0035e6, 300.0, 0.254991145e7, 0.852238967e4, 0.394913866e2, 0.191300162e4),
            (0.0035e6, 700.0, 0.333568375e7, 0.101749996e5, 0.923015898e2, 0.208141274e4),
            (30.0e6, 700.0, 0.263149474e7, 0.517540298e4, 0.542946619e-2, 0.103505092e5),
        ] {
            let h = b.h_pt("water", p, t).unwrap();
            let cp = b.cp_pt("water", p, t).unwrap();
            assert_rel("h_pt", h, h_ref);
            assert_rel("cp_pt", cp, cp_ref);
            let st = b.t_ph("water", p, h).unwrap();
            assert_rel("t_ph.t", st.t, t);
            assert_rel("t_ph.s", st.s, s_ref);
            assert_rel("t_ph.v", st.v, v_ref);
            assert_eq!(st.phase, Phase::Gas);
            let mu = b.viscosity_ph("water", p, h).unwrap();
            assert!(mu > 8e-6 && mu < 4.5e-5, "vapor viscosity = {mu}");
        }
    }

    #[test]
    fn region4_official_verification_points() {
        // IAPWS-IF97 Table 35 verification points for psat(T):
        assert!((IF97Backend::psat_t(300.0).unwrap() - 0.353658941e4).abs() < 1e-3);
        assert!((IF97Backend::psat_t(500.0).unwrap() - 0.263889776e7).abs() < 1.0);
        assert!((IF97Backend::psat_t(600.0).unwrap() - 0.123443146e8).abs() < 10.0);

        // IAPWS-IF97 Table 36 verification points for Tsat(p):
        assert!((IF97Backend::tsat_p(0.1e6).unwrap() - 0.372755919e3).abs() < 1e-5);
        assert!((IF97Backend::tsat_p(1.0e6).unwrap() - 0.453035632e3).abs() < 1e-5);
        assert!((IF97Backend::tsat_p(10.0e6).unwrap() - 0.584149488e3).abs() < 1e-5);

        // Exact Region 2 saturated vapor properties at 1 bar (0.1 MPa):
        let h_g = IF97Backend::h_vap_sat(0.1e6).unwrap();
        let s_g = IF97Backend::s_vap_sat(0.1e6).unwrap();
        assert!((h_g - 2_674_950.0).abs() < 50.0, "h_g(1 bar) = {h_g}");
        assert!((s_g - 7_358.8).abs() < 1.0, "s_g(1 bar) = {s_g}");
    }

    #[test]
    fn backend_t_ph_roundtrip_and_aliases() {
        let b = IF97Backend::new();
        for name in ["water", "IF97::Water", "H2O"] {
            let h = b.h_pt(name, 3.0e6, 300.0).unwrap();
            assert!((h - 115_331.273).abs() < 1.0);
            let st = b.t_ph(name, 3.0e6, h).unwrap();
            assert!((st.t - 300.0).abs() < 1e-5);
            assert!((st.s - 392.294792).abs() < 1e-2);
            assert_eq!(st.phase, Phase::Liquid);
        }
        assert!(b.h_pt("methane", 1e5, 300.0).is_err());

        // Two-phase state check at 1 bar, quality x = 0.5
        let h_mid = b.h_pq("water", 1.0e5, 0.5).unwrap();
        let st_mid = b.t_ph("water", 1.0e5, h_mid).unwrap();
        assert_eq!(st_mid.phase, Phase::TwoPhase);
        assert!((st_mid.t - IF97Backend::tsat_p(1.0e5).unwrap()).abs() < 1e-9);
    }

    #[test]
    fn isentropic_pump_work_positive() {
        let b = IF97Backend::new();
        let h_in = b.h_pt("water", 1.0e5, 300.0).unwrap();
        let h_out = b
            .isentropic("water", 1.0e5, h_in, 3.0e6, MixingRule::IDEAL_COND)
            .unwrap();
        // Approximated by v * dp ~ 0.001 * 2.9e6 = 2900 J/kg.
        let dh = h_out - h_in;
        assert!((dh - 2900.0).abs() < 50.0, "dh = {dh}");
    }

    #[test]
    fn isentropic_steam_turbine_expansion_to_wet_steam() {
        // Superheated steam at 50 bar (5 MPa), 500 C (773.15 K) expanding isentropically to 0.1 bar (10 kPa).
        let b = IF97Backend::new();
        let p_in = 50.0e5;
        let t_in = 500.0 + 273.15;
        let p_out = 0.1e5;

        let h_in = b.h_pt("water", p_in, t_in).unwrap();
        let st_in = b.t_ph("water", p_in, h_in).unwrap();
        assert_eq!(st_in.phase, Phase::Gas);
        assert!((st_in.t - t_in).abs() < 1e-6);

        let h_out_s = b
            .isentropic("water", p_in, h_in, p_out, MixingRule::IDEAL_COND)
            .unwrap();
        let st_out = b.t_ph("water", p_out, h_out_s).unwrap();

        // Outlet must be wet steam (Region 4 two-phase) at T_sat(0.1 bar) with identical entropy.
        assert_eq!(st_out.phase, Phase::TwoPhase);
        let t_sat_out = IF97Backend::tsat_p(p_out).unwrap();
        assert!((st_out.t - t_sat_out).abs() < 1e-9, "t_out = {}", st_out.t);
        assert!(
            (st_out.s - st_in.s).abs() < 1e-6,
            "s_in = {}, s_out = {}",
            st_in.s,
            st_out.s
        );

        // Verify vapor quality x ~ 0.8438 and specific enthalpy drop ~ 1224.1 kJ/kg.
        let h_f = IF97Backend::h_liq_sat(p_out).unwrap();
        let h_g = IF97Backend::h_vap_sat(p_out).unwrap();
        let x_out = (h_out_s - h_f) / (h_g - h_f);
        assert!((x_out - 0.843848).abs() < 1e-4, "x_out = {x_out}");
        assert!(
            ((h_in - h_out_s) - 1_224_116.5).abs() < 50.0,
            "dh_s = {}",
            h_in - h_out_s
        );

        // Also test superheated -> superheated expansion (50 bar, 500 C -> 10 bar) stays in Region 2.
        let h_mid_s = b
            .isentropic("water", p_in, h_in, 10.0e5, MixingRule::IDEAL_COND)
            .unwrap();
        let st_mid = b.t_ph("water", 10.0e5, h_mid_s).unwrap();
        assert_eq!(st_mid.phase, Phase::Gas);
        assert!((st_mid.s - st_in.s).abs() < 1e-5);
        assert!(st_mid.t > IF97Backend::tsat_p(10.0e5).unwrap());
    }

    #[test]
    fn unsupported_fluid_returns_err() {
        let b = IF97Backend::new();
        for u in ["R134a", "air", "methane"] {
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
            assert!(b.isentropic(u, 1e5, 1e5, 2e5, MixingRule::IDEAL_COND).is_err());
            assert!(b.fluid_formula(u).is_err());
            assert!(b.h_mix_pt(&[u], &[1.0], 1e5, 300.0, MixingRule::IDEAL_COND).is_err());
            assert!(b.t_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL_COND).is_err());
            assert!(b.s_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL_COND).is_err());
            assert!(b.v_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL_COND).is_err());
            assert!(b.phase_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL_COND).is_err());
            assert!(b.t_dew_mix(&[u], &[1.0], 1e5, MixingRule::IDEAL_COND).is_err());
            assert!(b.t_bubble_mix(&[u], &[1.0], 1e5, MixingRule::IDEAL_COND).is_err());
            assert_eq!(b.molar_mass(u), 0.0);
        }
    }
}
