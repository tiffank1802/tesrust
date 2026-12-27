//! CoolProp FFI backend.
//!
//! A [`FluidBackend`] implementation that calls into the CoolProp shared
//! library via its C API (`CoolProp/CoolPropLib.h`). It is compiled only when
//! the `coolprop` Cargo feature is enabled, so the default build stays pure
//! Rust without external C libraries. Linking requires the CoolProp shared
//! library (`libCoolProp.so` / `libCoolProp.dylib` / `CoolProp.dll`) to be
//! present at link time; the crate does not bundle it.
//!
//! Two entry points are used:
//! - [`PropsSI`]: the one-shot property solver for single-fluid (and
//!   simple-mixture) lookups. All values are SI.
//! - The `AbstractState` handle API ([`AbstractState_factory`] et al.) for
//!   mixtures, where the composition must be set explicitly and several
//!   outputs are read in one update call.
//!
//! # Thread safety
//!
//! [`CoolPropBackend`] is `Send + Sync` and safe to use from parallel
//! [`crate::sweep::sweep`] workers when linked against **CoolProp `>= 8.x`**
//! (verified on `v8.1.0`):
//! - In CoolProp v8+, global fluid/mixture libraries use `std::once_flag`,
//!   `AbstractStateLibrary` (`handle_manager`) is guarded by `ASLib_mutex`,
//!   error/warning strings are guarded by `message_mutex`, and `HAPropsSI`
//!   uses `thread_local` `Water`/`Air` backends and caches.
//! - Individual C++ `AbstractState` instances are stateful and **not**
//!   thread-safe; [`CoolPropBackend`] therefore wraps every cached handle in
//!   its own `Arc<Mutex<c_long>>` and holds the lock across
//!   `AbstractState_set_mass_fractions` + `AbstractState_update_and_common_out`.
//! - Older CoolProp releases (`<= 7.x`) had non-thread-safe global caches in
//!   `HAPropsSI` and fluid library initialization; do not run parallel CoolProp
//!   sweeps against `libCoolProp` older than `8.0`.
//!
//! Mass-specific quantities (enthalpy `J/kg`, entropy `J/(kg·K)`, specific
//! volume `m³/kg`) are converted from CoolProp's molar-basis outputs using
//! the fluid's molar mass.

use std::collections::HashMap;
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int, c_long};
use std::sync::{Arc, Mutex, OnceLock};

use super::backend::{FluidBackend, Phase, PropertyBundle};
use super::properties::MixingRule;
use crate::error::{Result, TESPyError};

// ---------------------------------------------------------------------------
// CoolProp C API declarations (CoolProp/CoolPropLib.h).
// ---------------------------------------------------------------------------
#[link(name = "CoolProp")]
extern "C" {
    /// One-shot property solver: returns `Output` given two inputs.
    fn PropsSI(
        output: *const c_char,
        name1: *const c_char,
        prop1: f64,
        name2: *const c_char,
        prop2: f64,
        fluid: *const c_char,
    ) -> f64;

    /// Humid-air property solver: returns `Output` given three inputs
    /// (`HAPropsSI(Output, N1, P1, N2, P2, N3, P3)`).
    fn HAPropsSI(
        output: *const c_char,
        name1: *const c_char,
        prop1: f64,
        name2: *const c_char,
        prop2: f64,
        name3: *const c_char,
        prop3: f64,
    ) -> f64;

    /// Create an AbstractState handle for a (possibly mixed) fluid.
    fn AbstractState_factory(
        backend: *const c_char,
        fluids: *const c_char,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    ) -> c_long;

    /// Release an AbstractState handle.
    fn AbstractState_free(
        handle: c_long,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    );

    /// Set the mass fractions of a mixture on an AbstractState handle.
    fn AbstractState_set_mass_fractions(
        handle: c_long,
        fractions: *const f64,
        n: c_long,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    );

    /// Update an AbstractState from an input pair (single value).
    fn AbstractState_update(
        handle: c_long,
        input_pair: c_long,
        value1: f64,
        value2: f64,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    );

    /// Read a keyed output property from an already-updated AbstractState.
    fn AbstractState_keyed_output(
        handle: c_long,
        param: c_long,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    ) -> f64;

    /// Read the integer CoolProp phase enum from an already-updated AbstractState.
    fn AbstractState_phase(
        handle: c_long,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    ) -> c_int;

    /// Update an AbstractState and return the common outputs
    /// (T, p, rhomolar, hmolar, smolar) in one call.
    fn AbstractState_update_and_common_out(
        handle: c_long,
        input_pair: c_long,
        value1: *const f64,
        value2: *const f64,
        length: c_long,
        t: *mut f64,
        p: *mut f64,
        rhomolar: *mut f64,
        hmolar: *mut f64,
        smolar: *mut f64,
        errcode: *mut c_long,
        message_buffer: *mut c_char,
        buffer_length: c_long,
    );

    /// Resolve an input-pair name (e.g. `"HmassP_INPUTS"`) to its integer index.
    fn get_input_pair_index(pair: *const c_char) -> c_long;

    /// Resolve an output parameter name (e.g. `"Hmass"`) to its integer index.
    fn get_param_index(param: *const c_char) -> c_long;

    /// Read a fluid parameter string (e.g. `"formula"`).
    fn get_fluid_param_string(
        fluid: *const c_char,
        param: *const c_char,
        output: *mut c_char,
        n: c_int,
    ) -> c_long;
}

/// Cached CoolProp integer indices for input pairs and output parameters,
/// resolved once per process to avoid repeated C-string lookups on hot paths.
struct CoolPropKeys {
    pt_inputs: c_long,
    hmass_p_inputs: c_long,
    pq_inputs: c_long,
    p_smass_inputs: c_long,
    t: c_long,
    hmass: c_long,
    smass: c_long,
    dmass: c_long,
    cpmass: c_long,
    viscosity: c_long,
    molar_mass: c_long,
    t_min: c_long,
    t_max: c_long,
    p_min: c_long,
    p_max: c_long,
    p_crit: c_long,
    t_crit: c_long,
}

impl CoolPropKeys {
    fn get() -> &'static Self {
        static KEYS: OnceLock<CoolPropKeys> = OnceLock::new();
        KEYS.get_or_init(|| {
            let pair = |s: &str| {
                let c = CString::new(s).unwrap();
                unsafe { get_input_pair_index(c.as_ptr()) }
            };
            let param = |s: &str| {
                let c = CString::new(s).unwrap();
                unsafe { get_param_index(c.as_ptr()) }
            };
            CoolPropKeys {
                pt_inputs: pair("PT_INPUTS"),
                hmass_p_inputs: pair("HmassP_INPUTS"),
                pq_inputs: pair("PQ_INPUTS"),
                p_smass_inputs: pair("PSmass_INPUTS"),
                t: param("T"),
                hmass: param("Hmass"),
                smass: param("Smass"),
                dmass: param("Dmass"),
                cpmass: param("Cpmass"),
                viscosity: param("viscosity"),
                molar_mass: param("M"),
                t_min: param("Tmin"),
                t_max: param("Tmax"),
                p_min: param("pmin"),
                p_max: param("pmax"),
                p_crit: param("pcrit"),
                t_crit: param("Tcrit"),
            }
        })
    }
}

/// Map CoolProp's `enum phases` integer (`DataStructures.h`) to [`Phase`].
fn map_coolprop_phase(code: c_int) -> Phase {
    match code {
        0 | 3 => Phase::Liquid,      // iphase_liquid | iphase_supercritical_liquid
        1 | 2 | 5 => Phase::Gas,     // iphase_supercritical | iphase_supercritical_gas | iphase_gas
        6 => Phase::TwoPhase,        // iphase_twophase
        _ => Phase::Unknown,         // critical_point, unknown, not_imposed, or error
    }
}

/// The CoolProp-backed fluid backend.
///
/// Safe for concurrent use across threads (e.g. parallel [`crate::sweep::sweep`])
/// when linked against CoolProp `>= 8.x` (verified on `v8.1.0`). Each cached
/// `AbstractState` handle is individually protected by a `Mutex` held across
/// composition updates and state evaluations.
pub struct CoolPropBackend {
    /// Cache of per-handle mutex-guarded `AbstractState` handles keyed by fluid
    /// string, avoiding handle recreation while serializing access to each
    /// stateful C++ `AbstractState` instance.
    handles: Mutex<HashMap<String, Arc<Mutex<c_long>>>>,
    /// Cached molar masses (kg/mol) keyed by fluid name.
    molar_masses: Mutex<HashMap<String, f64>>,
}

impl CoolPropBackend {
    /// Create a new CoolProp backend.
    pub fn new() -> Self {
        CoolPropBackend {
            handles: Mutex::new(HashMap::new()),
            molar_masses: Mutex::new(HashMap::new()),
        }
    }

    /// Split an optional TESPy/CoolProp backend prefix (`"INCOMP::MEG[0.4]"`,
    /// `"BICUBIC&HEOS::Water"`, `"TTSE&HEOS::Water"`) into `(backend, fluid)`.
    fn split_backend(fluid: &str) -> (&str, &str) {
        if let Some((b, f)) = fluid.split_once("::") {
            let mapped = match b {
                "BICUBIC" => "BICUBIC&HEOS",
                "TTSE" => "TTSE&HEOS",
                other => other,
            };
            (mapped, f)
        } else {
            ("HEOS", fluid)
        }
    }

    /// Normalize a CoolProp fluid name for `PropsSI` (maps `"BICUBIC::X"` /
    /// `"TTSE::X"` to CoolProp's `"BICUBIC&HEOS::X"` / `"TTSE&HEOS::X"`).
    fn normalize_props_fluid(fluid: &str) -> String {
        if let Some((b, f)) = fluid.split_once("::") {
            match b {
                "BICUBIC" => format!("BICUBIC&HEOS::{f}"),
                "TTSE" => format!("TTSE&HEOS::{f}"),
                _ => fluid.to_string(),
            }
        } else {
            fluid.to_string()
        }
    }

    /// Get (or create) a mutex-guarded `AbstractState` handle for a fluid string
    /// (supports backend prefixes such as `INCOMP::`, `BICUBIC::`, `TTSE::`, `HEOS::`).
    fn handle(&self, fluids: &str) -> Result<Arc<Mutex<c_long>>> {
        if let Some(h) = self
            .handles
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .get(fluids)
            .cloned()
        {
            return Ok(h);
        }
        let (backend_name, fluid_body) = Self::split_backend(fluids);
        let fluids_c = CString::new(fluid_body).map_err(|_| {
            TESPyError::Network(format!("fluid string contains NUL: {fluids}"))
        })?;
        let backend_c = CString::new(backend_name).map_err(|_| {
            TESPyError::Network(format!("backend string contains NUL: {backend_name}"))
        })?;
        let mut errcode: c_long = 0;
        let mut msg = [0 as c_char; 512];
        let h = unsafe {
            AbstractState_factory(
                backend_c.as_ptr(),
                fluids_c.as_ptr(),
                &mut errcode,
                msg.as_mut_ptr(),
                512,
            )
        };
        // CoolProp assigns handles starting at 0 (`next_handle = 0`) and
        // returns `-1` on failure.
        if h < 0 || errcode != 0 {
            return Err(TESPyError::Network(format!(
                "CoolProp AbstractState_factory failed for '{fluids}' (errcode {errcode})"
            )));
        }
        let mut map = self.handles.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(existing) = map.get(fluids).cloned() {
            // Another thread created the handle concurrently; release our duplicate.
            drop(map);
            let mut free_err: c_long = 0;
            let mut free_msg = [0 as c_char; 512];
            unsafe {
                AbstractState_free(h, &mut free_err, free_msg.as_mut_ptr(), 512);
            }
            return Ok(existing);
        }
        let entry = Arc::new(Mutex::new(h));
        map.insert(fluids.to_string(), Arc::clone(&entry));
        Ok(entry)
    }

    /// Resolve an input-pair name to its CoolProp index.
    fn input_pair(pair: &str) -> Result<c_long> {
        let c = CString::new(pair).map_err(|_| TESPyError::Network("bad input pair".into()))?;
        let idx = unsafe { get_input_pair_index(c.as_ptr()) };
        if idx < 0 {
            return Err(TESPyError::Network(format!("unknown input pair {pair}")));
        }
        Ok(idx)
    }

    /// Whether `fluid` can use the persistent low-level `AbstractState` fast
    /// path directly (fluids carrying inline concentration brackets such as
    /// `"INCOMP::MEG[0.4]"` or phase qualifiers `"|gas"` use `PropsSI` which
    /// parses inline fractions/phases).
    fn can_use_abstract_state(fluid: &str) -> bool {
        !fluid.contains('[') && !fluid.contains('|') && !fluid.contains('&')
    }

    /// Low-level helper: call `AbstractState_update` on an already-locked handle.
    fn state_update(handle: c_long, input_pair: c_long, v1: f64, v2: f64, ctx: &str) -> Result<()> {
        let mut errcode: c_long = 0;
        let mut msg = [0 as c_char; 512];
        unsafe {
            AbstractState_update(handle, input_pair, v1, v2, &mut errcode, msg.as_mut_ptr(), 512);
        }
        if errcode != 0 {
            return Err(TESPyError::Network(format!(
                "CoolProp AbstractState_update failed for {ctx} (errcode {errcode})"
            )));
        }
        Ok(())
    }

    /// Low-level helper: read a keyed scalar output from an already-locked handle.
    fn state_output(handle: c_long, param: c_long, ctx: &str) -> Result<f64> {
        let mut errcode: c_long = 0;
        let mut msg = [0 as c_char; 512];
        let val = unsafe {
            AbstractState_keyed_output(handle, param, &mut errcode, msg.as_mut_ptr(), 512)
        };
        if errcode != 0 || !val.is_finite() {
            return Err(TESPyError::Network(format!(
                "CoolProp AbstractState_keyed_output failed for {ctx} (errcode {errcode}, val {val})"
            )));
        }
        Ok(val)
    }

    /// Low-level helper: read the phase of an already-updated, locked handle.
    fn state_phase(handle: c_long) -> Phase {
        let mut errcode: c_long = 0;
        let mut msg = [0 as c_char; 512];
        let code = unsafe { AbstractState_phase(handle, &mut errcode, msg.as_mut_ptr(), 512) };
        if errcode != 0 {
            Phase::Unknown
        } else {
            map_coolprop_phase(code)
        }
    }

    /// Update a single-fluid persistent `AbstractState` and read one scalar output.
    fn single_fluid_eval(
        &self,
        fluid: &str,
        input_pair: c_long,
        v1: f64,
        v2: f64,
        output_param: c_long,
        ctx: &str,
    ) -> Result<f64> {
        let handle_arc = self.handle(fluid)?;
        let guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
        let h = *guard;
        Self::state_update(h, input_pair, v1, v2, ctx)?;
        Self::state_output(h, output_param, ctx)
    }

    /// Molar mass (kg/mol) of a single fluid (cached; uses persistent handle when possible).
    fn molar_mass_kgmol(&self, fluid: &str) -> Result<f64> {
        if let Some(&m) = self
            .molar_masses
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .get(fluid)
        {
            return Ok(m);
        }
        let m = if Self::can_use_abstract_state(fluid) {
            let handle_arc = self.handle(fluid)?;
            let guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
            Self::state_output(*guard, CoolPropKeys::get().molar_mass, fluid)
                .or_else(|_| self.props_si("M", "T", 298.15, "P", 101325.0, fluid))?
        } else {
            self.props_si("M", "T", 298.15, "P", 101325.0, fluid)?
        };
        self.molar_masses
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .insert(fluid.to_string(), m);
        Ok(m)
    }

    /// One-shot `PropsSI` call with C-string handling.
    fn props_si(
        &self,
        output: &str,
        name1: &str,
        prop1: f64,
        name2: &str,
        prop2: f64,
        fluid: &str,
    ) -> Result<f64> {
        let o = CString::new(output).map_err(|_| TESPyError::Network("bad output".into()))?;
        let n1 = CString::new(name1).map_err(|_| TESPyError::Network("bad name1".into()))?;
        let n2 = CString::new(name2).map_err(|_| TESPyError::Network("bad name2".into()))?;
        let norm = Self::normalize_props_fluid(fluid);
        let f = CString::new(norm).map_err(|_| TESPyError::Network("bad fluid".into()))?;
        let v = unsafe { PropsSI(o.as_ptr(), n1.as_ptr(), prop1, n2.as_ptr(), prop2, f.as_ptr()) };
        if v.is_nan() || v.is_infinite() {
            return Err(TESPyError::Network(format!(
                "PropsSI({output},{name1},{prop1},{name2},{prop2},{fluid}) returned {v}"
            )));
        }
        Ok(v)
    }

    /// One-shot `HAPropsSI` call (humid-air properties, three input pairs).
    #[allow(clippy::too_many_arguments)]
    fn ha_props_si_raw(
        &self,
        output: &str,
        n1: &str,
        p1: f64,
        n2: &str,
        p2: f64,
        n3: &str,
        p3: f64,
    ) -> Result<f64> {
        let o = CString::new(output).map_err(|_| TESPyError::Network("bad output".into()))?;
        let a = CString::new(n1).map_err(|_| TESPyError::Network("bad n1".into()))?;
        let b = CString::new(n2).map_err(|_| TESPyError::Network("bad n2".into()))?;
        let c = CString::new(n3).map_err(|_| TESPyError::Network("bad n3".into()))?;
        let v = unsafe { HAPropsSI(o.as_ptr(), a.as_ptr(), p1, b.as_ptr(), p2, c.as_ptr(), p3) };
        if v.is_nan() || v.is_infinite() {
            return Err(TESPyError::Network(format!(
                "HAPropsSI({output},{n1},{p1},{n2},{p2},{n3},{p3}) returned {v}"
            )));
        }
        Ok(v)
    }

    /// Read the chemical formula string of a fluid (e.g. `{C}_{1}{H}_{4}`).
    fn fluid_formula_raw(&self, fluid: &str) -> Result<String> {
        let norm = Self::normalize_props_fluid(fluid);
        let f = CString::new(norm).map_err(|_| TESPyError::Network("bad fluid".into()))?;
        let p = CString::new("formula").map_err(|_| TESPyError::Network("bad param".into()))?;
        let mut buf = [0 as c_char; 256];
        let n = unsafe { get_fluid_param_string(f.as_ptr(), p.as_ptr(), buf.as_mut_ptr(), 256) };
        if n <= 0 {
            return Err(TESPyError::Network(format!("no formula for {fluid}")));
        }
        let s = unsafe { CStr::from_ptr(buf.as_ptr()) }.to_string_lossy().into_owned();
        Ok(s)
    }

    /// Update a (mixed) AbstractState and read the common outputs, converting
    /// from molar to mass basis.
    fn update_common(
        &self,
        fluids: &[&str],
        fractions: &[f64],
        input_pair: &str,
        v1: f64,
        v2: f64,
    ) -> Result<(f64, f64, f64, f64, f64, f64)> {
        let fluid_str = fluids.join("&");
        let handle_arc = self.handle(&fluid_str)?;
        // Hold the per-handle lock across set_mass_fractions + update so
        // concurrent callers sharing `&CoolPropBackend` never race on the same
        // stateful C++ AbstractState instance.
        let handle_guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
        let handle = *handle_guard;

        // Set mass fractions for mixtures (single fluid: skip).
        if fluids.len() > 1 {
            let mut errcode: c_long = 0;
            let mut msg = [0 as c_char; 512];
            unsafe {
                AbstractState_set_mass_fractions(
                    handle,
                    fractions.as_ptr(),
                    fractions.len() as c_long,
                    &mut errcode,
                    msg.as_mut_ptr(),
                    512,
                );
            }
            if errcode != 0 {
                return Err(TESPyError::Network(format!(
                    "CoolProp set_mass_fractions failed (errcode {errcode})"
                )));
            }
        }

        let (pair_name, v1v, v2v) = match input_pair {
            "PT" => ("PT_INPUTS", v1, v2),
            "PH" => ("HmassP_INPUTS", v2, v1),
            "PQ" => ("PQ_INPUTS", v1, v2),
            other => (other, v1, v2),
        };
        let pair = Self::input_pair(pair_name)?;
        let mut t = 0.0f64;
        let mut p = 0.0f64;
        let mut rhomolar = 0.0f64;
        let mut hmolar = 0.0f64;
        let mut smolar = 0.0f64;
        let mut errcode: c_long = 0;
        let mut msg = [0 as c_char; 512];
        unsafe {
            AbstractState_update_and_common_out(
                handle,
                pair,
                &v1v,
                &v2v,
                1,
                &mut t,
                &mut p,
                &mut rhomolar,
                &mut hmolar,
                &mut smolar,
                &mut errcode,
                msg.as_mut_ptr(),
                512,
            );
        }
        drop(handle_guard);
        if errcode != 0 {
            return Err(TESPyError::Network(format!(
                "CoolProp update failed for {input_pair} (errcode {errcode})"
            )));
        }
        // Mass-basis conversion using the mixture molar mass.
        let m = self.mixture_molar_mass(fluids, fractions)?;
        let h = hmolar / m;
        let s = smolar / m;
        let v = m / rhomolar;
        Ok((t, p, v, h, s, m))
    }

    /// Molar mass of a mixture (kg/mol) from mass fractions.
    fn mixture_molar_mass(        &self, fluids: &[&str], fractions: &[f64]) -> Result<f64> {
        // 1/M_mix = sum(x_i / M_i) for mass fractions.
        let mut inv = 0.0;
        for (name, x) in fluids.iter().zip(fractions.iter()) {
            if *x == 0.0 {
                continue;
            }
            let m = self.molar_mass_kgmol(name)?;
            inv += x / m;
        }
        if inv == 0.0 {
            return Err(TESPyError::Network("empty mixture".into()));
        }
        Ok(1.0 / inv)
    }

    /// Read a fluid constant (`"Tmin"`, `"Tmax"`, `"pmin"`, `"pmax"`, `"pcrit"`,
    /// `"Tcrit"`) via the persistent `AbstractState` handle (falling back to
    /// trivial-output `PropsSI` for bracketed fluid strings).
    fn fluid_param_double(&self, fluid: &str, param: &str) -> Option<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            let key = match param {
                "Tmin" => Some(keys.t_min),
                "Tmax" => Some(keys.t_max),
                "pmin" => Some(keys.p_min),
                "pmax" => Some(keys.p_max),
                "pcrit" => Some(keys.p_crit),
                "Tcrit" => Some(keys.t_crit),
                _ => None,
            };
            if let (Some(k), Ok(handle_arc)) = (key, self.handle(fluid)) {
                let guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
                if let Ok(v) = Self::state_output(*guard, k, param) {
                    return Some(v);
                }
            }
        }
        self.props_si(param, "", 0.0, "", 0.0, fluid).ok()
    }

    /// Ideal-gas / Dalton mass-weighted enthalpy of a gas mixture at `(p, T)`.
    ///
    /// Mirrors TESPy's `h_mix_pT` for `MixingRule::IDEAL` and
    /// `MixingRule::FORCED_GAS`: evaluates each component at its partial
    /// pressure (clamped below saturation pressure for `FORCED_GAS` so
    /// condensable species like H2O remain in the vapour phase for combustion
    /// reference-state calculations).
    fn h_mix_pt_ideal(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        t: f64,
        forced_gas: bool,
    ) -> Result<f64> {
        let mut n_tot = 0.0;
        let mut moles = Vec::with_capacity(fluids.len());
        for (f, &xi) in fluids.iter().zip(x.iter()) {
            if xi.abs() <= 1e-12 {
                moles.push(0.0);
                continue;
            }
            let m = self.molar_mass_kgmol(f).unwrap_or(0.029);
            let ni = xi.max(0.0) / m;
            n_tot += ni;
            moles.push(ni);
        }
        if n_tot <= 0.0 {
            return Err(TESPyError::Network("empty mixture in h_mix_pt".into()));
        }
        let mut h_mix = 0.0;
        for ((f, &xi), &ni) in fluids.iter().zip(x.iter()).zip(moles.iter()) {
            if xi.abs() <= 1e-12 {
                continue;
            }
            let yi = (ni / n_tot).clamp(1e-6, 1.0);
            let mut p_eval = (yi * p).max(100.0);
            if forced_gas {
                if let Ok(p_sat) = self.props_si("P", "T", t, "Q", 1.0, f) {
                    if p_sat.is_finite() && p_sat > 10.0 && p_eval >= p_sat * 0.95 {
                        p_eval = (p_sat * 0.5).max(10.0);
                    }
                }
            }
            let hi = self.h_pt(f, p_eval, t)?;
            h_mix += xi * hi;
        }
        Ok(h_mix)
    }
}

impl Default for CoolPropBackend {
    fn default() -> Self {
        Self::new()
    }
}

impl Drop for CoolPropBackend {
    fn drop(&mut self) {
        // Free any cached AbstractState handles to avoid leaking CoolProp
        // state objects.
        let handles: Vec<Arc<Mutex<c_long>>> = self
            .handles
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .drain()
            .map(|(_, h)| h)
            .collect();
        for h_arc in handles {
            let h = *h_arc.lock().unwrap_or_else(|e| e.into_inner());
            let mut errcode: c_long = 0;
            let mut msg = [0 as c_char; 512];
            unsafe {
                AbstractState_free(h, &mut errcode, msg.as_mut_ptr(), 512);
            }
        }
    }
}


impl FluidBackend for CoolPropBackend {
    fn name(&self) -> &str {
        "coolprop"
    }

    fn molar_mass(        &self, fluid: &str) -> f64 {
        self.molar_mass_kgmol(fluid).unwrap_or(0.0) * 1000.0 // g/mol
    }

    fn t_min(        &self, fluid: &str) -> f64 {
        self.fluid_param_double(fluid, "Tmin").unwrap_or(0.0)
    }
    fn t_max(        &self, fluid: &str) -> f64 {
        self.fluid_param_double(fluid, "Tmax").unwrap_or(1e6)
    }
    fn p_min(        &self, fluid: &str) -> f64 {
        self.fluid_param_double(fluid, "pmin").unwrap_or(1e-3)
    }
    fn p_max(        &self, fluid: &str) -> f64 {
        self.fluid_param_double(fluid, "pmax").unwrap_or(1e9)
    }
    fn p_crit(        &self, fluid: &str) -> f64 {
        self.fluid_param_double(fluid, "pcrit").unwrap_or(0.0)
    }
    fn t_crit(        &self, fluid: &str) -> f64 {
        self.fluid_param_double(fluid, "Tcrit").unwrap_or(0.0)
    }

    fn t_ph(&self, fluid: &str, p: f64, h: f64) -> Result<PropertyBundle> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            let handle_arc = self.handle(fluid)?;
            let guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
            let handle = *guard;
            Self::state_update(handle, keys.hmass_p_inputs, h, p, fluid)?;
            let t = Self::state_output(handle, keys.t, fluid)?;
            let s = Self::state_output(handle, keys.smass, fluid)?;
            let d = Self::state_output(handle, keys.dmass, fluid)?;
            let phase = Self::state_phase(handle);
            let v = if d > 0.0 { 1.0 / d } else { f64::NAN };
            return Ok(PropertyBundle { t, s, v, phase });
        }
        let t = self.props_si("T", "P", p, "H", h, fluid)?;
        let s = self.props_si("S", "P", p, "H", h, fluid)?;
        let d = self.props_si("D", "P", p, "H", h, fluid)?;
        let v = if d > 0.0 { 1.0 / d } else { f64::NAN };
        Ok(PropertyBundle {
            t,
            s,
            v,
            phase: self.phase_ph(fluid, p, h).unwrap_or(Phase::Unknown),
        })
    }

    fn h_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.pt_inputs, p, t, keys.hmass, fluid);
        }
        self.props_si("H", "P", p, "T", t, fluid)
    }

    fn h_pq(&self, fluid: &str, p: f64, q: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.pq_inputs, p, q, keys.hmass, fluid);
        }
        self.props_si("H", "P", p, "Q", q, fluid)
    }

    fn cp_pt(&self, fluid: &str, p: f64, t: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.pt_inputs, p, t, keys.cpmass, fluid);
        }
        self.props_si("cpmass", "P", p, "T", t, fluid)
    }

    #[allow(dead_code)]
    fn ha_props_si(
        &self,
        output: &str,
        n1: &str,
        p1: f64,
        n2: &str,
        p2: f64,
        n3: &str,
        p3: f64,
    ) -> Result<f64> {
        self.ha_props_si_raw(output, n1, p1, n2, p2, n3, p3)
    }

    fn fluid_formula(&self, fluid: &str) -> Result<String> {
        self.fluid_formula_raw(fluid)
    }

    fn s_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.hmass_p_inputs, h, p, keys.smass, fluid);
        }
        self.props_si("S", "P", p, "H", h, fluid)
    }

    fn viscosity_ph(&self, fluid: &str, p: f64, h: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.hmass_p_inputs, h, p, keys.viscosity, fluid);
        }
        self.props_si("viscosity", "P", p, "H", h, fluid)
    }

    fn phase_ph(&self, fluid: &str, p: f64, h: f64) -> Result<Phase> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            let handle_arc = self.handle(fluid)?;
            let guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
            Self::state_update(*guard, keys.hmass_p_inputs, h, p, fluid)?;
            return Ok(Self::state_phase(*guard));
        }
        let s = self.props_si("S", "P", p, "H", h, fluid)?;
        let t = self.props_si("T", "P", p, "H", h, fluid)?;
        // Heuristic phase classification from (T, p) relative to saturation.
        let tdew = self.props_si("T", "P", p, "Q", 1.0, fluid).unwrap_or(t);
        let tbub = self.props_si("T", "P", p, "Q", 0.0, fluid).unwrap_or(t);
        if t >= tdew {
            Ok(Phase::Gas)
        } else if t <= tbub {
            Ok(Phase::Liquid)
        } else {
            let _ = s;
            Ok(Phase::TwoPhase)
        }
    }

    fn t_dew(&self, fluid: &str, p: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.pq_inputs, p, 1.0, keys.t, fluid);
        }
        self.props_si("T", "P", p, "Q", 1.0, fluid)
    }

    fn t_bubble(&self, fluid: &str, p: f64) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            return self.single_fluid_eval(fluid, keys.pq_inputs, p, 0.0, keys.t, fluid);
        }
        self.props_si("T", "P", p, "Q", 0.0, fluid)
    }

    fn h_mix_pt(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        t: f64,
        rule: MixingRule,
    ) -> Result<f64> {
        if fluids.len() == 1 && rule != MixingRule::FORCED_GAS {
            return self.h_pt(fluids[0], p, t);
        }
        if matches!(rule, MixingRule::IDEAL | MixingRule::FORCED_GAS) {
            return self.h_mix_pt_ideal(fluids, x, p, t, rule == MixingRule::FORCED_GAS);
        }
        self.update_common(fluids, x, "PT", p, t)
            .map(|r| r.3)
            .or_else(|_| self.h_mix_pt_ideal(fluids, x, p, t, false))
    }

    fn t_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64> {
        if fluids.len() == 1 {
            if Self::can_use_abstract_state(fluids[0]) {
                let keys = CoolPropKeys::get();
                return self.single_fluid_eval(
                    fluids[0],
                    keys.hmass_p_inputs,
                    h,
                    p,
                    keys.t,
                    fluids[0],
                );
            }
            return self.props_si("T", "P", p, "H", h, fluids[0]);
        }
        if !matches!(rule, MixingRule::IDEAL | MixingRule::FORCED_GAS) {
            if let Ok((t, _, _, _, _, _)) = self.update_common(fluids, x, "PH", p, h) {
                return Ok(t);
            }
        }
        // Invert h_mix_pt_ideal(T) = h by bisection (robust across combustion T ranges).
        let forced = rule == MixingRule::FORCED_GAS;
        let mut lo = fluids
            .iter()
            .zip(x.iter())
            .filter(|(_, &xi)| xi > 1e-12)
            .map(|(f, _)| self.t_min(f))
            .fold(200.0_f64, f64::max)
            + 1.0;
        let mut hi = fluids
            .iter()
            .zip(x.iter())
            .filter(|(_, &xi)| xi > 1e-12)
            .map(|(f, _)| self.t_max(f))
            .fold(3500.0_f64, f64::min)
            .min(3500.0)
            .max(lo + 50.0);
        let h_lo = self.h_mix_pt_ideal(fluids, x, p, lo, forced)?;
        if h <= h_lo {
            return Ok(lo);
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let h_mid = self.h_mix_pt_ideal(fluids, x, p, mid, forced)?;
            if (h_mid - h).abs() < 1e-3 || (hi - lo) < 1e-6 {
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
        if fluids.len() == 1 {
            return self.s_ph(fluids[0], p, h);
        }
        if !matches!(rule, MixingRule::IDEAL | MixingRule::FORCED_GAS) {
            if let Ok((_, _, _, _, s, _)) = self.update_common(fluids, x, "PH", p, h) {
                return Ok(s);
            }
        }
        let t = self.t_mix_ph(fluids, x, p, h, rule)?;
        let mut n_tot = 0.0;
        let mut moles = Vec::with_capacity(fluids.len());
        for (f, &xi) in fluids.iter().zip(x.iter()) {
            let ni = if xi > 1e-12 {
                xi / self.molar_mass_kgmol(f).unwrap_or(0.029)
            } else {
                0.0
            };
            n_tot += ni;
            moles.push(ni);
        }
        let mut s_mix = 0.0;
        for ((f, &xi), &ni) in fluids.iter().zip(x.iter()).zip(moles.iter()) {
            if xi <= 1e-12 {
                continue;
            }
            let yi = (ni / n_tot.max(1e-30)).clamp(1e-6, 1.0);
            let p_i = (yi * p).max(100.0);
            let si = if Self::can_use_abstract_state(f) {
                let keys = CoolPropKeys::get();
                self.single_fluid_eval(f, keys.pt_inputs, p_i, t, keys.smass, f)?
            } else {
                self.props_si("S", "P", p_i, "T", t, f)?
            };
            s_mix += xi * si;
        }
        Ok(s_mix)
    }

    fn v_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<f64> {
        if fluids.len() == 1 {
            let d = if Self::can_use_abstract_state(fluids[0]) {
                let keys = CoolPropKeys::get();
                self.single_fluid_eval(
                    fluids[0],
                    keys.hmass_p_inputs,
                    h,
                    p,
                    keys.dmass,
                    fluids[0],
                )?
            } else {
                self.props_si("D", "P", p, "H", h, fluids[0])?
            };
            return Ok(1.0 / d);
        }
        if !matches!(rule, MixingRule::IDEAL | MixingRule::FORCED_GAS) {
            if let Ok((_, _, v, _, _, _)) = self.update_common(fluids, x, "PH", p, h) {
                return Ok(v);
            }
        }
        let t = self.t_mix_ph(fluids, x, p, h, rule)?;
        let m_mix = self.mixture_molar_mass(fluids, x)?;
        // Ideal-gas Dalton mixture specific volume v = (R_u / M_mix) * T / p.
        Ok((8.314_462_618 / m_mix) * t / p)
    }

    fn phase_mix_ph(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        h: f64,
        rule: MixingRule,
    ) -> Result<Phase> {
        if fluids.is_empty() || fluids.len() != x.len() {
            return Err(TESPyError::Network(
                "CoolPropBackend: invalid mixture composition".into(),
            ));
        }
        if fluids.len() == 1 {
            return self.phase_ph(fluids[0], p, h);
        }
        if matches!(rule, MixingRule::IDEAL | MixingRule::FORCED_GAS) {
            for (f, &xi) in fluids.iter().zip(x.iter()) {
                if xi > 1e-12 {
                    self.molar_mass_kgmol(f)?;
                }
            }
            return Ok(Phase::Gas);
        }
        if let Ok((t, _, _, _, _, _)) = self.update_common(fluids, x, "PH", p, h) {
            if let (Ok(tdew), Ok(tbub)) = (
                self.t_dew_mix(fluids, x, p, rule),
                self.t_bubble_mix(fluids, x, p, rule),
            ) {
                return if t >= tdew {
                    Ok(Phase::Gas)
                } else if t <= tbub {
                    Ok(Phase::Liquid)
                } else {
                    Ok(Phase::TwoPhase)
                };
            }
            return Ok(Phase::Gas);
        }
        // Fallback validation: verify all active components exist in CoolProp.
        let _ = self.t_mix_ph(fluids, x, p, h, MixingRule::IDEAL)?;
        Ok(Phase::Gas)
    }

    fn t_dew_mix(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        // CoolProp: T_dew is the saturation temperature at Q=1.
        // update_common returns T as the first element.
        self.update_common(fluids, x, "PQ", p, 1.0)
            .map(|r| r.0)
    }

    fn t_bubble_mix(
        &self,
        fluids: &[&str],
        x: &[f64],
        p: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        self.update_common(fluids, x, "PQ", p, 0.0).map(|r| r.0)
    }

    fn isentropic(
        &self,
        fluid: &str,
        p_in: f64,
        h_in: f64,
        p_out: f64,
        _rule: MixingRule,
    ) -> Result<f64> {
        if Self::can_use_abstract_state(fluid) {
            let keys = CoolPropKeys::get();
            let handle_arc = self.handle(fluid)?;
            let guard = handle_arc.lock().unwrap_or_else(|e| e.into_inner());
            let handle = *guard;
            Self::state_update(handle, keys.hmass_p_inputs, h_in, p_in, fluid)?;
            let s_in = Self::state_output(handle, keys.smass, fluid)?;
            Self::state_update(handle, keys.p_smass_inputs, p_out, s_in, fluid)?;
            return Self::state_output(handle, keys.hmass, fluid);
        }
        let s_in = self.props_si("S", "P", p_in, "H", h_in, fluid)?;
        self.props_si("H", "P", p_out, "S", s_in, fluid)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // These tests only run when the `coolprop` feature is enabled AND the
    // CoolProp shared library is linkable. They are skipped in the default
    // (mock-only) build.
    #[test]
    #[cfg(feature = "coolprop")]
    fn coolprop_water_enthalpy_at_reference() {
        let b = CoolPropBackend::new();
        // Water at 1 bar, 298.15 K: enthalpy should be a positive, finite value.
        let h = b.h_pt("water", 101325.0, 298.15).unwrap();
        assert!(h.is_finite() && h > 0.0);
    }

    #[test]
    #[cfg(feature = "coolprop")]
    fn coolprop_unsupported_fluid_returns_err() {
        let b = CoolPropBackend::new();
        let u = "unobtainium_xyz";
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
        assert!(b.h_mix_pt(&[u], &[1.0], 1e5, 300.0, MixingRule::IDEAL).is_err());
        assert!(b.t_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.s_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.v_mix_ph(&[u], &[1.0], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.phase_mix_ph(&[u, "water"], &[0.5, 0.5], 1e5, 1e5, MixingRule::IDEAL).is_err());
        assert!(b.phase_mix_ph(&[u, "water"], &[0.5, 0.5], 1e5, 1e5, MixingRule::IDEAL_COND).is_err());
        assert!(b.t_dew_mix(&[u], &[1.0], 1e5, MixingRule::IDEAL_COND).is_err());
        assert!(b.t_bubble_mix(&[u], &[1.0], 1e5, MixingRule::IDEAL_COND).is_err());
        assert_eq!(b.molar_mass(u), 0.0);
    }

    #[test]
    #[cfg(feature = "coolprop")]
    fn coolprop_molar_mass_water() {
        let b = CoolPropBackend::new();
        // Water molar mass ~18.015 g/mol.
        let m = b.molar_mass("water");
        assert!((m - 18.015).abs() < 0.01);
    }

    #[test]
    #[cfg(feature = "coolprop")]
    fn coolprop_handle_zero_and_concurrent_shared_backend_are_thread_safe() {
        use rayon::prelude::*;

        let shared = CoolPropBackend::new();

        // First AbstractState handle created in this process can be handle `0`;
        // verify mixture update_common succeeds (would previously fail when h == 0).
        let ref_mix: Vec<f64> = (0..16)
            .map(|i| {
                let x_n2 = 0.2 + 0.04 * i as f64;
                let x_o2 = 1.0 - x_n2;
                let p = 1e5 + 5e4 * i as f64;
                let t = 300.0 + 10.0 * i as f64;
                shared
                    .update_common(&["N2", "O2"], &[x_n2, x_o2], "PT", p, t)
                    .expect("mixture AbstractState handle (including handle 0) must succeed")
                    .3
            })
            .collect();

        let ref_r134a: Vec<f64> = (0..16)
            .map(|i| shared.h_pt("R134a", 3e5 + 5e4 * i as f64, 310.0 + 2.0 * i as f64).unwrap())
            .collect();

        let ref_ha: Vec<f64> = (0..16)
            .map(|i| {
                shared
                    .ha_props_si("H", "T", 290.0 + i as f64, "P", 101_325.0, "R", 0.5)
                    .unwrap()
            })
            .collect();

        // Hammer the SAME shared `&CoolPropBackend` from parallel rayon workers
        // across PropsSI, HAPropsSI, and stateful AbstractState mixtures.
        let jobs: Vec<usize> = (0..128).collect();
        let par_out: Vec<(f64, f64, f64)> = jobs
            .par_iter()
            .map(|&k| {
                let i = k % 16;
                let x_n2 = 0.2 + 0.04 * i as f64;
                let x_o2 = 1.0 - x_n2;
                let p = 1e5 + 5e4 * i as f64;
                let t = 300.0 + 10.0 * i as f64;

                let h_mix = shared
                    .update_common(&["N2", "O2"], &[x_n2, x_o2], "PT", p, t)
                    .unwrap()
                    .3;
                let h_r134a = shared
                    .h_pt("R134a", 3e5 + 5e4 * i as f64, 310.0 + 2.0 * i as f64)
                    .unwrap();
                let h_ha = shared
                    .ha_props_si("H", "T", 290.0 + i as f64, "P", 101_325.0, "R", 0.5)
                    .unwrap();
                (h_mix, h_r134a, h_ha)
            })
            .collect();

        for (k, &(h_mix, h_r134a, h_ha)) in par_out.iter().enumerate() {
            let i = k % 16;
            assert!(
                (h_mix - ref_mix[i]).abs() / ref_mix[i].abs().max(1.0) < 1e-12,
                "concurrent mixture mismatch at k={k}: got {h_mix}, want {}",
                ref_mix[i]
            );
            assert!(
                (h_r134a - ref_r134a[i]).abs() / ref_r134a[i].abs().max(1.0) < 1e-12,
                "concurrent PropsSI mismatch at k={k}: got {h_r134a}, want {}",
                ref_r134a[i]
            );
            assert!(
                (h_ha - ref_ha[i]).abs() / ref_ha[i].abs().max(1.0) < 1e-12,
                "concurrent HAPropsSI mismatch at k={k}: got {h_ha}, want {}",
                ref_ha[i]
            );
        }
    }
}
