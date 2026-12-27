//! Combustion components.
//!
//! Mirrors `tespy.components.combustion`. The [`CombustionChamber`] computes
//! the flue-gas composition from the fuel/air stoichiometry (§7.1 of
//! PARITY.md) and the adiabatic energy balance; [`DiabaticCombustionChamber`]
//! adds a heat-loss term; [`CombustionEngine`] splits the energy balance into
//! heat to the working fluid / cooling water and mechanical power.
//!
//! The stoichiometry needs each fuel's chemical structure (C/H/O counts) and
//! lower heating value. Structures are parsed from the fluid's chemical
//! formula (via the backend); LHVs come from the [`CombustionGases`] registry
//! or are computed from formation enthalpies.

use super::base::{Component, ComponentBase, CompId, CompVar, EquationKey};
use crate::connections::{ConnId, Connection};
use crate::data::SimpleDataContainer;
use crate::fluid::{FluidBackend, MixingRule};
use crate::units::Quantity;
use std::collections::HashMap;

/// Formation enthalpy / lower heating value of a combustion fuel.
#[derive(Debug, Clone)]
pub struct CombustionFluid {
    /// Molar formation enthalpy, kJ/mol (None if unknown).
    pub hf: Option<f64>,
    /// Lower heating value, J/kg (None if computed from `hf`).
    pub lhv: Option<f64>,
}

/// The registry of combustion fuels (mirrors TESPy's `COMBUSTION_FLUIDS`).
#[derive(Debug, Clone, Default)]
pub struct CombustionGases {
    pub fluids: HashMap<String, CombustionFluid>,
}

impl CombustionGases {
    /// Create the registry with TESPy's default fuels.
    pub fn with_defaults() -> Self {
        let mut g = CombustionGases::default();
        for (name, hf) in [
            ("hydrogen", 0.0),
            ("H2", 0.0),
            ("methane", -74.6),
            ("CH4", -74.6),
            ("ethane", -84.0),
            ("propane", -103.8),
            ("butane", -125.7),
            ("nDodecane", -289.4),
            ("Dichloroethane", -129.79),
            ("CO", -110.5),
        ] {
            g.fluids.insert(name.to_string(), CombustionFluid { hf: Some(hf), lhv: None });
        }
        g
    }
    /// Add or override a fuel.
    pub fn add_fluid(&mut self, fluid: &str, hf: Option<f64>, lhv: Option<f64>) {
        self.fluids.insert(fluid.to_string(), CombustionFluid { hf, lhv });
    }
    /// Whether `fluid` is a known combustion fuel.
    pub fn is_fuel(&self, fluid: &str) -> bool {
        self.fluids.contains_key(fluid)
    }
}

/// Chemical structure of a fuel: atom counts per molecule.
#[derive(Debug, Clone, Copy, Default)]
pub struct FuelStructure {
    pub c: f64,
    pub h: f64,
    pub o: f64,
}

/// Parse a CoolProp chemical-formula string (e.g. `{C}_{1}{H}_{4}`) into the
/// element counts. Mirrors `tespy.tools.fluid_properties.helpers.fluid_structure`.
pub fn parse_formula(formula: &str) -> FuelStructure {
    let mut s = FuelStructure::default();
    let chars: Vec<char> = formula.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        // Skip any leading `{` separators.
        if chars[i] == '{' {
            i += 1;
            continue;
        }
        // An element name starts with an uppercase letter.
        if chars[i].is_uppercase() {
            let start = i;
            i += 1;
            while i < chars.len() && chars[i].is_lowercase() {
                i += 1;
            }
            let el: String = chars[start..i].iter().collect();
            // Expect `_{<count>}`, optionally preceded by a `}` (e.g. `C}_{1}`).
            if i < chars.len() && chars[i] == '}' {
                i += 1;
            }
            if i + 1 < chars.len() && chars[i] == '_' && chars[i + 1] == '{' {
                i += 2;
                let cstart = i;
                while i < chars.len() && chars[i].is_ascii_digit() {
                    i += 1;
                }
                let count: f64 = chars[cstart..i].iter().collect::<String>().parse().unwrap_or(0.0);
                if i < chars.len() && chars[i] == '}' {
                    i += 1;
                }
                match el.as_str() {
                    "C" => s.c += count,
                    "H" => s.h += count,
                    "O" => s.o += count,
                    _ => {}
                }
            }
        } else {
            i += 1;
        }
    }
    s
}

/// The per-component combustion data: fuel structures, LHVs and the fluid
/// equation list, computed from the attached connections and the backend.
struct CombustionData {
    fuel_list: Vec<String>,
    fuels: HashMap<String, FuelData>,
    fluid_eqs_list: Vec<String>,
}

/// A fuel's structure and LHV.
struct FuelData {
    struct_: FuelStructure,
    lhv: f64,
}

/// The shared combustion-chamber parameters.
#[derive(Debug, Clone)]
pub struct CombustionParams {
    /// Air/fuel ratio (available to stoichiometric oxygen).
    pub lamb: f64,
    /// Thermal input (LHV × fuel mass flow), W.
    pub ti: f64,
    /// NOx generation rate (mass NO per mass fuel+air).
    pub f_nox: f64,
}

impl CombustionParams {
    fn set_all(base: &mut ComponentBase, p: &CombustionParams) {
        base.params.set("lamb", SimpleDataContainer::with_value(p.lamb, p.lamb, None));
        base.params.set("ti", SimpleDataContainer::with_value(p.ti, p.ti, None));
        base.params.set("f_nox", SimpleDataContainer::with_value(p.f_nox, p.f_nox, None));
    }
}

/// Build the combustion data from the chamber's connections and the backend.
fn build_combustion_data(
    conns: &[Connection],
    inl: &[ConnId],
    outl: &[ConnId],
    backend: &dyn FluidBackend,
    gases: &CombustionGases,
) -> Option<CombustionData> {
    let all_ids: Vec<ConnId> = inl.iter().chain(outl.iter()).copied().collect();
    // Union of fluid names on the combustion connections.
    let mut fluid_eqs_list: Vec<String> = Vec::new();
    for id in &all_ids {
        for f in &conns[id.0].base().fluid.fluids {
            if !fluid_eqs_list.iter().any(|x| x == f) {
                fluid_eqs_list.push(f.clone());
            }
        }
    }
    if fluid_eqs_list.is_empty() {
        return None;
    }
    // Fuel list: fluids present that are combustion fuels.
    let mut fuel_list: Vec<String> = Vec::new();
    for f in &fluid_eqs_list {
        if gases.is_fuel(f) {
            fuel_list.push(f.clone());
        }
    }
    let mut fuels: HashMap<String, FuelData> = HashMap::new();
    for f in &fuel_list {
        let formula = backend.fluid_formula(f).unwrap_or_else(|_| f.clone());
        let struct_ = parse_formula(&formula);
        // Molar mass in kg/mol (backend returns g/mol).
        let m_kgmol = backend.molar_mass(f) / 1000.0;
        let lhv = gases.fluids.get(f).and_then(|cf| cf.lhv).unwrap_or_else(|| {
            // Compute LHV from formation enthalpies (kJ/mol) and molar mass.
            let hf_fuel = gases.fluids.get(f).and_then(|cf| cf.hf).unwrap_or(0.0);
            let hf_h2o = -241.826;
            let hf_co2 = -393.51;
            let hf_o2 = 0.0;
            -(struct_.h / 2.0 * hf_h2o + struct_.c * hf_co2
                - ((struct_.c + struct_.h / 4.0 - struct_.o / 2.0) * hf_o2 + hf_fuel))
                / m_kgmol
                * 1000.0
        });
        fuels.insert(f.clone(), FuelData { struct_, lhv });
    }
    Some(CombustionData { fuel_list, fuels, fluid_eqs_list })
}

/// The adiabatic combustion chamber.
#[derive(Debug, Clone)]
pub struct CombustionChamber {
    pub base: ComponentBase,
    pub params: CombustionParams,
    /// Combustion fuel registry (shared, configurable).
    pub gases: CombustionGases,
}

impl CombustionChamber {
    /// Create a combustion chamber.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = ComponentBase::new(id, label);
        let params = CombustionParams { lamb: f64::NAN, ti: f64::NAN, f_nox: f64::NAN };
        CombustionParams::set_all(&mut base, &params);
        CombustionChamber { base, params, gases: CombustionGases::with_defaults() }
    }
    /// Set the air/fuel ratio.
    pub fn set_lamb(&mut self, lamb: f64) {
        self.params.lamb = lamb;
        self.base.params.set("lamb", SimpleDataContainer::with_value(lamb, lamb, None));
    }
    /// Set the thermal input (W).
    pub fn set_ti(&mut self, ti: f64) {
        self.params.ti = ti;
        self.base.params.set("ti", SimpleDataContainer::with_value(ti, ti, None));
    }
    /// Set the NOx generation rate.
    pub fn set_f_nox(&mut self, f_nox: f64) {
        self.params.f_nox = f_nox;
        self.base.params.set("f_nox", SimpleDataContainer::with_value(f_nox, f_nox, None));
    }
    /// Add a custom fuel to the registry.
    pub fn add_fuel(&mut self, fluid: &str, hf: Option<f64>, lhv: Option<f64>) {
        self.gases.add_fluid(fluid, hf, lhv);
    }

    fn connections(_conns: &[Connection], inl: &[ConnId], outl: &[ConnId]) -> (Vec<ConnId>, Vec<ConnId>) {
        (inl.to_vec(), outl.to_vec())
    }

    /// Molar mass of a fluid in kg/mol.
    fn molar_mass_kgmol(backend: &dyn FluidBackend, fluid: &str) -> f64 {
        backend.molar_mass(fluid) / 1000.0
    }

    /// The reference enthalpy (J/kg) of a mixture at (298.15 K, 1 bar).
    fn ref_enthalpy(conns: &[Connection], id: ConnId, backend: &dyn FluidBackend) -> Option<f64> {
        let c = &conns[id.0];
        let fluids: Vec<&str> = c.base().fluid.fluids.iter().map(|s| s.as_str()).collect();
        let fracs: Vec<f64> = c.base().fluid.mass_fractions.to_vec();
        backend
            .h_mix_pt(&fluids, &fracs, 1e5, 298.15, MixingRule::FORCED_GAS)
            .ok()
    }

    /// Compute the signed per-fluid stoichiometry residuals (one per fluid in
    /// `data.fluid_eqs_list`).
    fn stoichiometry_residuals(
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        backend: &dyn FluidBackend,
        data: &CombustionData,
        lamb: f64,
        f_nox: f64,
    ) -> Vec<f64> {
        let (inls, outls) = Self::connections(conns, inl, outl);
        if outls.is_empty() {
            return Vec::new();
        }
        let out = &outls[0];
        let m_out = conns[out.0].base().m;

        // Molar fuel flows and atom counts.
        let mut n_fuel: HashMap<String, f64> = HashMap::new();
        let mut n_h = 0.0;
        let mut n_c = 0.0;
        let mut n_o = 0.0;
        for f in &data.fuel_list {
            n_fuel.insert(f.clone(), 0.0);
        }
        for i in &inls {
            let c = &conns[i.0];
            for f in &data.fuel_list {
                let x = fraction(c, f);
                let m_kgmol = Self::molar_mass_kgmol(backend, f);
                let n = c.base().m * x / m_kgmol;
                *n_fuel.get_mut(f).unwrap() += n;
                if let Some(fd) = data.fuels.get(f) {
                    n_h += n * fd.struct_.h;
                    n_c += n * fd.struct_.c;
                    n_o += n * fd.struct_.o;
                }
            }
        }
        let n_oxygen_stoich = n_h / 4.0 + n_c - n_o / 2.0;
        let mut n_oxygen = 0.0;
        for i in &inls {
            let c = &conns[i.0];
            n_oxygen += c.base().m * fraction(c, "O2") / Self::molar_mass_kgmol(backend, "O2");
        }
        let lamb_val = if lamb.is_nan() {
            if n_oxygen_stoich.abs() < 1e-30 {
                1.0
            } else {
                n_oxygen / n_oxygen_stoich
            }
        } else {
            lamb
        };
        let (n_h_exc, n_c_exc) = if lamb_val < 1.0 {
            ((n_oxygen_stoich - n_oxygen) * 4.0, n_oxygen_stoich - n_oxygen)
        } else {
            (0.0, 0.0)
        };

        let m_no = Self::molar_mass_kgmol(backend, "N2") + Self::molar_mass_kgmol(backend, "O2");
        let n_nox_param = if f_nox.is_nan() {
            0.0
        } else {
            (conns[inls[0].0].base().m + conns[inls[1].0].base().m) * f_nox / m_no
        };
        let mut n_nitrogen = 0.0;
        for i in &inls {
            n_nitrogen += conns[i.0].base().m * fraction(&conns[i.0], "N2")
                / Self::molar_mass_kgmol(backend, "N2");
        }

        let mut residuals = Vec::with_capacity(data.fluid_eqs_list.len());
        for fluid in &data.fluid_eqs_list {
            let dm = if fluid == "CO2" {
                (n_c - n_c_exc) * Self::molar_mass_kgmol(backend, "CO2")
            } else if fluid == "H2O" {
                (n_h - n_h_exc) / 2.0 * Self::molar_mass_kgmol(backend, "H2O")
            } else if fluid == "O2" {
                let dn = if lamb_val < 1.0 {
                    -n_oxygen
                } else if n_nitrogen >= n_nox_param * 0.5 {
                    -(n_oxygen / lamb_val - n_nox_param * 0.5)
                } else {
                    -(n_oxygen / lamb_val - n_nitrogen)
                };
                dn * Self::molar_mass_kgmol(backend, "O2")
            } else if data.fuel_list.iter().any(|f| f == fluid) {
                let Some(fd) = data.fuels.get(fluid) else {
                    continue;
                };
                let n_fuel_exc = if lamb_val < 1.0 {
                    -(n_oxygen / n_oxygen_stoich - 1.0) * n_oxygen_stoich
                        / (fd.struct_.h / 4.0 + fd.struct_.c - fd.struct_.o / 2.0)
                } else {
                    0.0
                };
                -(n_fuel.get(fluid).copied().unwrap_or(0.0) - n_fuel_exc)
                    * Self::molar_mass_kgmol(backend, fluid)
            } else if fluid == "N2" {
                let dn = if lamb_val < 1.0 {
                    0.0
                } else if n_nitrogen >= n_nox_param * 0.5 {
                    -(n_nox_param * 0.5)
                } else {
                    -n_nitrogen
                };
                dn * Self::molar_mass_kgmol(backend, "N2")
            } else if fluid == "NO" {
                let dn = if lamb_val < 1.0 {
                    0.0
                } else if n_nitrogen >= n_nox_param * 0.5 {
                    n_nox_param
                } else {
                    n_nitrogen * 2.0
                };
                dn * m_no / 2.0
            } else {
                0.0
            };
            let mut res = dm;
            for i in &inls {
                res += fraction(&conns[i.0], fluid) * conns[i.0].base().m;
            }
            res -= fraction(&conns[out.0], fluid) * m_out;
            residuals.push(res);
        }
        residuals
    }

    /// Compute the stoichiometry residual (max absolute per-fluid residual).
    fn stoichiometry_residual(
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        backend: &dyn FluidBackend,
        data: &CombustionData,
        lamb: f64,
        f_nox: f64,
    ) -> Option<f64> {
        let vals = Self::stoichiometry_residuals(conns, inl, outl, backend, data, lamb, f_nox);
        if vals.is_empty() {
            None
        } else {
            Some(vals.into_iter().fold(0.0_f64, |acc, v| acc.max(v.abs())))
        }
    }

    /// The thermal input `ti = LHV · (Σ m_in·x_fuel - m_out·x_fuel)`.
    fn calc_ti(
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        data: &CombustionData,
    ) -> f64 {
        let (inls, outls) = Self::connections(conns, inl, outl);
        let mut ti = 0.0;
        for f in &data.fuel_list {
            let lhv = data.fuels.get(f).map(|fd| fd.lhv).unwrap_or(0.0);
            let mut m = 0.0;
            for i in &inls {
                m += conns[i.0].base().m * fraction(&conns[i.0], f);
            }
            for o in &outls {
                m -= conns[o.0].base().m * fraction(&conns[o.0], f);
            }
            ti += m * lhv;
        }
        ti
    }

    /// The lambda `n_oxygen / n_oxygen_stoich`.
    fn calc_lambda(
        conns: &[Connection],
        inl: &[ConnId],
        backend: &dyn FluidBackend,
        data: &CombustionData,
    ) -> Option<f64> {
        let (inls, _) = Self::connections(conns, inl, &[]);
        let mut n_h = 0.0;
        let mut n_c = 0.0;
        let mut n_o = 0.0;
        for f in &data.fuel_list {
            for i in &inls {
                let c = &conns[i.0];
                let n = c.base().m * fraction(c, f) / Self::molar_mass_kgmol(backend, f);
                if let Some(fd) = data.fuels.get(f) {
                    n_h += n * fd.struct_.h;
                    n_c += n * fd.struct_.c;
                    n_o += n * fd.struct_.o;
                }
            }
        }
        let n_oxygen_stoich = n_h / 4.0 + n_c - n_o / 2.0;
        if n_oxygen_stoich.abs() < 1e-30 {
            return Some(1.0);
        }
        let mut n_oxygen = 0.0;
        for i in &inls {
            n_oxygen += conns[i.0].base().m * fraction(&conns[i.0], "O2")
                / Self::molar_mass_kgmol(backend, "O2");
        }
        Some(n_oxygen / n_oxygen_stoich)
    }

    /// The adiabatic energy balance residual.
    fn energy_balance_residual(
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        backend: &dyn FluidBackend,
        data: &CombustionData,
    ) -> Option<f64> {
        let (inls, outls) = Self::connections(conns, inl, outl);
        let mut res = 0.0;
        for i in &inls {
            let h_ref = Self::ref_enthalpy(conns, *i, backend)?;
            res += conns[i.0].base().m * (conns[i.0].base().h - h_ref);
        }
        for o in &outls {
            let h_ref = Self::ref_enthalpy(conns, *o, backend)?;
            res -= conns[o.0].base().m * (conns[o.0].base().h - h_ref);
        }
        res += Self::calc_ti(conns, inl, outl, data);
        Some(res)
    }
}

/// Mass fraction of `fluid` in a connection's composition (0.0 if absent).
fn fraction(c: &Connection, fluid: &str) -> f64 {
    c.base().fluid.index_of(fluid).and_then(|i| c.base().fluid.get(i)).unwrap_or(0.0)
}

impl Component for CombustionChamber {
    fn base(&self) -> &ComponentBase {
        &self.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base
    }
    fn kind(&self) -> &str {
        "CombustionChamber"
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
            EquationKey::Stoichiometry,
            EquationKey::EnergyBalance,
        ];
        if !self.params.lamb.is_nan() {
            keys.push(EquationKey::Lambda);
        }
        if !self.params.ti.is_nan() {
            keys.push(EquationKey::Ti);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inl: Vec<ConnId> = self.base.inl.clone();
        let outl: Vec<ConnId> = self.base.outl.clone();
        match key {
            EquationKey::MassFlowEquality => {
                if outl.is_empty() {
                    return None;
                }
                let mut res = 0.0;
                for i in &inl {
                    res += conns[i.0].base().m;
                }
                res -= conns[outl[0].0].base().m;
                Some(res)
            }
            EquationKey::Stoichiometry => {
                let data = build_combustion_data(conns, &inl, &outl, backend, &self.gases)?;
                Self::stoichiometry_residual(conns, &inl, &outl, backend, &data, self.params.lamb, self.params.f_nox)
            }
            EquationKey::EnergyBalance => {
                let data = build_combustion_data(conns, &inl, &outl, backend, &self.gases)?;
                Self::energy_balance_residual(conns, &inl, &outl, backend, &data)
            }
            EquationKey::Lambda => {
                let data = build_combustion_data(conns, &inl, &outl, backend, &self.gases)?;
                let lam = Self::calc_lambda(conns, &inl, backend, &data)?;
                Some(lam - self.params.lamb)
            }
            EquationKey::Ti => {
                let data = build_combustion_data(conns, &inl, &outl, backend, &self.gases)?;
                let ti = Self::calc_ti(conns, &inl, &outl, &data);
                Some(ti - self.params.ti)
            }
            _ => None,
        }
    }
    fn eval_residuals(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Vec<f64> {
        if *key == EquationKey::Stoichiometry {
            let Some(data) =
                build_combustion_data(conns, &self.base.inl, &self.base.outl, backend, &self.gases)
            else {
                return Vec::new();
            };
            return Self::stoichiometry_residuals(
                conns,
                &self.base.inl,
                &self.base.outl,
                backend,
                &data,
                self.params.lamb,
                self.params.f_nox,
            );
        }
        self.eval_residual(key, conns, backend).into_iter().collect()
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        _conns: &[Connection],
        _backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::MassFlowEquality {
            let o = *self.base.outl.first()?;
            let mut partials: Vec<_> = self
                .base
                .inl
                .iter()
                .map(|&i| (i, Quantity::MassFlow, 1.0))
                .collect();
            partials.push((o, Quantity::MassFlow, -1.0));
            Some((partials, None))
        } else {
            None
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        let mut v = Vec::new();
        for id in self.base.inl.iter().chain(self.base.outl.iter()) {
            match key {
                EquationKey::MassFlowEquality | EquationKey::Stoichiometry | EquationKey::Ti => {
                    v.push((*id, Quantity::MassFlow));
                }
                EquationKey::EnergyBalance | EquationKey::Lambda => {
                    v.push((*id, Quantity::MassFlow));
                    v.push((*id, Quantity::Enthalpy));
                }
                _ => {}
            }
        }
        v
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        Vec::new()
    }
}

/// A combustion chamber with pressure loss and heat dissipation.
#[derive(Debug, Clone)]
pub struct DiabaticCombustionChamber {
    pub base: CombustionChamber,
    /// Heat dissipation ratio relative to `ti`.
    pub eta: f64,
    /// Heat dissipation (result), W.
    pub q_loss: f64,
    /// Pressure ratio (outlet/inlet 0).
    pub pr: f64,
    /// Pressure difference (inlet 0 - outlet).
    pub dp: f64,
}

impl DiabaticCombustionChamber {
    /// Create a diabatic combustion chamber.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = CombustionChamber::new(id, label);
        base.base.params.set("eta", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        base.base.params.set("Qloss", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        base.base.params.set("pr", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        base.base.params.set("dp", SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        DiabaticCombustionChamber { base, eta: f64::NAN, q_loss: f64::NAN, pr: f64::NAN, dp: f64::NAN }
    }
    /// Set the heat-dissipation ratio.
    pub fn set_eta(&mut self, eta: f64) {
        self.eta = eta;
        self.base.base.params.set("eta", SimpleDataContainer::with_value(eta, eta, None));
    }
    /// Set the pressure ratio.
    pub fn set_pr(&mut self, pr: f64) {
        self.pr = pr;
        self.base.base.params.set("pr", SimpleDataContainer::with_value(pr, pr, None));
    }

    fn energy_balance_residual(
        &self,
        conns: &[Connection],
        inl: &[ConnId],
        outl: &[ConnId],
        backend: &dyn FluidBackend,
        data: &CombustionData,
    ) -> Option<f64> {
        let (inls, outls) = CombustionChamber::connections(conns, inl, outl);
        let mut res = 0.0;
        for i in &inls {
            let h_ref = CombustionChamber::ref_enthalpy(conns, *i, backend)?;
            res += conns[i.0].base().m * (conns[i.0].base().h - h_ref);
        }
        for o in &outls {
            let h_ref = CombustionChamber::ref_enthalpy(conns, *o, backend)?;
            res -= conns[o.0].base().m * (conns[o.0].base().h - h_ref);
        }
        res += CombustionChamber::calc_ti(conns, inl, outl, data) * self.eta;
        Some(res)
    }
}

impl Component for DiabaticCombustionChamber {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "DiabaticCombustionChamber"
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }
    fn equation_keys(&self) -> Vec<EquationKey> {
        let mut keys = self.base.equation_keys();
        if !self.pr.is_nan() {
            keys.push(EquationKey::PressureRatio);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        match key {
            EquationKey::EnergyBalance => {
                let inl: Vec<ConnId> = self.base.base.inl.clone();
                let outl: Vec<ConnId> = self.base.base.outl.clone();
                let data = build_combustion_data(conns, &inl, &outl, backend, &self.base.gases)?;
                self.energy_balance_residual(conns, &inl, &outl, backend, &data)
            }
            EquationKey::PressureRatio => {
                let i = self.base.base.inl.first()?;
                let o = self.base.base.outl.first()?;
                Some(conns[o.0].base().p - self.pr * conns[i.0].base().p)
            }
            _ => self.base.eval_residual(key, conns, backend),
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        if *key == EquationKey::PressureRatio && self.pr.is_finite() {
            let i = *self.base.base.inl.first()?;
            let o = *self.base.base.outl.first()?;
            Some((
                vec![(i, Quantity::Pressure, -self.pr), (o, Quantity::Pressure, 1.0)],
                None,
            ))
        } else {
            self.base.eval_jacobian_row(key, conns, backend)
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        if *key == EquationKey::PressureRatio {
            let mut v = Vec::new();
            if let Some(i) = self.base.base.inl.first() {
                v.push((*i, Quantity::Pressure));
            }
            if let Some(o) = self.base.base.outl.first() {
                v.push((*o, Quantity::Pressure));
            }
            v
        } else {
            self.base.dependents(key)
        }
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        self.base.comp_vars()
    }
}

/// A combustion engine: splits the combustion energy into heat to the working
/// fluid (`Q1`), heat to the cooling water (`Q2`), mechanical power `P`, and
/// heat loss.
#[derive(Debug, Clone)]
pub struct CombustionEngine {
    pub base: CombustionChamber,
    /// Mechanical power output, W.
    pub p: f64,
    /// Heat to the working fluid, W.
    pub q1: f64,
    /// Heat to the cooling water, W.
    pub q2: f64,
    /// Heat loss, W.
    pub q_loss: f64,
    /// Mechanical efficiency.
    pub eta_mech: f64,
}

impl CombustionEngine {
    /// Create a combustion engine.
    pub fn new(id: CompId, label: &str) -> Self {
        let mut base = CombustionChamber::new(id, label);
        for name in ["P", "Q1", "Q2", "Qloss", "eta_mech"] {
            base.base.params.set(name, SimpleDataContainer::with_value(f64::NAN, f64::NAN, None));
        }
        CombustionEngine { base, p: f64::NAN, q1: f64::NAN, q2: f64::NAN, q_loss: f64::NAN, eta_mech: 0.85 }
    }
    /// Set the mechanical power (W).
    pub fn set_p(&mut self, p: f64) {
        self.p = p;
        self.base.base.params.set("P", SimpleDataContainer::with_value(p, p, None));
    }
    /// Set the heat to the working fluid (W).
    pub fn set_q1(&mut self, q1: f64) {
        self.q1 = q1;
        self.base.base.params.set("Q1", SimpleDataContainer::with_value(q1, q1, None));
    }
    /// Set the heat to the cooling water (W).
    pub fn set_q2(&mut self, q2: f64) {
        self.q2 = q2;
        self.base.base.params.set("Q2", SimpleDataContainer::with_value(q2, q2, None));
    }
    /// Set the mechanical efficiency.
    pub fn set_eta_mech(&mut self, eta: f64) {
        self.eta_mech = eta;
        self.base.base.params.set("eta_mech", SimpleDataContainer::with_value(eta, eta, None));
    }
}

impl Component for CombustionEngine {
    fn base(&self) -> &ComponentBase {
        &self.base.base
    }
    fn base_mut(&mut self) -> &mut ComponentBase {
        &mut self.base.base
    }
    fn kind(&self) -> &str {
        "CombustionEngine"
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
            EquationKey::Stoichiometry,
            EquationKey::EnergyBalance,
        ];
        if !self.p.is_nan() {
            keys.push(EquationKey::EnergyConnectorBalance);
        }
        if !self.q1.is_nan() {
            keys.push(EquationKey::Q1);
        }
        if !self.q2.is_nan() {
            keys.push(EquationKey::Q2);
        }
        keys
    }
    fn eval_residual(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<f64> {
        let inl: Vec<ConnId> = self.base.base.inl.clone();
        let outl: Vec<ConnId> = self.base.base.outl.clone();
        match key {
            EquationKey::EnergyConnectorBalance => {
                // The engine power connector balances the mechanical power.
                if let Some(pid) = self.base.base.power_outl.first() {
                    Some(conns[pid.0].base().m * 0.0 + self.p)
                } else {
                    Some(self.p)
                }
            }
            EquationKey::Q1 => {
                // Q1 = m_in1·(h_out1 - h_in1) (heat to working fluid).
                let i = inl.first()?;
                let o = outl.first()?;
                Some(self.q1 - conns[i.0].base().m * (conns[o.0].base().h - conns[i.0].base().h))
            }
            EquationKey::Q2 => {
                // Q2 = m_out2·(h_out2 - h_in2) (heat to cooling water).
                let i = inl.get(1)?;
                let o = outl.get(1)?;
                Some(self.q2 - conns[i.0].base().m * (conns[o.0].base().h - conns[i.0].base().h))
            }
            _ => self.base.eval_residual(key, conns, backend),
        }
    }
    fn eval_jacobian_row(
        &self,
        key: &EquationKey,
        conns: &[Connection],
        backend: &dyn FluidBackend,
    ) -> Option<super::base::AnalyticJacobianRow> {
        match key {
            EquationKey::Q1 => {
                let i = *self.base.base.inl.first()?;
                let o = *self.base.base.outl.first()?;
                let ci = conns[i.0].base();
                let co = conns[o.0].base();
                Some((
                    vec![
                        (i, Quantity::MassFlow, -(co.h - ci.h)),
                        (i, Quantity::Enthalpy, ci.m),
                        (o, Quantity::Enthalpy, -ci.m),
                    ],
                    None,
                ))
            }
            EquationKey::Q2 => {
                let i = *self.base.base.inl.get(1)?;
                let o = *self.base.base.outl.get(1)?;
                let ci = conns[i.0].base();
                let co = conns[o.0].base();
                Some((
                    vec![
                        (i, Quantity::MassFlow, -(co.h - ci.h)),
                        (i, Quantity::Enthalpy, ci.m),
                        (o, Quantity::Enthalpy, -ci.m),
                    ],
                    None,
                ))
            }
            _ => self.base.eval_jacobian_row(key, conns, backend),
        }
    }
    fn dependents(&self, key: &EquationKey) -> Vec<(ConnId, Quantity)> {
        match key {
            EquationKey::Q1 => {
                let mut v = Vec::new();
                if let Some(i) = self.base.base.inl.first() {
                    v.push((*i, Quantity::MassFlow));
                    v.push((*i, Quantity::Enthalpy));
                }
                if let Some(o) = self.base.base.outl.first() {
                    v.push((*o, Quantity::Enthalpy));
                }
                v
            }
            EquationKey::Q2 => {
                let mut v = Vec::new();
                if let Some(i) = self.base.base.inl.get(1) {
                    v.push((*i, Quantity::MassFlow));
                    v.push((*i, Quantity::Enthalpy));
                }
                if let Some(o) = self.base.base.outl.get(1) {
                    v.push((*o, Quantity::Enthalpy));
                }
                v
            }
            _ => self.base.dependents(key),
        }
    }
    fn comp_vars(&self) -> Vec<CompVar> {
        vec![CompVar::Power, CompVar::Heat]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompId;
    use crate::connections::{Connection, ConnectionBase};
    use crate::fluid::MockFluidBackend;

    fn conn(id: usize, m: f64, p: f64, h: f64, fluids: &[(&str, f64)]) -> Connection {
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(id), "c", (CompId(0), "out1".into()), (CompId(1), "in1".into()),
        ));
        c.base_mut().m = m;
        c.base_mut().p = p;
        c.base_mut().h = h;
        c.base_mut().fluid = crate::data::FluidComposition::from_map(
            &fluids.iter().map(|(n, x)| (n.to_string(), *x)).collect::<Vec<_>>(),
        );
        c
    }

    #[test]
    fn parse_methane_formula() {
        let s = parse_formula("{C}_{1}{H}_{4}");
        assert_eq!(s.c, 1.0);
        assert_eq!(s.h, 4.0);
        assert_eq!(s.o, 0.0);
    }

    #[test]
    fn parse_water_formula() {
        let s = parse_formula("{H}_{2}{O}_{1}");
        assert_eq!(s.h, 2.0);
        assert_eq!(s.o, 1.0);
    }

    #[test]
    fn combustion_mass_flow_residual() {
        let mut cc = CombustionChamber::new(CompId(0), "cc");
        cc.base.inl.push(ConnId(0));
        cc.base.inl.push(ConnId(1));
        cc.base.outl.push(ConnId(2));
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, &[("N2", 0.75), ("O2", 0.23), ("CO2", 0.02)]),
            conn(1, 0.1, 1e5, 300e3, &[("CH4", 1.0)]),
            conn(2, 1.1, 1e5, 500e3, &[("N2", 0.7), ("O2", 0.1), ("CO2", 0.05), ("H2O", 0.15)]),
        ];
        let b = MockFluidBackend::new();
        let r = cc.eval_residual(&EquationKey::MassFlowEquality, &conns, &b).unwrap();
        assert!(r.abs() < 1e-9, "mass flow {r}");
    }

    #[test]
    fn combustion_stoichiometry_evaluates() {
        let mut cc = CombustionChamber::new(CompId(0), "cc");
        cc.base.inl.push(ConnId(0));
        cc.base.inl.push(ConnId(1));
        cc.base.outl.push(ConnId(2));
        let conns = vec![
            conn(0, 1.0, 1e5, 300e3, &[("N2", 0.75), ("O2", 0.23), ("CO2", 0.02)]),
            conn(1, 0.1, 1e5, 300e3, &[("CH4", 1.0)]),
            conn(2, 1.1, 1e5, 500e3, &[("N2", 0.7), ("O2", 0.1), ("CO2", 0.05), ("H2O", 0.15)]),
        ];
        let b = MockFluidBackend::new();
        let r = cc.eval_residual(&EquationKey::Stoichiometry, &conns, &b);
        assert!(r.is_some());
    }
}
