//! Unit handling and quantity definitions.
//!
//! TESPy carries a global [`Units`] object that maps each *quantity* (mass
//! flow, pressure, enthalpy, …) to a display unit and knows the SI conversion
//! factor. Connection and component parameters store values in SI internally
//! and expose a display value via `val` vs `val_SI`.
//!
//! This module provides the [`Quantity`] enum, the [`Units`] container and the
//! [`SI_UNITS`] default set. Conversion factors follow TESPy's
//! `global_vars.py` definitions exactly (DIRECTIVES.md §4).

mod quantities;

pub use quantities::Quantity;

/// A unit specification: a factor that converts a value in the *base* SI unit
/// to the display unit, plus the display string.
///
/// For a quantity stored in SI base units, `display = si_value / factor` and
/// `si_value = display * factor`. TESPy's `Unit` objects carry exactly this
/// `factor` (and a `unit` string).
#[derive(Debug, Clone, PartialEq)]
pub struct Unit {
    /// Conversion factor: `display_value * factor == si_value`.
    pub factor: f64,
    /// Display string, e.g. `"bar"`, `"kJ/kg"`.
    pub unit: &'static str,
}

/// The set of units for every [`Quantity`].
///
/// TESPy's `Units` object is a plain attribute container; this is the Rust
/// equivalent. Each entry maps a [`Quantity`] to its [`Unit`].
#[derive(Debug, Clone, PartialEq)]
pub struct Units {
    pub mass_flow: Unit,
    pub pressure: Unit,
    pub pressure_difference: Unit,
    pub enthalpy: Unit,
    pub temperature: Unit,
    pub temperature_difference: Unit,
    pub entropy: Unit,
    pub specific_volume: Unit,
    pub power: Unit,
    pub heat_transfer: Unit,
    pub volume_flow: Unit,
    pub frequency: Unit,
    pub angle: Unit,
}

impl Units {
    /// Default units matching TESPy's `Network` defaults
    /// (`degC`, `bar`, `kJ/kg`, `kg/s`, `W`, …).
    pub fn default_tespy() -> Self {
        SI_UNITS()
    }

    /// Return the conversion factor for a quantity.
    pub fn factor(&self, q: Quantity) -> f64 {
        match q {
            Quantity::MassFlow => self.mass_flow.factor,
            Quantity::Pressure => self.pressure.factor,
            Quantity::PressureDifference => self.pressure_difference.factor,
            Quantity::Enthalpy => self.enthalpy.factor,
            Quantity::Temperature => self.temperature.factor,
            Quantity::TemperatureDifference => self.temperature_difference.factor,
            Quantity::Entropy => self.entropy.factor,
            Quantity::SpecificVolume => self.specific_volume.factor,
            Quantity::Power => self.power.factor,
            Quantity::HeatTransfer => self.heat_transfer.factor,
            Quantity::VolumeFlow => self.volume_flow.factor,
            Quantity::Frequency => self.frequency.factor,
            Quantity::Angle => self.angle.factor,
        }
    }

    /// Return the display unit string for a quantity.
    pub fn unit_string(&self, q: Quantity) -> &'static str {
        match q {
            Quantity::MassFlow => self.mass_flow.unit,
            Quantity::Pressure => self.pressure.unit,
            Quantity::PressureDifference => self.pressure_difference.unit,
            Quantity::Enthalpy => self.enthalpy.unit,
            Quantity::Temperature => self.temperature.unit,
            Quantity::TemperatureDifference => self.temperature_difference.unit,
            Quantity::Entropy => self.entropy.unit,
            Quantity::SpecificVolume => self.specific_volume.unit,
            Quantity::Power => self.power.unit,
            Quantity::HeatTransfer => self.heat_transfer.unit,
            Quantity::VolumeFlow => self.volume_flow.unit,
            Quantity::Frequency => self.frequency.unit,
            Quantity::Angle => self.angle.unit,
        }
    }

    /// Convert a display value to its SI base value (handles `degC` / `C` temperature offset).
    pub fn to_si(&self, q: Quantity, display: f64) -> f64 {
        if q == Quantity::Temperature && matches!(self.temperature.unit, "degC" | "C" | "°C") {
            display + 273.15
        } else {
            display * self.factor(q)
        }
    }

    /// Convert an SI base value to its display value (handles `degC` / `C` temperature offset).
    pub fn to_display(&self, q: Quantity, si: f64) -> f64 {
        if q == Quantity::Temperature && matches!(self.temperature.unit, "degC" | "C" | "°C") {
            si - 273.15
        } else {
            si / self.factor(q)
        }
    }
}

/// Convert an engineering value in `unit` to SI base units (`Pa`, `K`, `J/kg`,
/// `kg/s`, `W`, `J/(kg·K)`).
pub fn convert_to_si(q: Quantity, value: f64, unit: &str) -> Result<f64, String> {
    let u = unit.trim();
    match q {
        Quantity::Pressure | Quantity::PressureDifference => match u {
            "Pa" => Ok(value),
            "kPa" => Ok(value * 1e3),
            "bar" => Ok(value * 1e5),
            "mbar" => Ok(value * 1e2),
            "MPa" => Ok(value * 1e6),
            "psi" => Ok(value * 6_894.757_293_168),
            "atm" => Ok(value * 101_325.0),
            _ => Err(format!("unsupported pressure unit '{u}'")),
        },
        Quantity::Temperature => match u {
            "K" => Ok(value),
            "C" | "degC" | "°C" => Ok(value + 273.15),
            "F" | "degF" | "°F" => Ok((value - 32.0) * 5.0 / 9.0 + 273.15),
            _ => Err(format!("unsupported temperature unit '{u}'")),
        },
        Quantity::TemperatureDifference => match u {
            "K" | "C" | "degC" | "°C" => Ok(value),
            "F" | "degF" | "°F" => Ok(value * 5.0 / 9.0),
            _ => Err(format!("unsupported temperature-difference unit '{u}'")),
        },
        Quantity::Enthalpy => match u {
            "J/kg" => Ok(value),
            "kJ/kg" => Ok(value * 1e3),
            "MJ/kg" => Ok(value * 1e6),
            _ => Err(format!("unsupported enthalpy unit '{u}'")),
        },
        Quantity::Entropy => match u {
            "J/kg/K" | "J/(kg*K)" => Ok(value),
            "kJ/kg/K" | "kJ/(kg*K)" => Ok(value * 1e3),
            _ => Err(format!("unsupported entropy unit '{u}'")),
        },
        Quantity::MassFlow => match u {
            "kg/s" => Ok(value),
            "g/s" => Ok(value * 1e-3),
            "kg/min" => Ok(value / 60.0),
            "kg/h" => Ok(value / 3600.0),
            "t/h" => Ok(value * 1000.0 / 3600.0),
            _ => Err(format!("unsupported mass-flow unit '{u}'")),
        },
        Quantity::Power | Quantity::HeatTransfer => match u {
            "W" => Ok(value),
            "kW" => Ok(value * 1e3),
            "MW" => Ok(value * 1e6),
            _ => Err(format!("unsupported power unit '{u}'")),
        },
        _ => Ok(value),
    }
}

/// Convert an SI base value into the requested display `unit`.
pub fn convert_from_si(q: Quantity, si_value: f64, unit: &str) -> Result<f64, String> {
    let u = unit.trim();
    match q {
        Quantity::Temperature => match u {
            "K" => Ok(si_value),
            "C" | "degC" | "°C" => Ok(si_value - 273.15),
            "F" | "degF" | "°F" => Ok((si_value - 273.15) * 9.0 / 5.0 + 32.0),
            _ => Err(format!("unsupported temperature unit '{u}'")),
        },
        _ => {
            let factor = convert_to_si(q, 1.0, u)?;
            Ok(si_value / factor)
        }
    }
}

/// TESPy's default unit set (from `global_vars.py` / `Units` defaults).
///
/// Factors are chosen so that `display * factor = SI_base`:
/// - mass flow: 1 kg/s → factor 1.0
/// - pressure: 1 bar = 1e5 Pa → factor 1e5
/// - pressure difference: 1 bar = 1e5 Pa → factor 1e5
/// - enthalpy: 1 kJ/kg = 1000 J/kg → factor 1000
/// - temperature: 1 °C = 1 K (offset handled by the fluid backend) → factor 1.0
/// - temperature difference: 1 °C = 1 K → factor 1.0
/// - entropy: 1 kJ/(kg·K) = 1000 J/(kg·K) → factor 1000
/// - specific volume: 1 m³/kg → factor 1.0
/// - power: 1 W = 1 W → factor 1.0
/// - heat transfer: 1 kW = 1000 W → factor 1000
/// - volume flow: 1 m³/s → factor 1.0
/// - frequency: 1 Hz = 1 1/s → factor 1.0
/// - angle: 1 ° = π/180 rad → factor 0.017453292519943295
#[allow(non_snake_case)]
pub fn SI_UNITS() -> Units {
    Units {
        mass_flow: Unit { factor: 1.0, unit: "kg/s" },
        pressure: Unit { factor: 1e5, unit: "bar" },
        pressure_difference: Unit { factor: 1e5, unit: "bar" },
        enthalpy: Unit { factor: 1000.0, unit: "kJ/kg" },
        temperature: Unit { factor: 1.0, unit: "degC" },
        temperature_difference: Unit { factor: 1.0, unit: "degC" },
        entropy: Unit { factor: 1000.0, unit: "kJ/kg/K" },
        specific_volume: Unit { factor: 1.0, unit: "m3/kg" },
        power: Unit { factor: 1.0, unit: "W" },
        heat_transfer: Unit { factor: 1000.0, unit: "kW" },
        volume_flow: Unit { factor: 1.0, unit: "m3/s" },
        frequency: Unit { factor: 1.0, unit: "1/s" },
        angle: Unit { factor: std::f64::consts::PI / 180.0, unit: "deg" },
    }
}

// Convenience: a lazily-available static default. `Units` is `Clone` so
// callers that want to mutate should clone it first.
impl Default for Units {
    fn default() -> Self {
        SI_UNITS()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_units_match_tespy() {
        let u = Units::default_tespy();
        assert_eq!(u.mass_flow.factor, 1.0);
        assert_eq!(u.pressure.factor, 1e5);
        assert_eq!(u.enthalpy.factor, 1000.0);
        assert_eq!(u.heat_transfer.factor, 1000.0);
    }

    #[test]
    fn si_conversion_roundtrip() {
        let u = Units::default_tespy();
        // 1 bar display -> 1e5 Pa SI
        assert!((u.to_si(Quantity::Pressure, 1.0) - 1e5).abs() < 1e-9);
        // 1 kJ/kg display -> 1000 J/kg SI
        assert!((u.to_si(Quantity::Enthalpy, 1.0) - 1000.0).abs() < 1e-9);
        // round trip
        let si = u.to_si(Quantity::Enthalpy, 42.0);
        assert!((u.to_display(Quantity::Enthalpy, si) - 42.0).abs() < 1e-12);
    }

    #[test]
    fn factor_and_string_agree() {
        let u = Units::default_tespy();
        assert_eq!(u.unit_string(Quantity::Pressure), "bar");
        assert_eq!(u.unit_string(Quantity::Enthalpy), "kJ/kg");
        assert_eq!(u.factor(Quantity::MassFlow), 1.0);
    }
}
