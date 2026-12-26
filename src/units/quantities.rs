//! The [`Quantity`] enum — every physical quantity a TESPy parameter can
//! carry, with a stable name used in fixtures and error messages.

/// Physical quantities that TESPy parameters can be expressed in.
///
/// The variant names mirror the TESPy quantity identifiers so that fixtures
/// and error messages can refer to them directly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Quantity {
    /// Mass flow, SI base unit kg/s.
    MassFlow,
    /// Absolute pressure, SI base unit Pa.
    Pressure,
    /// Pressure difference / drop, SI base unit Pa.
    PressureDifference,
    /// Specific enthalpy, SI base unit J/kg.
    Enthalpy,
    /// Absolute temperature, SI base unit K.
    Temperature,
    /// Temperature difference, SI base unit K.
    TemperatureDifference,
    /// Specific entropy, SI base unit J/(kg·K).
    Entropy,
    /// Specific volume, SI base unit m³/kg.
    SpecificVolume,
    /// Power, SI base unit W.
    Power,
    /// Heat transfer rate, SI base unit W.
    HeatTransfer,
    /// Volume flow, SI base unit m³/s.
    VolumeFlow,
    /// Frequency, SI base unit 1/s (Hz).
    Frequency,
    /// Angle, SI base unit rad.
    Angle,
}

impl Quantity {
    /// Stable lowercase identifier, matching TESPy's quantity name.
    pub fn as_str(&self) -> &'static str {
        match self {
            Quantity::MassFlow => "m",
            Quantity::Pressure => "p",
            Quantity::PressureDifference => "dp",
            Quantity::Enthalpy => "h",
            Quantity::Temperature => "T",
            Quantity::TemperatureDifference => "dT",
            Quantity::Entropy => "s",
            Quantity::SpecificVolume => "v",
            Quantity::Power => "P",
            Quantity::HeatTransfer => "Q",
            Quantity::VolumeFlow => "vol",
            Quantity::Frequency => "f",
            Quantity::Angle => "angle",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantity_names_are_stable() {
        assert_eq!(Quantity::MassFlow.as_str(), "m");
        assert_eq!(Quantity::Pressure.as_str(), "p");
        assert_eq!(Quantity::Enthalpy.as_str(), "h");
        assert_eq!(Quantity::Power.as_str(), "P");
        assert_eq!(Quantity::HeatTransfer.as_str(), "Q");
    }
}
