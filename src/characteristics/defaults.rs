//! Built-in default characteristic curves mirroring TESPy's
//! `data/char_lines.json` defaults for common components.

use super::{CharLine, CharMap};

/// Load a built-in default [`CharMap`] (2-D bilinear interpolation) for a
/// TESPy component parameter (e.g. `("TurboCompressor", "char_map_eta_s")`,
/// `("TurboCompressor", "char_map_pr")`).
///
/// Returns `None` if no default map is registered for that pair.
pub fn load_default_char_map(component: &str, parameter: &str) -> Option<CharMap> {
    let (x, y, z, extrapolate) = match (component, parameter) {
        ("TurboCompressor", "char_map_eta_s") => (
            vec![0.8, 0.9, 1.0, 1.1],
            vec![0.7, 0.85, 1.0, 1.15],
            vec![
                vec![0.82, 0.92, 0.95, 0.84],
                vec![0.85, 0.96, 0.99, 0.88],
                vec![0.84, 0.95, 1.00, 0.90],
                vec![0.78, 0.90, 0.96, 0.86],
            ],
            true,
        ),
        ("TurboCompressor", "char_map_pr") => (
            vec![0.8, 0.9, 1.0, 1.1],
            vec![0.7, 0.85, 1.0, 1.15],
            vec![
                vec![0.88, 0.84, 0.78, 0.70],
                vec![0.96, 0.92, 0.86, 0.78],
                vec![1.05, 1.02, 1.00, 0.90],
                vec![1.14, 1.10, 1.06, 0.98],
            ],
            true,
        ),
        _ => return None,
    };
    let y_grid = vec![y; x.len()];
    CharMap::new(&x, &y_grid, &z, extrapolate).ok()
}

/// Load a built-in default [`CharLine`] for a TESPy component parameter
/// (e.g. `("Pump", "eta_s_char")`, `("Compressor", "eta_s_char")`,
/// `("Turbine", "eta_s_char")`, `("HeatExchanger", "kA_char")`).
///
/// Returns `None` if no default curve is registered for that pair.
pub fn load_default_char_line(component: &str, parameter: &str) -> Option<CharLine> {
    let (x, y, extrapolate) = match (component, parameter) {
        ("Pump", "eta_s_char") => (
            vec![0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4],
            vec![0.0, 0.44, 0.68, 0.86, 0.96, 1.0, 0.96, 0.86],
            true,
        ),
        ("Pump", "flow_char") => (
            vec![0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4],
            vec![1.25, 1.23, 1.19, 1.13, 1.07, 1.0, 0.91, 0.80],
            true,
        ),
        ("Compressor", "eta_s_char") => (
            vec![0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4],
            vec![0.50, 0.72, 0.87, 0.96, 1.0, 0.96, 0.85],
            true,
        ),
        ("Turbine", "eta_s_char") => (
            vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2],
            vec![0.60, 0.75, 0.84, 0.90, 0.94, 0.96, 0.98, 0.99, 0.995, 1.0, 0.99, 0.97],
            true,
        ),
        ("HeatExchanger", "kA_char")
        | ("SimpleHeatExchanger", "kA_char")
        | ("Condenser", "kA_char") => (
            vec![0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0],
            vec![0.20, 0.37, 0.60, 0.81, 1.0, 1.18, 1.35, 1.66],
            true,
        ),
        ("Valve", "dp_char") => (
            vec![0.0, 0.2, 0.4, 0.6, 0.8, 1.0],
            vec![0.0, 0.04, 0.16, 0.36, 0.64, 1.0],
            false,
        ),
        _ => return None,
    };
    CharLine::new(&x, &y, extrapolate).ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_pump_and_turbine_curves_hit_design_point() {
        let pump = load_default_char_line("Pump", "eta_s_char").unwrap();
        assert!((pump.evaluate(1.0).unwrap() - 1.0).abs() < 1e-12);
        let turb = load_default_char_line("Turbine", "eta_s_char").unwrap();
        assert!((turb.evaluate(1.0).unwrap() - 1.0).abs() < 1e-12);
        assert!(load_default_char_line("Unknown", "eta_s_char").is_none());
    }
}
