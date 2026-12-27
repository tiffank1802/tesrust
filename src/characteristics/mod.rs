//! Component characteristics: one-dimensional lines and two-dimensional maps.
//!
//! TESPy stores component characteristic data in `char_lines.json` and
//! `char_maps.json`. A [`CharLine`] is a piecewise-linear 1-D function
//! (`y = f(x)`); a [`CharMap`] is a bilinear 2-D function (`z = f(x, y)`).
//!
//! Both are evaluated with linear (CharLine) / bilinear (CharMap) interpolation
//! matching TESPy's `tools/characteristics.py` exactly, including the
//! out-of-range error behaviour.

mod defaults;
mod line;
mod map;

pub use defaults::{load_default_char_line, load_default_char_map};
pub use line::CharLine;
pub use map::CharMap;

/// Result of evaluating a characteristic at a point.
///
/// TESPy raises when evaluating outside the supported range; in Rust we return
/// the interpolated value inside the range and `None` (with an error message)
/// outside, so callers can decide how to handle it.
pub type EvalResult = std::result::Result<f64, String>;
