//! [`CharLine`]: a one-dimensional piecewise-linear characteristic.
//!
//! Mirrors `tespy.tools.characteristics.CharLine.evaluate` exactly:
//! - raises on `NaN` input,
//! - when `extrapolate` is `false`, values outside the x-range are clamped to
//!   the nearest boundary y-value,
//! - when `extrapolate` is `true`, linear extrapolation uses the two smallest
//!   or two largest value pairs,
//! - inside the range, linear interpolation between adjacent points.

/// A one-dimensional piecewise-linear characteristic line.
#[derive(Debug, Clone, PartialEq)]
pub struct CharLine {
    /// X-values of the lookup table (must be sorted ascending).
    pub x: Vec<f64>,
    /// Y-values of the lookup table.
    pub y: Vec<f64>,
    /// If true, extrapolate linearly outside the defined x-range; otherwise
    /// clamp to the boundary y-value.
    pub extrapolate: bool,
}

impl CharLine {
    /// Create a new characteristic line.
    ///
    /// Panics (via a returned error message) if `x` and `y` have different
    /// lengths, matching TESPy's `ValueError`. In Rust we return `Err` so
    /// callers can handle it; construction via `new` is infallible when the
    /// lengths match.
    pub fn new(x: &[f64], y: &[f64], extrapolate: bool) -> Result<Self, String> {
        if x.len() != y.len() {
            return Err(format!(
                "Please provide the same amount of x-values and y-values. \
                 Number of x-values is {}, number of y-values is {} for CharLine.",
                x.len(),
                y.len()
            ));
        }
        if x.is_empty() {
            return Err("CharLine requires at least one point.".into());
        }
        Ok(CharLine {
            x: x.to_vec(),
            y: y.to_vec(),
            extrapolate,
        })
    }

    /// The default line `x = [0, 1], y = [1, 1]` (TESPy default).
    pub fn default_line() -> Self {
        CharLine {
            x: vec![0.0, 1.0],
            y: vec![1.0, 1.0],
            extrapolate: false,
        }
    }

    /// Evaluate the line at `x`.
    ///
    /// Returns `Err` if `x` is NaN, mirroring TESPy's `ValueError`.
    pub fn evaluate(&self, x: f64) -> Result<f64, String> {
        if x.is_nan() {
            return Err("CharLine cannot be evaluated at nan.".into());
        }
        let n = self.x.len();
        // np.searchsorted(self.x, x) with side='left' returns the index of the
        // first element >= x. We reproduce it manually.
        let xpos = searchsorted_left(&self.x, x);
        if xpos == n {
            if self.extrapolate {
                // linear extrapolation with the last two points
                let (x0, y0) = (self.x[n - 2], self.y[n - 2]);
                let (x1, y1) = (self.x[n - 1], self.y[n - 1]);
                let yfrac = (x - x0) / (x1 - x0);
                Ok(y0 + yfrac * (y1 - y0))
            } else {
                Ok(self.y[n - 1])
            }
        } else if xpos == 0 {
            if self.extrapolate {
                // linear extrapolation with the first two points
                let (x0, y0) = (self.x[0], self.y[0]);
                let (x1, y1) = (self.x[1], self.y[1]);
                let yfrac = (x - x0) / (x1 - x0);
                Ok(y0 + yfrac * (y1 - y0))
            } else {
                Ok(self.y[0])
            }
        } else {
            let (x0, y0) = (self.x[xpos - 1], self.y[xpos - 1]);
            let (x1, y1) = (self.x[xpos], self.y[xpos]);
            let yfrac = (x - x0) / (x1 - x0);
            Ok(y0 + yfrac * (y1 - y0))
        }
    }
}

impl Default for CharLine {
    fn default() -> Self {
        CharLine::default_line()
    }
}

/// `numpy.searchsorted(a, v, side='left')` — index of the first element of
/// sorted `a` that is `>= v`.
pub(crate) fn searchsorted_left(a: &[f64], v: f64) -> usize {
    let mut lo = 0;
    let mut hi = a.len();
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if a[mid] < v {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolation_between_points() {
        let line = CharLine::new(&[0.0, 1.0, 2.0], &[0.0, 2.0, 4.0], false).unwrap();
        assert_eq!(line.evaluate(0.5), Ok(1.0));
        assert_eq!(line.evaluate(1.5), Ok(3.0));
        assert_eq!(line.evaluate(1.0), Ok(2.0));
    }

    #[test]
    fn clamp_below_range() {
        let line = CharLine::new(&[1.0, 2.0], &[10.0, 20.0], false).unwrap();
        // x below range -> clamp to first y
        assert_eq!(line.evaluate(0.5), Ok(10.0));
        // x above range -> clamp to last y
        assert_eq!(line.evaluate(3.0), Ok(20.0));
    }

    #[test]
    fn extrapolate_below_range() {
        let line = CharLine::new(&[1.0, 2.0], &[10.0, 20.0], true).unwrap();
        // slope = 10 per unit; at x=0 -> 0
        assert_eq!(line.evaluate(0.0), Ok(0.0));
        assert_eq!(line.evaluate(-1.0), Ok(-10.0));
    }

    #[test]
    fn extrapolate_above_range() {
        let line = CharLine::new(&[1.0, 2.0], &[10.0, 20.0], true).unwrap();
        // slope = 10; at x=3 -> 30
        assert_eq!(line.evaluate(3.0), Ok(30.0));
    }

    #[test]
    fn nan_input_raises() {
        let line = CharLine::default_line();
        let r = line.evaluate(f64::NAN);
        assert!(r.is_err());
        assert_eq!(r.unwrap_err(), "CharLine cannot be evaluated at nan.");
    }

    #[test]
    fn length_mismatch_errors() {
        let r = CharLine::new(&[0.0, 1.0], &[1.0], false);
        assert!(r.is_err());
    }

    #[test]
    fn searchsorted_left_matches_numpy() {
        let a = [0.0, 1.0, 2.0, 3.0];
        assert_eq!(searchsorted_left(&a, -1.0), 0);
        assert_eq!(searchsorted_left(&a, 0.0), 0);
        assert_eq!(searchsorted_left(&a, 0.5), 1);
        assert_eq!(searchsorted_left(&a, 2.0), 2);
        assert_eq!(searchsorted_left(&a, 3.0), 3);
        assert_eq!(searchsorted_left(&a, 4.0), 4);
    }
}
