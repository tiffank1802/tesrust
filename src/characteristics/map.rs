//! [`CharMap`]: a two-dimensional characteristic map with bilinear
//! interpolation.
//!
//! Mirrors `tespy.tools.characteristics.CharMap`. Evaluation is separable:
//! `evaluate_x` interpolates the y- and z-arrays along the x dimension
//! (yielding 1-D arrays), then `evaluate_y` interpolates the resulting z
//! array along the y dimension. Out-of-range handling follows the same
//! clamp / extrapolate rule as [`CharLine`](super::CharLine).

use super::line::searchsorted_left;

/// A two-dimensional piecewise-bilinear characteristic map.
///
/// The map has `x.len()` rows. Each row `i` is a pair `(y[i], z[i])` of equal
/// length. Evaluation interpolates along `x` first, then along `y`.
#[derive(Debug, Clone, PartialEq)]
pub struct CharMap {
    /// First-dimension input values (rows), sorted ascending.
    pub x: Vec<f64>,
    /// Second-dimension input values, one row per x.
    pub y: Vec<Vec<f64>>,
    /// Output values, one row per x.
    pub z: Vec<Vec<f64>>,
    /// If true, extrapolate outside the range; otherwise clamp.
    pub extrapolate: bool,
}

impl CharMap {
    /// Create a new characteristic map.
    ///
    /// Errors if `x` length does not match the number of rows in `y`/`z`, or
    /// if `y` and `z` shapes differ, matching TESPy's `ValueError`.
    pub fn new(
        x: &[f64],
        y: &[Vec<f64>],
        z: &[Vec<f64>],
        extrapolate: bool,
    ) -> Result<Self, String> {
        if x.len() != y.len() {
            return Err(format!(
                "The number of x-values determines the number of dimension \
                 for the characteristic map. You have provided {} x-values. \
                 Thus, the y- and z-arrays must have {} dimensions.",
                x.len(),
                x.len()
            ));
        }
        if y.len() != z.len() {
            return Err(
                "Make sure that the number of dimensions and the number of \
                 values in the y-, z-arrays are identical!"
                    .into(),
            );
        }
        for (i, (yr, zr)) in y.iter().zip(z.iter()).enumerate() {
            if yr.len() != zr.len() {
                return Err(
                    "Make sure that the number of dimensions and the number of \
                     values in the y-, z-arrays are identical!"
                        .into(),
                );
            }
            let _ = i;
        }
        Ok(CharMap {
            x: x.to_vec(),
            y: y.to_vec(),
            z: z.to_vec(),
            extrapolate,
        })
    }

    /// The default map `x=[0,1], y=[[1,1],[1,1]], z=[[1,1],[1,1]]`.
    pub fn default_map() -> Self {
        CharMap {
            x: vec![0.0, 1.0],
            y: vec![vec![1.0, 1.0], vec![1.0, 1.0]],
            z: vec![vec![1.0, 1.0], vec![1.0, 1.0]],
            extrapolate: false,
        }
    }

    /// Interpolate the y- and z-arrays along the x dimension.
    ///
    /// Returns `(yarr, zarr)` where `yarr` and `zarr` are 1-D slices
    /// interpolated between the two adjacent x-rows.
    fn evaluate_x(&self, x: f64) -> Result<(Vec<f64>, Vec<f64>), String> {
        if x.is_nan() {
            return Err("CharMap cannot be evaluated at nan.".into());
        }
        let n = self.x.len();
        let xpos = searchsorted_left(&self.x, x);
        if xpos == n {
            if self.extrapolate {
                // use last two rows
                let xa = self.x[n - 2];
                let xb = self.x[n - 1];
                let frac = (x - xa) / (xb - xa);
                let ya = &self.y[n - 2];
                let yb = &self.y[n - 1];
                let za = &self.z[n - 2];
                let zb = &self.z[n - 1];
                Ok((interp_vecs(ya, yb, frac), interp_vecs(za, zb, frac)))
            } else {
                Ok((self.y[n - 1].clone(), self.z[n - 1].clone()))
            }
        } else if xpos == 0 {
            if self.extrapolate {
                // extrapolate from elements 0 and 1, not 0 and -1
                let xa = self.x[0];
                let xb = self.x[1];
                let frac = (x - xa) / (xb - xa);
                let ya = &self.y[0];
                let yb = &self.y[1];
                let za = &self.z[0];
                let zb = &self.z[1];
                Ok((interp_vecs(ya, yb, frac), interp_vecs(za, zb, frac)))
            } else {
                Ok((self.y[0].clone(), self.z[0].clone()))
            }
        } else {
            let xa = self.x[xpos - 1];
            let xb = self.x[xpos];
            let frac = (x - xa) / (xb - xa);
            let ya = &self.y[xpos - 1];
            let yb = &self.y[xpos];
            let za = &self.z[xpos - 1];
            let zb = &self.z[xpos];
            Ok((interp_vecs(ya, yb, frac), interp_vecs(za, zb, frac)))
        }
    }

    /// Interpolate `zarr` along the y dimension at value `y`.
    fn evaluate_y(&self, y: f64, yarr: &[f64], zarr: &[f64]) -> Result<f64, String> {
        if y.is_nan() {
            return Err("CharMap cannot be evaluated at nan.".into());
        }
        let n = yarr.len();
        let ypos = searchsorted_left(yarr, y);
        if ypos == n {
            if self.extrapolate {
                let ya = yarr[n - 2];
                let yb = yarr[n - 1];
                let za = zarr[n - 2];
                let zb = zarr[n - 1];
                let frac = (y - ya) / (yb - ya);
                Ok(za + frac * (zb - za))
            } else {
                Ok(zarr[n - 1])
            }
        } else if ypos == 0 {
            if self.extrapolate {
                let ya = yarr[0];
                let yb = yarr[1];
                let za = zarr[0];
                let zb = zarr[1];
                let frac = (y - ya) / (yb - ya);
                Ok(za + frac * (zb - za))
            } else {
                Ok(zarr[0])
            }
        } else {
            let ya = yarr[ypos - 1];
            let yb = yarr[ypos];
            let za = zarr[ypos - 1];
            let zb = zarr[ypos];
            let frac = (y - ya) / (yb - ya);
            Ok(za + frac * (zb - za))
        }
    }

    /// Evaluate the map at `(x, y)`.
    pub fn evaluate(&self, x: f64, y: f64) -> Result<f64, String> {
        let (yarr, zarr) = self.evaluate_x(x)?;
        self.evaluate_y(y, &yarr, &zarr)
    }
}

impl Default for CharMap {
    fn default() -> Self {
        CharMap::default_map()
    }
}

/// Linear interpolation of two equal-length vectors by fraction `frac`:
/// `a + frac * (b - a)` element-wise.
fn interp_vecs(a: &[f64], b: &[f64], frac: f64) -> Vec<f64> {
    a.iter()
        .zip(b.iter())
        .map(|(ai, bi)| ai + frac * (bi - ai))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bilinear_interpolation() {
        // x=[0,1], y rows=[[0,1],[0,1]], z rows=[[0,1],[0,1]]
        // z = x + y
        let m = CharMap::new(
            &[0.0, 1.0],
            &[vec![0.0, 1.0], vec![0.0, 1.0]],
            &[vec![0.0, 1.0], vec![0.0, 1.0]],
            false,
        )
        .unwrap();
        assert_eq!(m.evaluate(0.5, 0.5), Ok(0.5));
        assert_eq!(m.evaluate(0.0, 0.0), Ok(0.0));
        assert_eq!(m.evaluate(1.0, 1.0), Ok(1.0));
    }

    #[test]
    fn clamp_out_of_range() {
        let m = CharMap::default_map();
        // x and y both below range -> clamp to z[0][0] = 1.0
        assert_eq!(m.evaluate(-1.0, -1.0), Ok(1.0));
        // above range -> clamp to z[-1][-1] = 1.0
        assert_eq!(m.evaluate(2.0, 2.0), Ok(1.0));
    }

    #[test]
    fn nan_raises() {
        let m = CharMap::default_map();
        assert!(m.evaluate(f64::NAN, 1.0).is_err());
        assert!(m.evaluate(1.0, f64::NAN).is_err());
    }

    #[test]
    fn shape_mismatch_errors() {
        let r = CharMap::new(&[0.0, 1.0], &[vec![1.0]], &[vec![1.0]], false);
        assert!(r.is_err());
    }
}
