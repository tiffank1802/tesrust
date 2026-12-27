//! Native circuit topology diagrams (Mermaid, Graphviz DOT) and thermodynamic
//! property diagrams (`log(p)-h` and `T-s` in pure SVG) generated directly from
//! a solved [`Network`].

use std::fmt::Write as _;
use std::path::Path;

use crate::error::{Result, TESPyError};
use crate::fluid::FluidBackend;
use crate::solver::Network;

impl Network {
    /// Export the network topology and solved connection states as a Mermaid
    /// `flowchart LR` diagram (renders natively on GitHub and in mdBook).
    pub fn to_mermaid(&self) -> String {
        let mut out = String::from("flowchart LR\n");
        for comp in &self.components {
            let label = comp.base().label.as_str();
            let id = sanitize_id(label);
            let kind = comp.kind();
            let _ = writeln!(out, "    {id}[\"{label}\\n({kind})\"]");
        }
        for conn in &self.connections {
            let b = conn.base();
            let src = self
                .components
                .get(b.source.0 .0)
                .map(|c| sanitize_id(&c.base().label))
                .unwrap_or_else(|| format!("c{}", b.source.0 .0));
            let tgt = self
                .components
                .get(b.target.0 .0)
                .map(|c| sanitize_id(&c.base().label))
                .unwrap_or_else(|| format!("c{}", b.target.0 .0));
            let mut edge = b.label.clone();
            if b.p.is_finite() {
                let _ = write!(edge, " | {:.2} bar", b.p / 1e5);
            }
            if b.h.is_finite() {
                let _ = write!(edge, " | {:.1} kJ/kg", b.h / 1e3);
            }
            let _ = writeln!(out, "    {src} -->|\"{edge}\"| {tgt}");
        }
        out
    }

    /// Export the network topology as a Graphviz DOT digraph.
    pub fn to_dot(&self) -> String {
        let mut out = String::from("digraph tesrust {\n    rankdir=LR;\n");
        for comp in &self.components {
            let label = comp.base().label.as_str();
            let id = sanitize_id(label);
            let kind = comp.kind();
            let _ = writeln!(out, "    {id} [shape=box, label=\"{label}\\n({kind})\"];");
        }
        for conn in &self.connections {
            let b = conn.base();
            let src = self
                .components
                .get(b.source.0 .0)
                .map(|c| sanitize_id(&c.base().label))
                .unwrap_or_else(|| format!("c{}", b.source.0 .0));
            let tgt = self
                .components
                .get(b.target.0 .0)
                .map(|c| sanitize_id(&c.base().label))
                .unwrap_or_else(|| format!("c{}", b.target.0 .0));
            let _ = writeln!(out, "    {src} -> {tgt} [label=\"{}\"];", b.label);
        }
        out.push_str("}\n");
        out
    }

    /// Render a `log(p)-h` thermodynamic diagram of all solved connections as a
    /// self-contained SVG string.
    ///
    /// When a fluid is known on the first connection and supported by the
    /// active [`FluidBackend`], the liquid/vapor saturation dome is also drawn.
    pub fn to_ph_svg(&self) -> String {
        let points: Vec<(&str, f64, f64)> = self
            .connections
            .iter()
            .filter_map(|c| {
                let b = c.base();
                if b.h.is_finite() && b.p.is_finite() && b.p > 0.0 {
                    Some((b.label.as_str(), b.h / 1e3, b.p / 1e5))
                } else {
                    None
                }
            })
            .collect();

        let dome = self.saturation_dome_ph();
        render_xy_svg(
            "log(p)-h Diagram (tesrust)",
            "Specific enthalpy h (kJ/kg)",
            "Pressure p (bar, log)",
            &points,
            &dome,
            true,
        )
    }

    /// Render a `T-s` thermodynamic diagram of all solved connections as a
    /// self-contained SVG string.
    pub fn to_ts_svg(&self) -> String {
        let backend = self.backend.as_ref();
        let points: Vec<(&str, f64, f64)> = self
            .connections
            .iter()
            .filter_map(|c| {
                let b = c.base();
                let fluid = b.fluid.fluids.first()?;
                if b.h.is_finite() && b.p.is_finite() && b.p > 0.0 {
                    let bundle = backend.t_ph(fluid, b.p, b.h).ok()?;
                    if bundle.s.is_finite() && bundle.t.is_finite() {
                        return Some((b.label.as_str(), bundle.s / 1e3, bundle.t - 273.15));
                    }
                }
                None
            })
            .collect();

        let dome = self.saturation_dome_ts();
        render_xy_svg(
            "T-s Diagram (tesrust)",
            "Specific entropy s (kJ/(kg·K))",
            "Temperature T (°C)",
            &points,
            &dome,
            false,
        )
    }

    /// Write the `log(p)-h` SVG diagram to `path`.
    pub fn export_ph_svg<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        std::fs::write(path.as_ref(), self.to_ph_svg())
            .map_err(|e| TESPyError::Network(format!("write ph svg: {e}")))
    }

    /// Write the `T-s` SVG diagram to `path`.
    pub fn export_ts_svg<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        std::fs::write(path.as_ref(), self.to_ts_svg())
            .map_err(|e| TESPyError::Network(format!("write ts svg: {e}")))
    }

    fn primary_fluid(&self) -> Option<&str> {
        self.connections
            .iter()
            .find_map(|c| c.base().fluid.fluids.first().map(|s| s.as_str()))
    }

    fn saturation_dome_ph(&self) -> Vec<(f64, f64)> {
        let Some(fluid) = self.primary_fluid() else {
            return Vec::new();
        };
        saturation_samples(self.backend.as_ref(), fluid, false)
    }

    fn saturation_dome_ts(&self) -> Vec<(f64, f64)> {
        let Some(fluid) = self.primary_fluid() else {
            return Vec::new();
        };
        saturation_samples(self.backend.as_ref(), fluid, true)
    }
}

fn saturation_samples(backend: &dyn FluidBackend, fluid: &str, ts_mode: bool) -> Vec<(f64, f64)> {
    let p_crit = backend.p_crit(fluid);
    let p_min = backend.p_min(fluid).max(1e3);
    if !(p_crit.is_finite() && p_crit > p_min * 2.0) {
        return Vec::new();
    }
    let n = 24usize;
    let lo = p_min.ln();
    let hi = (p_crit * 0.98).ln();
    let mut liq = Vec::with_capacity(n);
    let mut vap = Vec::with_capacity(n);
    for i in 0..=n {
        let p = (lo + (hi - lo) * (i as f64 / n as f64)).exp();
        if let (Ok(hl), Ok(hv)) = (backend.h_pq(fluid, p, 0.0), backend.h_pq(fluid, p, 1.0)) {
            if ts_mode {
                if let (Ok(bl), Ok(bv)) = (backend.t_ph(fluid, p, hl), backend.t_ph(fluid, p, hv)) {
                    if bl.s.is_finite() && bl.t.is_finite() && bv.s.is_finite() && bv.t.is_finite() {
                        liq.push((bl.s / 1e3, bl.t - 273.15));
                        vap.push((bv.s / 1e3, bv.t - 273.15));
                    }
                }
            } else if hl.is_finite() && hv.is_finite() {
                liq.push((hl / 1e3, p / 1e5));
                vap.push((hv / 1e3, p / 1e5));
            }
        }
    }
    vap.reverse();
    liq.extend(vap);
    liq
}

fn render_xy_svg(
    title: &str,
    xlabel: &str,
    ylabel: &str,
    points: &[(&str, f64, f64)],
    dome: &[(f64, f64)],
    log_y: bool,
) -> String {
    let (w, h) = (640.0f64, 400.0f64);
    let (pad_l, pad_r, pad_t, pad_b) = (70.0, 30.0, 40.0, 55.0);

    let y_val = |v: f64| if log_y { v.max(1e-6).ln() } else { v };

    let mut xs: Vec<f64> = points.iter().map(|p| p.1).collect();
    let mut ys: Vec<f64> = points.iter().map(|p| y_val(p.2)).collect();
    if xs.is_empty() {
        xs.extend([0.0, 1.0]);
        ys.extend([0.0, 1.0]);
    }
    let mut x_min = xs.iter().copied().fold(f64::INFINITY, f64::min);
    let mut x_max = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut y_min = ys.iter().copied().fold(f64::INFINITY, f64::min);
    let mut y_max = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let dx = (x_max - x_min).max(1.0) * 0.15;
    let dy = (y_max - y_min).max(0.2) * 0.15;
    x_min -= dx;
    x_max += dx;
    y_min -= dy;
    y_max += dy;

    let sx = |x: f64| pad_l + (x - x_min) / (x_max - x_min) * (w - pad_l - pad_r);
    let sy = |y: f64| h - pad_b - (y_val(y) - y_min) / (y_max - y_min) * (h - pad_t - pad_b);

    let mut out = String::new();
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" font-family=\"system-ui, sans-serif\">"
    );
    let _ = writeln!(out, "  <rect width=\"{w}\" height=\"{h}\" fill=\"#ffffff\" />");
    let _ = writeln!(
        out,
        "  <text x=\"{}\" y=\"24\" text-anchor=\"middle\" font-size=\"15\" font-weight=\"600\" fill=\"#111827\">{title}</text>",
        w / 2.0
    );
    let _ = writeln!(
        out,
        "  <rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{}\" height=\"{}\" fill=\"#f9fafb\" stroke=\"#d1d5db\" />",
        w - pad_l - pad_r,
        h - pad_t - pad_b
    );

    if dome.len() >= 2 {
        let mut d = String::new();
        for (i, &(x, y)) in dome.iter().enumerate() {
            let cmd = if i == 0 { "M" } else { "L" };
            let _ = write!(d, "{cmd}{:.1},{:.1} ", sx(x), sy(y));
        }
        let _ = writeln!(
            out,
            "  <path d=\"{d}\" fill=\"none\" stroke=\"#9ca3af\" stroke-width=\"1.5\" stroke-dasharray=\"4 3\" />"
        );
    }

    if points.len() >= 2 {
        let mut d = String::new();
        for (i, &(_, x, y)) in points.iter().enumerate() {
            let cmd = if i == 0 { "M" } else { "L" };
            let _ = write!(d, "{cmd}{:.1},{:.1} ", sx(x), sy(y));
        }
        let _ = writeln!(
            out,
            "  <path d=\"{d}\" fill=\"none\" stroke=\"#2563eb\" stroke-width=\"2.5\" />"
        );
    }

    for &(label, x, y) in points {
        let px = sx(x);
        let py = sy(y);
        let _ = writeln!(
            out,
            "  <circle cx=\"{px:.1}\" cy=\"{py:.1}\" r=\"4.5\" fill=\"#2563eb\" stroke=\"#ffffff\" stroke-width=\"1.5\" />"
        );
        let _ = writeln!(
            out,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\" fill=\"#111827\">{label}</text>",
            px + 7.0,
            py - 6.0
        );
    }

    let _ = writeln!(
        out,
        "  <text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\" fill=\"#374151\">{xlabel}</text>",
        (pad_l + w - pad_r) / 2.0,
        h - 14.0
    );
    let _ = writeln!(
        out,
        "  <text x=\"18\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\" fill=\"#374151\" transform=\"rotate(-90 18 {})\">{ylabel}</text>",
        (pad_t + h - pad_b) / 2.0,
        (pad_t + h - pad_b) / 2.0
    );
    out.push_str("</svg>\n");
    out
}

fn sanitize_id(s: &str) -> String {
    s.chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
        .collect()
}

#[cfg(test)]
mod tests {
    use crate::components::{CompId, Pump, Sink, Source};
    use crate::connections::{ConnId, Connection, ConnectionBase};
    use crate::data::FluidComposition;
    use crate::solver::Network;

    #[test]
    fn mermaid_dot_and_svg_diagrams_render() {
        let mut nw = Network::new();
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let pu = nw.add_component(Pump::new(CompId(2), "pump"));

        let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
        let mut inc = Connection::new(ConnectionBase::new(
            ConnId(0), "inc", (src, "out1".into()), (pu, "in1".into()),
        ));
        inc.set_m(1.0);
        inc.set_p(100_000.0);
        inc.set_t(293.15);
        inc.base_mut().fluid = fl.clone();

        let mut outg = Connection::new(ConnectionBase::new(
            ConnId(1), "outg", (pu, "out1".into()), (snk, "in1".into()),
        ));
        outg.set_p(500_000.0);
        outg.base_mut().fluid = fl;

        nw.add_connection(inc);
        nw.add_connection(outg);
        if let Some(p) = nw.components[2].as_any_mut().downcast_mut::<Pump>() {
            p.set_eta_s(0.8);
        }
        nw.solve("design").unwrap();

        let mmd = nw.to_mermaid();
        assert!(mmd.contains("flowchart LR"));
        assert!(mmd.contains("src -->|"));
        assert!(mmd.contains("pump -->|"));

        let dot = nw.to_dot();
        assert!(dot.contains("digraph tesrust"));
        assert!(dot.contains("src -> pump"));

        let ph_svg = nw.to_ph_svg();
        assert!(ph_svg.starts_with("<svg"));
        assert!(ph_svg.contains("log(p)-h Diagram"));

        let ts_svg = nw.to_ts_svg();
        assert!(ts_svg.starts_with("<svg"));
        assert!(ts_svg.contains("T-s Diagram"));
    }
}
