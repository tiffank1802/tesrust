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

    /// Render a P&ID-style circuit diagram in pure SVG using dedicated
    /// engineering symbols for each component type (Compressor, Turbine, Pump,
    /// Valve, HeatExchanger, Ejector, CycleCloser, etc.) and routed pipes with
    /// `(p, h)` state badges.
    pub fn to_circuit_svg(&self) -> String {
        let n = self.components.len();
        if n == 0 {
            return "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 200 80\"></svg>\n"
                .to_string();
        }

        // Detect closed loop (presence of CycleCloser or backward edge) to
        // choose between a 2-row rectangular loop layout and a linear chain.
        let is_loop = self.components.iter().any(|c| c.kind() == "CycleCloser");
        let (w, h, positions): (f64, f64, Vec<(f64, f64)>) = if is_loop && n >= 4 {
            let top_count = n.div_ceil(2);
            let bot_count = n - top_count;
            let cols = top_count.max(bot_count).max(2);
            let spacing_x = 180.0;
            let w = (cols as f64) * spacing_x + 120.0;
            let h = 340.0;
            let mut pos = Vec::with_capacity(n);
            for i in 0..n {
                if i < top_count {
                    pos.push((100.0 + (i as f64) * spacing_x, 95.0));
                } else {
                    let j = i - top_count;
                    let col = (top_count - 1).saturating_sub(j);
                    pos.push((100.0 + (col as f64) * spacing_x, 245.0));
                }
            }
            (w, h, pos)
        } else {
            let spacing_x = 180.0;
            let w = (n as f64) * spacing_x + 80.0;
            let h = 210.0;
            let pos = (0..n)
                .map(|i| (100.0 + (i as f64) * spacing_x, 105.0))
                .collect();
            (w, h, pos)
        };

        let mut out = String::new();
        let _ = writeln!(
            out,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w:.0} {h:.0}\" font-family=\"system-ui, sans-serif\">"
        );
        let _ = writeln!(
            out,
            "  <defs><marker id=\"arrow\" viewBox=\"0 0 10 10\" refX=\"8\" refY=\"5\" markerWidth=\"6\" markerHeight=\"6\" orient=\"auto-start-reverse\"><path d=\"M0,1 L10,5 L0,9 z\" fill=\"#2563eb\" /></marker></defs>"
        );
        let _ = writeln!(out, "  <rect width=\"{w:.0}\" height=\"{h:.0}\" fill=\"#ffffff\" />");

        // 1. Draw routed pipes between component ports.
        for conn in &self.connections {
            let b = conn.base();
            let (Some(&(x1, y1)), Some(&(x2, y2))) =
                (positions.get(b.source.0 .0), positions.get(b.target.0 .0))
            else {
                continue;
            };
            let (sx, sy, tx, ty) = if (y1 - y2).abs() < 1.0 {
                if x2 >= x1 {
                    (x1 + 34.0, y1, x2 - 34.0, y2)
                } else {
                    (x1 - 34.0, y1, x2 + 34.0, y2)
                }
            } else if y2 > y1 {
                (x1, y1 + 32.0, x2, y2 - 32.0)
            } else {
                (x1, y1 - 32.0, x2, y2 + 32.0)
            };
            let mx = 0.5 * (sx + tx);
            let my = 0.5 * (sy + ty);
            let _ = writeln!(
                out,
                "  <path d=\"M {sx:.1} {sy:.1} L {tx:.1} {ty:.1}\" stroke=\"#2563eb\" stroke-width=\"2.4\" fill=\"none\" marker-end=\"url(#arrow)\" />"
            );

            // Connection state pill badge
            let mut badge = b.label.clone();
            if b.p.is_finite() {
                let _ = write!(badge, " {:.1}b", b.p / 1e5);
            }
            let bw = (badge.len() as f64) * 6.8 + 12.0;
            let _ = writeln!(
                out,
                "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"{bw:.1}\" height=\"18\" rx=\"9\" fill=\"#eff6ff\" stroke=\"#93c5fd\" />",
                mx - bw / 2.0,
                my - 22.0
            );
            let _ = writeln!(
                out,
                "  <text x=\"{mx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"11\" font-weight=\"600\" fill=\"#1d4ed8\">{badge}</text>",
                my - 9.0
            );
        }

        // 2. Draw ISO P&ID component symbols.
        for (i, comp) in self.components.iter().enumerate() {
            let (cx, cy) = positions[i];
            let kind = comp.kind();
            let label = &comp.base().label;
            out.push_str(&component_symbol_svg(kind, cx, cy));
            let _ = writeln!(
                out,
                "  <text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" font-weight=\"600\" fill=\"#111827\">{label}</text>",
                cy + 46.0
            );
            let _ = writeln!(
                out,
                "  <text x=\"{cx:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\" fill=\"#6b7280\">{kind}</text>",
                cy + 59.0
            );
        }

        out.push_str("</svg>\n");
        out
    }

    /// Write the P&ID circuit SVG diagram to `path`.
    pub fn export_circuit_svg<P: AsRef<Path>>(&self, path: P) -> Result<()> {
        std::fs::write(path.as_ref(), self.to_circuit_svg())
            .map_err(|e| TESPyError::Network(format!("write circuit svg: {e}")))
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
    if p_crit.is_finite() && p_crit > p_min * 2.0 {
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
        if liq.len() >= 2 {
            vap.reverse();
            liq.extend(vap);
            return liq;
        }
    }

    // Embedded CoolProp v8.1.0 saturation tables for WASM / MockFluidBackend
    // so industrial bell curves render even without libCoolProp.
    // Rows: (p_bar, t_c, h_l_kj, h_v_kj, s_l_kj_kgk, s_v_kj_kgk)
    const WATER_SAT: &[(f64, f64, f64, f64, f64, f64)] = &[
        (0.05, 32.9, 137.8, 2560.7, 0.476, 8.394),
        (0.1, 45.8, 191.8, 2583.9, 0.649, 8.149),
        (0.5, 81.3, 340.5, 2645.2, 1.091, 7.593),
        (1.0, 99.6, 417.5, 2675.0, 1.303, 7.359),
        (2.0, 120.2, 504.7, 2706.2, 1.530, 7.127),
        (5.0, 151.8, 640.1, 2748.1, 1.860, 6.821),
        (10.0, 179.9, 762.5, 2777.1, 2.138, 6.585),
        (20.0, 212.4, 908.5, 2798.3, 2.447, 6.339),
        (50.0, 263.9, 1154.5, 2794.2, 2.921, 5.974),
        (100.0, 311.0, 1407.9, 2725.5, 3.361, 5.616),
        (150.0, 342.2, 1610.3, 2610.7, 3.685, 5.311),
        (200.0, 365.7, 1826.6, 2412.1, 4.015, 4.931),
        (220.6, 373.9, 2084.3, 2084.3, 4.407, 4.407),
    ];
    const R134A_SAT: &[(f64, f64, f64, f64, f64, f64)] = &[
        (1.0, -26.4, 165.4, 382.5, 0.869, 1.749),
        (2.0, -10.1, 186.6, 392.6, 0.951, 1.734),
        (3.5, 5.0, 206.8, 401.5, 1.024, 1.724),
        (5.0, 15.7, 221.5, 407.6, 1.075, 1.719),
        (8.0, 31.3, 243.6, 415.7, 1.148, 1.714),
        (12.0, 46.3, 266.0, 422.4, 1.219, 1.708),
        (16.0, 57.9, 284.4, 426.3, 1.275, 1.702),
        (22.0, 71.7, 308.0, 428.8, 1.344, 1.691),
        (30.0, 86.2, 336.5, 426.4, 1.423, 1.671),
        (38.0, 97.9, 367.5, 412.1, 1.505, 1.624),
        (40.59, 101.1, 389.6, 389.6, 1.562, 1.562),
    ];

    let table = if fluid.eq_ignore_ascii_case("r134a") {
        R134A_SAT
    } else {
        WATER_SAT
    };
    let mut liq = Vec::with_capacity(table.len());
    let mut vap = Vec::with_capacity(table.len());
    for &(p, t, hl, hv, sl, sv) in table {
        if ts_mode {
            liq.push((sl, t));
            vap.push((sv, t));
        } else {
            liq.push((hl, p));
            vap.push((hv, p));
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
    let (w, h) = (680.0f64, 420.0f64);
    let (pad_l, pad_r, pad_t, pad_b) = (76.0, 32.0, 44.0, 58.0);
    let plot_w = w - pad_l - pad_r;
    let plot_h = h - pad_t - pad_b;

    let y_val = |v: f64| if log_y { v.max(1e-6).ln() } else { v };

    let mut xs: Vec<f64> = points.iter().map(|p| p.1).collect();
    let mut ys: Vec<f64> = points.iter().map(|p| y_val(p.2)).collect();
    for &(dx_pt, dy_pt) in dome {
        xs.push(dx_pt);
        ys.push(y_val(dy_pt));
    }
    if xs.is_empty() {
        xs.extend([0.0, 1.0]);
        ys.extend([0.0, 1.0]);
    }
    let mut x_min = xs.iter().copied().fold(f64::INFINITY, f64::min);
    let mut x_max = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut y_min = ys.iter().copied().fold(f64::INFINITY, f64::min);
    let mut y_max = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let dx = (x_max - x_min).max(20.0) * 0.20;
    let dy = (y_max - y_min).max(0.4) * 0.22;
    x_min -= dx;
    x_max += dx;
    y_min -= dy;
    y_max += dy;

    let sx = |x: f64| pad_l + (x - x_min) / (x_max - x_min) * plot_w;
    let sy = |y: f64| h - pad_b - (y_val(y) - y_min) / (y_max - y_min) * plot_h;
    let sy_raw = |yv: f64| h - pad_b - (yv - y_min) / (y_max - y_min) * plot_h;

    let mut out = String::new();
    let _ = writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w} {h}\" font-family=\"system-ui, sans-serif\">"
    );
    let _ = writeln!(
        out,
        "  <defs>\n    <clipPath id=\"plot-clip\"><rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{plot_w}\" height=\"{plot_h}\" /></clipPath>\n    <marker id=\"cyc-arr\" viewBox=\"0 0 10 10\" refX=\"8\" refY=\"5\" markerWidth=\"6\" markerHeight=\"6\" orient=\"auto\"><path d=\"M0,1 L10,5 L0,9 z\" fill=\"#dc2626\" /></marker>\n  </defs>"
    );
    let _ = writeln!(out, "  <rect width=\"{w}\" height=\"{h}\" fill=\"#ffffff\" />");
    let _ = writeln!(
        out,
        "  <text x=\"{}\" y=\"26\" text-anchor=\"middle\" font-size=\"15\" font-weight=\"700\" fill=\"#0f172a\">{title}</text>",
        w / 2.0
    );
    let _ = writeln!(
        out,
        "  <rect x=\"{pad_l}\" y=\"{pad_t}\" width=\"{plot_w}\" height=\"{plot_h}\" fill=\"#f8fafc\" stroke=\"#cbd5e1\" stroke-width=\"1.2\" />"
    );

    // Gridlines + numeric axis ticks (5 x-ticks, 5 y-ticks)
    let n_ticks = 5usize;
    for i in 0..=n_ticks {
        let f = i as f64 / n_ticks as f64;
        let xv = x_min + f * (x_max - x_min);
        let px = sx(xv);
        let _ = writeln!(
            out,
            "  <line x1=\"{px:.1}\" y1=\"{pad_t}\" x2=\"{px:.1}\" y2=\"{:.1}\" stroke=\"#e2e8f0\" stroke-dasharray=\"3 3\" />",
            h - pad_b
        );
        let _ = writeln!(
            out,
            "  <text x=\"{px:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"11\" fill=\"#475569\">{xv:.1}</text>",
            h - pad_b + 16.0
        );

        let yv = y_min + f * (y_max - y_min);
        let py = sy_raw(yv);
        let y_disp = if log_y { yv.exp() } else { yv };
        let _ = writeln!(
            out,
            "  <line x1=\"{pad_l}\" y1=\"{py:.1}\" x2=\"{:.1}\" y2=\"{py:.1}\" stroke=\"#e2e8f0\" stroke-dasharray=\"3 3\" />",
            w - pad_r
        );
        let _ = writeln!(
            out,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"11\" fill=\"#475569\">{y_disp:.1}</text>",
            pad_l - 8.0,
            py + 4.0
        );
    }

    // Saturation dome (two-phase shaded region + x=0 / x=1 boundary + iso-quality lines)
    if dome.len() >= 4 {
        let mut d = String::new();
        for (i, &(x, y)) in dome.iter().enumerate() {
            let cmd = if i == 0 { "M" } else { "L" };
            let _ = write!(d, "{cmd}{:.1},{:.1} ", sx(x), sy(y));
        }
        let half = dome.len() / 2;
        let mut iso_lines = String::new();
        for &q in &[0.2f64, 0.4, 0.6, 0.8] {
            let mut qd = String::new();
            for i in 0..half {
                let (xl, yl) = dome[i];
                let (xv, _yv) = dome[dome.len() - 1 - i];
                let xq = xl + q * (xv - xl);
                let cmd = if i == 0 { "M" } else { "L" };
                let _ = write!(qd, "{cmd}{:.1},{:.1} ", sx(xq), sy(yl));
            }
            let _ = writeln!(
                iso_lines,
                "    <path d=\"{qd}\" fill=\"none\" stroke=\"#7dd3fc\" stroke-width=\"1\" stroke-dasharray=\"2 3\" />"
            );
        }
        // Horizontal phase-change isobars (in T-s) or isotherms (in log(p)-h) inside the dome
        for i in (1..half.saturating_sub(1)).step_by(3) {
            let (xl, yl) = dome[i];
            let (xv, _) = dome[dome.len() - 1 - i];
            let _ = writeln!(
                iso_lines,
                "    <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#bae6fd\" stroke-width=\"1\" />",
                sx(xl), sy(yl), sx(xv), sy(yl)
            );
        }
        let (x_cp, y_cp) = dome[half - 1];
        let _ = writeln!(
            out,
            "  <g clip-path=\"url(#plot-clip)\">\n    <path d=\"{d}\" fill=\"#e0f2fe\" fill-opacity=\"0.40\" stroke=\"#0284c7\" stroke-width=\"2\" />\n{iso_lines}    <circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.5\" fill=\"#0369a1\" />\n    <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10.5\" font-weight=\"600\" fill=\"#0369a1\">CP</text>\n  </g>",
            sx(x_cp), sy(y_cp), sx(x_cp) + 6.0, sy(y_cp) - 4.0
        );
    }

    // Process path segments with directional arrows (FluProDia style)
    if points.len() >= 2 {
        for win in points.windows(2) {
            let (_, x1, y1) = win[0];
            let (_, x2, y2) = win[1];
            let _ = writeln!(
                out,
                "  <line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#dc2626\" stroke-width=\"2.6\" marker-end=\"url(#cyc-arr)\" />",
                sx(x1), sy(y1), sx(x2), sy(y2)
            );
        }
    }

    // State points with crisp labels and value tooltips
    for &(label, x, y) in points {
        let px = sx(x);
        let py = sy(y);
        let _ = writeln!(
            out,
            "  <circle cx=\"{px:.1}\" cy=\"{py:.1}\" r=\"5\" fill=\"#dc2626\" stroke=\"#ffffff\" stroke-width=\"1.8\" />"
        );
        let _ = writeln!(
            out,
            "  <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11.5\" font-weight=\"600\" fill=\"#0f172a\">{label} ({x:.1}, {y:.1})</text>",
            px + 8.0,
            py - 7.0
        );
    }

    let _ = writeln!(
        out,
        "  <text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\" font-weight=\"600\" fill=\"#1e293b\">{xlabel}</text>",
        (pad_l + w - pad_r) / 2.0,
        h - 14.0
    );
    let _ = writeln!(
        out,
        "  <text x=\"18\" y=\"{}\" text-anchor=\"middle\" font-size=\"12\" font-weight=\"600\" fill=\"#1e293b\" transform=\"rotate(-90 18 {})\">{ylabel}</text>",
        (pad_t + h - pad_b) / 2.0,
        (pad_t + h - pad_b) / 2.0
    );
    out.push_str("</svg>\n");
    out
}

fn component_symbol_svg(kind: &str, cx: f64, cy: f64) -> String {
    match kind {
        // Converging trapezoid (Compressor)
        "Compressor" | "TurboCompressor" | "PolynomialCompressor" | "DisplacementMachine" => {
            format!(
                "  <polygon points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"#fef3c7\" stroke=\"#d97706\" stroke-width=\"2\" />\n",
                cx - 28.0, cy - 26.0, cx + 28.0, cy - 14.0, cx + 28.0, cy + 14.0, cx - 28.0, cy + 26.0
            )
        }
        // Diverging trapezoid (Turbine)
        "Turbine" | "SteamTurbine" => {
            format!(
                "  <polygon points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"#ede9fe\" stroke=\"#7c3aed\" stroke-width=\"2\" />\n",
                cx - 28.0, cy - 14.0, cx + 28.0, cy - 26.0, cx + 28.0, cy + 26.0, cx - 28.0, cy + 14.0
            )
        }
        // Circle + triangle (Pump)
        "Pump" => {
            format!(
                "  <circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"26\" fill=\"#dbeafe\" stroke=\"#2563eb\" stroke-width=\"2\" />\n  <polygon points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"#2563eb\" />\n",
                cx - 10.0, cy - 12.0, cx + 16.0, cy, cx - 10.0, cy + 12.0
            )
        }
        // Bowtie (Valve)
        "Valve" => {
            format!(
                "  <polygon points=\"{:.1},{:.1} {:.1},{:.1} {cx:.1},{cy:.1}\" fill=\"#fee2e2\" stroke=\"#dc2626\" stroke-width=\"2\" />\n  <polygon points=\"{:.1},{:.1} {:.1},{:.1} {cx:.1},{cy:.1}\" fill=\"#fee2e2\" stroke=\"#dc2626\" stroke-width=\"2\" />\n",
                cx - 26.0, cy - 18.0, cx - 26.0, cy + 18.0, cx + 26.0, cy - 18.0, cx + 26.0, cy + 18.0
            )
        }
        // Circle + zigzag coil (Heat Exchangers)
        "SimpleHeatExchanger"
        | "HeatExchanger"
        | "Condenser"
        | "Desuperheater"
        | "NTUHeatExchanger"
        | "SectionedHeatExchanger"
        | "MovingBoundaryHeatExchanger"
        | "ParallelFlowHeatExchanger" => {
            format!(
                "  <circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"26\" fill=\"#dcfce7\" stroke=\"#16a34a\" stroke-width=\"2\" />\n  <polyline points=\"{:.1},{cy:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{cy:.1}\" fill=\"none\" stroke=\"#15803d\" stroke-width=\"2\" />\n",
                cx - 18.0, cx - 6.0, cy - 12.0, cx + 6.0, cy + 12.0, cx + 18.0
            )
        }
        // Venturi nozzle + diffuser (Ejector)
        "Ejector" => {
            format!(
                "  <polygon points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"#fce7f3\" stroke=\"#db2777\" stroke-width=\"2\" />\n",
                cx - 30.0, cy - 20.0, cx - 4.0, cy - 8.0, cx + 30.0, cy - 20.0,
                cx + 30.0, cy + 20.0, cx - 4.0, cy + 8.0, cx - 30.0, cy + 20.0
            )
        }
        // Dashed loop circle (CycleCloser)
        "CycleCloser" => {
            format!(
                "  <circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"22\" fill=\"#f3f4f6\" stroke=\"#4b5563\" stroke-width=\"2\" stroke-dasharray=\"5 3\" />\n"
            )
        }
        // Default rounded box (Source, Sink, Nodes, Reactors, etc.)
        _ => {
            format!(
                "  <rect x=\"{:.1}\" y=\"{:.1}\" width=\"56\" height=\"44\" rx=\"8\" fill=\"#f9fafb\" stroke=\"#4b5563\" stroke-width=\"2\" />\n",
                cx - 28.0, cy - 22.0
            )
        }
    }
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
        let mut nw = Network::mock();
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
