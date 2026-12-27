//! Network IO: JSON export/import, CSV export and schema generation.
//!
//! Mirrors the relevant parts of `tespy.networks.network`:
//!
//! - [`Network::export`] → a `{meta, Network, Connection, Component}` object.
//! - [`Network::save`] / [`Network::from_dict`] / [`Network::from_json`].
//! - [`Network::save_csv`] → a CSV of the connection results.
//! - [`Network::schema`] / [`Network::port_schema`] → JSON schemas.
//!
//! The JSON is produced/parsed with a small hand-rolled editor (the crate has
//! no serde dependency), covering the subset of JSON the network format uses:
//! objects, arrays, strings, numbers, booleans and null.

use crate::components::{
    Component, CompId,
    CombustionChamber, CombustionEngine, Compressor, CycleCloser, Desuperheater,
    DisplacementMachine, DiabaticCombustionChamber, FuelCell, Generator, Merge,
    MovingBoundaryHeatExchanger, ParabolicTrough, ParallelFlowHeatExchanger, PolynomialCompressor,
    PolynomialCompressorWithCooling, Pump, SectionedHeatExchanger, Sink, SimpleHeatExchanger,
    Source, Splitter, SteamTurbine, SubsystemInterface, Turbine, TurboCompressor, WaterElectrolyzer,
};
use crate::connections::{Connection, ConnectionBase, ConnId};
use crate::solver::Network;
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// A minimal JSON value.
#[derive(Debug, Clone, PartialEq)]
pub enum Json {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<Json>),
    Obj(BTreeMap<String, Json>),
}

impl Json {
    /// Write a JSON value to a string.
    pub fn to_string_pretty(&self) -> String {
        let mut out = String::new();
        self.write(0, &mut out);
        out
    }

    fn write(&self, indent: usize, out: &mut String) {
        let pad = "  ".repeat(indent);
        match self {
            Json::Null => out.push_str("null"),
            Json::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            Json::Num(n) => {
                if n.is_nan() || n.is_infinite() {
                    out.push_str("null");
                } else {
                    let _ = write!(out, "{n}");
                }
            }
            Json::Str(s) => {
                out.push('"');
                for c in s.chars() {
                    match c {
                        '"' => out.push_str("\\\""),
                        '\\' => out.push_str("\\\\"),
                        '\n' => out.push_str("\\n"),
                        '\r' => out.push_str("\\r"),
                        '\t' => out.push_str("\\t"),
                        c if (c as u32) < 0x20 => {
                            let _ = write!(out, "\\u{:04x}", c as u32);
                        }
                        c => out.push(c),
                    }
                }
                out.push('"');
            }
            Json::Arr(items) => {
                if items.is_empty() {
                    out.push_str("[]");
                    return;
                }
                out.push_str("[\n");
                for (i, item) in items.iter().enumerate() {
                    let _ = write!(out, "{pad}  ");
                    item.write(indent + 1, out);
                    if i + 1 < items.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                let _ = write!(out, "{pad}]");
            }
            Json::Obj(map) => {
                if map.is_empty() {
                    out.push_str("{}");
                    return;
                }
                out.push_str("{\n");
                for (i, (k, v)) in map.iter().enumerate() {
                    let _ = write!(out, "{pad}  \"{}\": ", escape_str(k));
                    v.write(indent + 1, out);
                    if i + 1 < map.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                let _ = write!(out, "{pad}}}");
            }
        }
    }

    /// Read a JSON value from a string.
    pub fn parse(input: &str) -> Result<Json, String> {
        let mut p = Parser { bytes: input.as_bytes(), pos: 0 };
        p.skip_ws();
        let v = p.parse_value()?;
        p.skip_ws();
        if p.pos != p.bytes.len() {
            return Err(format!("trailing data at byte {}", p.pos));
        }
        Ok(v)
    }

    /// Get a field from an object.
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Obj(map) => map.get(key),
            _ => None,
        }
    }

    /// Get a field as a string.
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Json::Str(s) => Some(s.as_str()),
            _ => None,
        }
    }

    /// Get a field as a number.
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Json::Num(n) => Some(*n),
            _ => None,
        }
    }

    /// Get a field as a boolean.
    pub fn as_bool(&self) -> Option<bool> {
        match self {
            Json::Bool(b) => Some(*b),
            _ => None,
        }
    }

    /// Get a field as an array slice.
    pub fn as_arr(&self) -> Option<&[Json]> {
        match self {
            Json::Arr(items) => Some(items),
            _ => None,
        }
    }
}

fn escape_str(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() {
            match self.bytes[self.pos] {
                b' ' | b'\t' | b'\n' | b'\r' => self.pos += 1,
                _ => break,
            }
        }
    }

    fn parse_value(&mut self) -> Result<Json, String> {
        self.skip_ws();
        if self.pos >= self.bytes.len() {
            return Err("unexpected end".into());
        }
        match self.bytes[self.pos] {
            b'{' => self.parse_object(),
            b'[' => self.parse_array(),
            b'"' => Ok(Json::Str(self.parse_string()?)),
            b't' | b'f' => self.parse_bool(),
            b'n' => self.parse_null(),
            _ => self.parse_number(),
        }
    }

    fn parse_object(&mut self) -> Result<Json, String> {
        self.pos += 1; // '{'
        self.skip_ws();
        let mut map = BTreeMap::new();
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b'}' {
            self.pos += 1;
            return Ok(Json::Obj(map));
        }
        loop {
            self.skip_ws();
            let key = self.parse_string()?;
            self.skip_ws();
            if self.pos >= self.bytes.len() || self.bytes[self.pos] != b':' {
                return Err("expected ':'".into());
            }
            self.pos += 1;
            let val = self.parse_value()?;
            map.insert(key, val);
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated object".into());
            }
            match self.bytes[self.pos] {
                b',' => {
                    self.pos += 1;
                }
                b'}' => {
                    self.pos += 1;
                    break;
                }
                _ => return Err("expected ',' or '}'".into()),
            }
        }
        Ok(Json::Obj(map))
    }

    fn parse_array(&mut self) -> Result<Json, String> {
        self.pos += 1; // '['
        self.skip_ws();
        let mut items = Vec::new();
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b']' {
            self.pos += 1;
            return Ok(Json::Arr(items));
        }
        loop {
            let val = self.parse_value()?;
            items.push(val);
            self.skip_ws();
            if self.pos >= self.bytes.len() {
                return Err("unterminated array".into());
            }
            match self.bytes[self.pos] {
                b',' => {
                    self.pos += 1;
                }
                b']' => {
                    self.pos += 1;
                    break;
                }
                _ => return Err("expected ',' or ']'".into()),
            }
        }
        Ok(Json::Arr(items))
    }

    fn parse_string(&mut self) -> Result<String, String> {
        if self.bytes[self.pos] != b'"' {
            return Err("expected string".into());
        }
        self.pos += 1;
        let mut s = String::new();
        while self.pos < self.bytes.len() {
            let c = self.bytes[self.pos];
            self.pos += 1;
            match c {
                b'"' => return Ok(s),
                b'\\' => {
                    if self.pos >= self.bytes.len() {
                        return Err("unterminated escape".into());
                    }
                    let e = self.bytes[self.pos];
                    self.pos += 1;
                    match e {
                        b'n' => s.push('\n'),
                        b'r' => s.push('\r'),
                        b't' => s.push('\t'),
                        b'"' => s.push('"'),
                        b'\\' => s.push('\\'),
                        b'u' => {
                            // Unicode escape: 4 hex digits.
                            let _ = s;
                            let hex: String = (0..4).filter_map(|_| {
                                self.pos += 1;
                                if self.pos < self.bytes.len() {
                                    let h = self.bytes[self.pos - 1] as char;
                                    if h.is_ascii_hexdigit() {
                                        Some(h)
                                    } else {
                                        None
                                    }
                                } else {
                                    None
                                }
                            }).collect();
                            if let Ok(code) = u32::from_str_radix(&hex, 16) {
                                if let Some(ch) = char::from_u32(code) {
                                    s.push(ch);
                                }
                            }
                        }
                        _ => return Err("unknown escape".into()),
                    }
                }
                b => s.push(b as char),
            }
        }
        Err("unterminated string".into())
    }

    fn parse_bool(&mut self) -> Result<Json, String> {
        if self.bytes[self.pos] == b't' {
            if self.pos + 4 > self.bytes.len() || &self.bytes[self.pos..self.pos + 4] != b"true" {
                return Err("invalid true".into());
            }
            self.pos += 4;
            Ok(Json::Bool(true))
        } else {
            if self.pos + 5 > self.bytes.len() || &self.bytes[self.pos..self.pos + 5] != b"false" {
                return Err("invalid false".into());
            }
            self.pos += 5;
            Ok(Json::Bool(false))
        }
    }

    fn parse_null(&mut self) -> Result<Json, String> {
        if self.pos + 4 > self.bytes.len() || &self.bytes[self.pos..self.pos + 4] != b"null" {
            return Err("invalid null".into());
        }
        self.pos += 4;
        Ok(Json::Null)
    }

    fn parse_number(&mut self) -> Result<Json, String> {
        let start = self.pos;
        if self.pos < self.bytes.len() && (self.bytes[self.pos] == b'-' || self.bytes[self.pos] == b'+') {
            self.pos += 1;
        }
        let mut seen_dot = false;
        let mut seen_exp = false;
        while self.pos < self.bytes.len() {
            match self.bytes[self.pos] {
                b'0'..=b'9' => self.pos += 1,
                b'.' if !seen_dot && !seen_exp => {
                    seen_dot = true;
                    self.pos += 1;
                }
                b'e' | b'E' if !seen_exp => {
                    seen_exp = true;
                    self.pos += 1;
                    if self.pos < self.bytes.len() && (self.bytes[self.pos] == b'+' || self.bytes[self.pos] == b'-') {
                        self.pos += 1;
                    }
                }
                _ => break,
            }
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).map_err(|_| "bad number".to_string())?;
        let n: f64 = s.parse().map_err(|_| format!("bad number {s}"))?;
        Ok(Json::Num(n))
    }
}

/// A component kind and its raw data, used for reconstruction.
type ComponentSpec = (String, Json);

/// Export the network to a JSON object: `{meta, Network, Connection, Component}`.
pub fn export_network(network: &Network) -> Json {
    let mut obj = BTreeMap::new();
    // meta
    let mut meta = BTreeMap::new();
    meta.insert("format".to_string(), Json::Str("tesrust".to_string()));
    meta.insert("version".to_string(), Json::Str("0.11.4".to_string()));
    obj.insert("meta".to_string(), Json::Obj(meta));

    // Network
    let mut nw = BTreeMap::new();
    nw.insert("num_conns".to_string(), Json::Num(network.connections.len() as f64));
    nw.insert("num_comps".to_string(), Json::Num(network.components.len() as f64));
    // Explicit insertion order of components (labels), so round-trips preserve
    // the original ordering rather than alphabetical BTreeMap ordering.
    let order: Vec<Json> = network
        .components
        .iter()
        .map(|c| Json::Str(c.base().label.clone()))
        .collect();
    nw.insert("component_order".to_string(), Json::Arr(order));
    obj.insert("Network".to_string(), Json::Obj(nw));

    // Connections, keyed by label.
    let mut conns = BTreeMap::new();
    for c in &network.connections {
        let b = c.base();
        let mut entry = BTreeMap::new();
        entry.insert("label".to_string(), Json::Str(b.label.clone()));
        entry.insert("source_comp".to_string(), Json::Num(b.source.0 .0 as f64));
        entry.insert("source_port".to_string(), Json::Str(b.source.1.clone()));
        entry.insert("target_comp".to_string(), Json::Num(b.target.0 .0 as f64));
        entry.insert("target_port".to_string(), Json::Str(b.target.1.clone()));
        entry.insert("m".to_string(), num_or_null(b.m));
        entry.insert("p".to_string(), num_or_null(b.p));
        entry.insert("h".to_string(), num_or_null(b.h));
        // fluid
        let mut fluid = BTreeMap::new();
        for (i, name) in b.fluid.fluids.iter().enumerate() {
            let x = b.fluid.mass_fractions.get(i).copied().unwrap_or(0.0);
            fluid.insert(name.clone(), Json::Num(x));
        }
        entry.insert("fluid".to_string(), Json::Obj(fluid));
        conns.insert(b.label.clone(), Json::Obj(entry));
    }
    obj.insert("Connection".to_string(), Json::Obj(conns));

    // Components, keyed by label.
    let mut comps = BTreeMap::new();
    for comp in &network.components {
        let base = comp.base();
        let mut entry = BTreeMap::new();
        entry.insert("class".to_string(), Json::Str(comp.kind().to_string()));
        entry.insert("label".to_string(), Json::Str(base.label.clone()));
        let mut params = BTreeMap::new();
        for (name, p) in &base.params.params {
            let mut pj = BTreeMap::new();
            if let Some(v) = p.val_si {
                pj.insert("val_SI".to_string(), Json::Num(v));
            }
            if let Some(v) = p.val {
                pj.insert("val".to_string(), Json::Num(v));
            }
            pj.insert("is_set".to_string(), Json::Bool(p.is_set));
            pj.insert("is_var".to_string(), Json::Bool(p.is_var));
            params.insert(name.clone(), Json::Obj(pj));
        }
        entry.insert("params".to_string(), Json::Obj(params));
        comps.insert(base.label.clone(), Json::Obj(entry));
    }
    obj.insert("Component".to_string(), Json::Obj(comps));
    Json::Obj(obj)
}

fn num_or_null(v: f64) -> Json {
    if v.is_nan() || v.is_infinite() {
        Json::Null
    } else {
        Json::Num(v)
    }
}

/// Reconstruct a network from an exported JSON object.
pub fn network_from_dict(data: &Json) -> Result<Network, String> {
    let mut network = Network::new();
    let comps_json = data.get("Component").ok_or("missing Component")?;
    let conns_json = data.get("Connection").ok_or("missing Connection")?;

    // Build a label → (class, data) map for components.
    let mut comp_specs: Vec<ComponentSpec> = Vec::new();
    let mut by_label: std::collections::HashMap<String, ComponentSpec> = std::collections::HashMap::new();
    if let Json::Obj(map) = comps_json {
        for entry in map.values() {
            if let Json::Obj(entry) = entry {
                let label = entry.get("label").and_then(|l| l.as_str()).unwrap_or("comp").to_string();
                let class = entry.get("class").and_then(|c| c.as_str()).ok_or("missing class")?.to_string();
                by_label.insert(label, (class, Json::Obj(entry.clone())));
            }
        }
    }
    // Order by the exported component_order if present, else alphabetical.
    if let Some(order) = data
        .get("Network")
        .and_then(|n| n.get("component_order"))
        .and_then(|o| o.as_arr())
    {
        for label in order {
            if let Some(spec) = label.as_str().and_then(|l| by_label.remove(l)) {
                comp_specs.push(spec);
            }
        }
    }
    // Any remaining components (not in the order list) go last, alphabetically.
    let mut remaining: Vec<(String, ComponentSpec)> =
        by_label.into_iter().collect();
    remaining.sort_by(|a, b| a.0.cmp(&b.0));
    for (_, spec) in remaining {
        comp_specs.push(spec);
    }

    // Add components (labels are preserved for connection wiring).
    for (class, data) in comp_specs {
        let label = data.get("label").and_then(|l| l.as_str()).unwrap_or("comp").to_string();
        let comp = construct_component(&class, &label, &data)?;
        let _id = network.add_boxed_component(comp);
    }

    // Add connections.
    if let Json::Obj(map) = conns_json {
        for entry in map.values() {
            if let Json::Obj(entry) = entry {
                let label = entry.get("label").and_then(|l| l.as_str()).unwrap_or("conn").to_string();
                let src_comp = entry.get("source_comp").and_then(|c| c.as_f64()).unwrap_or(0.0) as usize;
                let src_port = entry.get("source_port").and_then(|p| p.as_str()).unwrap_or("out1").to_string();
                let tgt_comp = entry.get("target_comp").and_then(|c| c.as_f64()).unwrap_or(0.0) as usize;
                let tgt_port = entry.get("target_port").and_then(|p| p.as_str()).unwrap_or("in1").to_string();
                let mut base = ConnectionBase::new(
                    ConnId(network.connections.len()),
                    &label,
                    (CompId(src_comp), src_port),
                    (CompId(tgt_comp), tgt_port),
                );
                if let Some(m) = entry.get("m").and_then(|v| v.as_f64()) {
                    base.m = m;
                    base.spec.m = true;
                }
                if let Some(p) = entry.get("p").and_then(|v| v.as_f64()) {
                    base.p = p;
                    base.spec.p = true;
                }
                if let Some(h) = entry.get("h").and_then(|v| v.as_f64()) {
                    base.h = h;
                    base.spec.h = true;
                }
                if let Some(Json::Obj(fluid)) = entry.get("fluid") {
                    let mut map = Vec::new();
                    for (name, x) in fluid {
                        map.push((name.clone(), x.as_f64().unwrap_or(0.0)));
                    }
                    base.fluid = crate::data::FluidComposition::from_map(&map);
                }
                network.add_connection(Connection::new(base));
            }
        }
    }
    Ok(network)
}

/// Build a component instance from its class name and exported data.
fn construct_component(class: &str, label: &str, data: &Json) -> Result<Box<dyn Component>, String> {
    let id = CompId(0);
    let params = data.get("params").cloned().unwrap_or(Json::Obj(BTreeMap::new()));
    let get = |name: &str| params.get(name).and_then(|v| v.as_f64());

    let comp: Box<dyn Component> = match class {
        "CombustionChamber" => {
            let mut c = CombustionChamber::new(id, label);
            if let Some(v) = get("lamb") { c.set_lamb(v); }
            if let Some(v) = get("ti") { c.set_ti(v); }
            if let Some(v) = get("f_nox") { c.set_f_nox(v); }
            Box::new(c)
        }
        "DiabaticCombustionChamber" => {
            let mut c = DiabaticCombustionChamber::new(id, label);
            if let Some(v) = get("lamb") { c.base.set_lamb(v); }
            if let Some(v) = get("ti") { c.base.set_ti(v); }
            if let Some(v) = get("eta") { c.set_eta(v); }
            if let Some(v) = get("pr") { c.set_pr(v); }
            Box::new(c)
        }
        "CombustionEngine" => {
            let mut c = CombustionEngine::new(id, label);
            if let Some(v) = get("P") { c.set_p(v); }
            if let Some(v) = get("Q1") { c.set_q1(v); }
            if let Some(v) = get("Q2") { c.set_q2(v); }
            if let Some(v) = get("eta_mech") { c.set_eta_mech(v); }
            Box::new(c)
        }
        "FuelCell" => {
            let mut c = FuelCell::new(id, label);
            if let Some(v) = get("P") { c.set_p(v); }
            if let Some(v) = get("eta") { c.set_eta(v); }
            Box::new(c)
        }
        "WaterElectrolyzer" => {
            let mut c = WaterElectrolyzer::new(id, label);
            if let Some(v) = get("P") { c.set_p(v); }
            if let Some(v) = get("eta") { c.set_eta(v); }
            Box::new(c)
        }
        "DisplacementMachine" => {
            let mut c = DisplacementMachine::new(id, label);
            if let Some(v) = get("dissipation_ratio") { c.set_dissipation_ratio(v); }
            Box::new(c)
        }
        "PolynomialCompressor" => {
            let mut c = PolynomialCompressor::new(id, label);
            if let Some(v) = get("eta_s") { c.set_eta_s(v); }
            if let Some(v) = get("eta_vol") { c.set_eta_vol(v); }
            if let Some(v) = get("swept_volume") { c.set_swept_volume(v); }
            if let Some(v) = get("rpm") { c.set_rpm(v); }
            if let Some(v) = get("frequency") { c.set_frequency(v); }
            if let Some(v) = get("P") { c.set_p(v); }
            Box::new(c)
        }
        "PolynomialCompressorWithCooling" => {
            let mut c = PolynomialCompressorWithCooling::new(id, label);
            if let Some(v) = get("eta_s") { c.base.set_eta_s(v); }
            if let Some(v) = get("eta_vol") { c.base.set_eta_vol(v); }
            if let Some(v) = get("swept_volume") { c.base.set_swept_volume(v); }
            if let Some(v) = get("rpm") { c.base.set_rpm(v); }
            if let Some(v) = get("frequency") { c.base.set_frequency(v); }
            if let Some(v) = get("P") { c.base.set_p(v); }
            Box::new(c)
        }
        "SteamTurbine" => {
            let mut c = SteamTurbine::new(id, label);
            if let Some(v) = get("eta_s_dry") { c.set_eta_s_dry(v); }
            if let Some(v) = get("alpha") { c.set_alpha(v); }
            Box::new(c)
        }
        "TurboCompressor" => {
            let mut c = TurboCompressor::new(id, label);
            if let Some(v) = get("igva") { c.set_igva(v); }
            Box::new(c)
        }
        "SubsystemInterface" => {
            let ni = get("num_inter").unwrap_or(1.0) as usize;
            let npi = get("num_power_inter").unwrap_or(0.0) as usize;
            let nhi = get("num_heat_inter").unwrap_or(0.0) as usize;
            Box::new(SubsystemInterface::new(id, label, ni, npi, nhi))
        }
        "Source" => Box::new(Source::new(id, label)),
        "Sink" => Box::new(Sink::new(id, label)),
        "CycleCloser" => Box::new(CycleCloser::new(id, label)),
        "SimpleHeatExchanger" => Box::new(SimpleHeatExchanger::new(id, label)),
        "Generator" => Box::new(Generator::new(id, label)),
        "Merge" => Box::new(Merge::new(id, label)),
        "Splitter" => {
            let num_out = get("num_out").unwrap_or(2.0) as usize;
            Box::new(Splitter::new(id, label, num_out))
        }
        "Desuperheater" => Box::new(Desuperheater::new(id, label)),
        "MovingBoundaryHeatExchanger" => {
            let ns = get("num_sections").unwrap_or(2.0) as usize;
            Box::new(MovingBoundaryHeatExchanger::new(id, label, ns))
        }
        "ParallelFlowHeatExchanger" => Box::new(ParallelFlowHeatExchanger::new(id, label)),
        "SectionedHeatExchanger" => {
            let ns = get("num_sections").unwrap_or(2.0) as usize;
            Box::new(SectionedHeatExchanger::new(id, label, ns))
        }
        "ParabolicTrough" => {
            let solar = crate::components::SolarParams {
                a: get("A").unwrap_or(1.0),
                e: get("E").unwrap_or(1000.0),
                eta_opt: get("eta_opt").unwrap_or(0.8),
                tamb: get("Tamb").unwrap_or(293.15),
                lkf_lin: get("lkf_lin").unwrap_or(3.0),
                lkf_quad: get("lkf_quad").unwrap_or(0.01),
            };
            Box::new(ParabolicTrough::new(id, label, solar))
        }
        "Pump" => Box::new(Pump::new(id, label)),
        "Compressor" => Box::new(Compressor::new(id, label)),
        "Turbine" => Box::new(Turbine::new(id, label)),
        other => return Err(format!("unknown component class {other}")),
    };
    Ok(comp)
}

/// The JSON schema for the network export format.
pub fn network_schema() -> Json {
    let mut obj = BTreeMap::new();
    obj.insert("title".to_string(), Json::Str("tesrust network".to_string()));
    obj.insert(
        "type".to_string(),
        Json::Str("object".to_string()),
    );
    let mut props = BTreeMap::new();
    props.insert("meta".to_string(), Json::Obj(BTreeMap::from([(
        "type".to_string(),
        Json::Str("object".to_string()),
    )])));
    props.insert("Network".to_string(), Json::Obj(BTreeMap::from([(
        "type".to_string(),
        Json::Str("object".to_string()),
    )])));
    props.insert("Connection".to_string(), Json::Obj(BTreeMap::from([(
        "type".to_string(),
        Json::Str("object".to_string()),
    )])));
    props.insert("Component".to_string(), Json::Obj(BTreeMap::from([(
        "type".to_string(),
        Json::Str("object".to_string()),
    )])));
    obj.insert("properties".to_string(), Json::Obj(props));
    Json::Obj(obj)
}

/// The port schema for a component class (mirrors TESPy's `port_schema`).
pub fn port_schema(class: &str) -> Json {
    let make = |inlets: (&str, &str, i64), outlets: (&str, &str, i64)| {
        let mut m = BTreeMap::new();
        m.insert("inlets".to_string(), port_entry(inlets));
        m.insert("outlets".to_string(), port_entry(outlets));
        Json::Obj(m)
    };
    match class {
        "SubsystemInterface" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "num_inter", 1)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "num_inter", 1)));
            m.insert("powerinlets".to_string(), port_entry(("power_in{n}", "num_power_inter", 0)));
            m.insert("poweroutlets".to_string(), port_entry(("power_out{n}", "num_power_inter", 0)));
            m.insert("heatinlets".to_string(), port_entry(("heat_in{n}", "num_heat_inter", 0)));
            m.insert("heatoutlets".to_string(), port_entry(("heat_out{n}", "num_heat_inter", 0)));
            Json::Obj(m)
        }
        "CombustionChamber" | "DiabaticCombustionChamber" => {
            make(("in{n}", "2", 2), ("out{n}", "1", 1))
        }
        "FuelCell" => make(("in{n}", "3", 3), ("out{n}", "2", 2)),
        "WaterElectrolyzer" => make(("in{n}", "2", 2), ("out{n}", "3", 3)),
        "DisplacementMachine" | "PolynomialCompressor" | "PolynomialCompressorWithCooling" => {
            make(("in{n}", "1", 1), ("out{n}", "1", 1))
        }
        "SteamTurbine" => make(("in{n}", "1", 1), ("out{n}", "1", 1)),
        "TurboCompressor" => make(("in{n}", "1", 1), ("out{n}", "1", 1)),
        _ => make(("in{n}", "1", 1), ("out{n}", "1", 1)),
    }
}

fn port_entry(pattern: (&str, &str, i64)) -> Json {
    let mut m = BTreeMap::new();
    m.insert("type".to_string(), Json::Str("variable".to_string()));
    m.insert("parameter".to_string(), Json::Str(pattern.1.to_string()));
    m.insert("pattern".to_string(), Json::Str(pattern.0.to_string()));
    m.insert("min".to_string(), Json::Num(pattern.2 as f64));
    Json::Obj(m)
}

/// Save the network export to a JSON file path (best-effort; returns the text).
pub fn save_json(network: &Network, json_file_path: Option<&str>) -> Result<String, String> {
    let export = export_network(network);
    let text = export.to_string_pretty();
    if let Some(path) = json_file_path {
        std::fs::write(path, &text).map_err(|e| format!("write {path}: {e}"))?;
    }
    Ok(text)
}

/// Load a network from a JSON file path.
pub fn network_from_json(json_file_path: &str) -> Result<Network, String> {
    let text = std::fs::read_to_string(json_file_path).map_err(|e| format!("read {json_file_path}: {e}"))?;
    let data = Json::parse(&text)?;
    network_from_dict(&data)
}

/// The CSV of connection results (label + m, p, h, T if available).
pub fn save_csv(network: &Network, backend: &dyn crate::fluid::FluidBackend) -> String {
    let mut out = String::new();
    out.push_str("label,m [kg/s],p [Pa],h [J/kg]\n");
    for c in &network.connections {
        let b = c.base();
        let t = c.temperature(backend).unwrap_or(f64::NAN);
        let _ = writeln!(out, "{},{},{},{},{}", b.label, b.m, b.p, b.h, t);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn json_round_trip_numbers_and_strings() {
        let s = r#"{"a":1.5,"b":"x","c":true,"d":[1,2],"e":null}"#;
        let v = Json::parse(s).unwrap();
        assert_eq!(v.get("a").and_then(|x| x.as_f64()), Some(1.5));
        assert_eq!(v.get("b").and_then(|x| x.as_str()), Some("x"));
        assert_eq!(v.get("c").and_then(|x| x.as_bool()), Some(true));
        assert_eq!(v.get("d").and_then(|x| x.as_f64()), None);
        assert_eq!(v.get("e"), Some(&Json::Null));
    }

    #[test]
    fn network_export_and_reimport() {
        let mut nw = Network::new();
        nw.add_component(Source::new(CompId(0), "src"));
        nw.add_component(SimpleHeatExchanger::new(CompId(1), "hx"));
        let c = nw.add_connection(Connection::new(ConnectionBase::new(
            ConnId(0), "c1", (CompId(0), "out1".into()), (CompId(1), "in1".into()),
        )));
        {
            let conn = nw.connection_mut(c);
            conn.base_mut().m = 1.0;
            conn.base_mut().p = 1e5;
            conn.base_mut().h = 300e3;
            conn.base_mut().fluid = crate::data::FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        }
        let export = export_network(&nw);
        let text = export.to_string_pretty();
        let imported = Json::parse(&text).unwrap();
        let nw2 = network_from_dict(&imported).unwrap();
        assert_eq!(nw2.connections.len(), 1);
        assert_eq!(nw2.components.len(), 2);
    }

    #[test]
    fn port_schema_subsystem() {
        let s = port_schema("SubsystemInterface");
        if let Json::Obj(m) = s {
            assert!(m.contains_key("inlets"));
            assert!(m.contains_key("poweroutlets"));
        } else {
            panic!("expected object");
        }
    }
}
