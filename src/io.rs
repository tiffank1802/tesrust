//! Network IO: JSON export/import, CSV export and schema generation.
//!
//! Mirrors the relevant parts of `tespy.networks.network`:
//!
//! - [`export_network`] → a `{meta, Network, Connection, Component, ...}` object
//!   (with optional `PowerConnection`, `HeatConnection`, `HAConnection`, `Ref`).
//! - [`save_json`] / [`network_from_dict`] / [`network_from_json`].
//! - [`save_csv`] → a CSV of the connection results via the `csv` crate.
//! - [`network_schema`] / [`port_schema`] → JSON schemas.
//!
//! JSON serialization and parsing are backed by `serde_json`.

use crate::components::{
    Absorber, CombustionChamber, CombustionEngine, CompId, Component, Compressor, Condenser,
    CycleCloser, Desorber, Desuperheater, DiabaticCombustionChamber, DisplacementMachine,
    DropletSeparator, Drum, Ejector, EjectorModelKind, EnergyBus, EnergyConverter,
    EquilibriumSeparator, FuelCell, Generator, HeatBus, HeatExchanger, HeatSink, HeatSource,
    Merge, Motor, MovingBoundaryHeatExchanger, NTUHeatExchanger, Node, ParabolicTrough,
    ParallelFlowHeatExchanger, Pipe, PolynomialCompressor, PolynomialCompressorWithCooling,
    PowerBus, PowerSink, PowerSource, Pump, SectionedHeatExchanger, Separator,
    SimpleHeatExchanger, Sink, SolarCollector, SolarParams, Source, Splitter, SteamTurbine,
    SubsystemInterface, Turbine, TurboCompressor, Valve, WaterElectrolyzer,
};
use crate::connections::{
    ConnId, Connection, ConnectionBase, HAConnection, HeatConnection, PowerConnection, Ref,
};
use crate::data::{FluidComposition, SimpleDataContainer};
use crate::solver::{Network, Status};
use crate::units::Quantity;
use std::collections::{BTreeMap, HashMap, HashSet};

/// A JSON value backed by `serde_json` for RFC 8259 parsing and formatting.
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
    /// Convert into a `serde_json::Value`.
    pub fn to_serde_value(&self) -> serde_json::Value {
        match self {
            Json::Null => serde_json::Value::Null,
            Json::Bool(b) => serde_json::Value::Bool(*b),
            Json::Num(n) => serde_json::Number::from_f64(*n)
                .map(serde_json::Value::Number)
                .unwrap_or(serde_json::Value::Null),
            Json::Str(s) => serde_json::Value::String(s.clone()),
            Json::Arr(items) => {
                serde_json::Value::Array(items.iter().map(Json::to_serde_value).collect())
            }
            Json::Obj(map) => {
                let mut m = serde_json::Map::new();
                for (k, v) in map {
                    m.insert(k.clone(), v.to_serde_value());
                }
                serde_json::Value::Object(m)
            }
        }
    }

    /// Construct from a `serde_json::Value`.
    pub fn from_serde_value(val: serde_json::Value) -> Self {
        match val {
            serde_json::Value::Null => Json::Null,
            serde_json::Value::Bool(b) => Json::Bool(b),
            serde_json::Value::Number(n) => Json::Num(n.as_f64().unwrap_or(f64::NAN)),
            serde_json::Value::String(s) => Json::Str(s),
            serde_json::Value::Array(items) => {
                Json::Arr(items.into_iter().map(Json::from_serde_value).collect())
            }
            serde_json::Value::Object(map) => Json::Obj(
                map.into_iter()
                    .map(|(k, v)| (k, Json::from_serde_value(v)))
                    .collect(),
            ),
        }
    }

    /// Write a JSON value to a pretty-printed string via `serde_json`.
    pub fn to_string_pretty(&self) -> String {
        serde_json::to_string_pretty(&self.to_serde_value()).unwrap_or_else(|_| "null".to_string())
    }

    /// Parse a JSON value from a string via `serde_json`.
    pub fn parse(input: &str) -> Result<Json, String> {
        let v: serde_json::Value =
            serde_json::from_str(input).map_err(|e| format!("JSON parse error: {e}"))?;
        Ok(Json::from_serde_value(v))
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

/// A component kind and its raw data, used for reconstruction.
type ComponentSpec = (String, Json);

/// Export the network to a JSON object: `{meta, Network, Connection, Component}`
/// plus optional `PowerConnection`, `HeatConnection`, `HAConnection`, and `Ref`
/// sections when non-empty.
pub fn export_network(network: &Network) -> Json {
    let mut obj = BTreeMap::new();
    // meta
    let mut meta = BTreeMap::new();
    meta.insert("format".to_string(), Json::Str("tesrust".to_string()));
    meta.insert("version".to_string(), Json::Str("0.11.4".to_string()));
    obj.insert("meta".to_string(), Json::Obj(meta));

    // Network
    let mut nw = BTreeMap::new();
    nw.insert(
        "backend".to_string(),
        Json::Str(network.backend.name().to_string()),
    );
    nw.insert(
        "num_conns".to_string(),
        Json::Num(network.connections.len() as f64),
    );
    nw.insert(
        "num_comps".to_string(),
        Json::Num(network.components.len() as f64),
    );
    // Explicit insertion order of components (labels), so round-trips preserve
    // the original ordering rather than alphabetical BTreeMap ordering.
    let order: Vec<Json> = network
        .components
        .iter()
        .map(|c| Json::Str(c.base().label.clone()))
        .collect();
    nw.insert("component_order".to_string(), Json::Arr(order));
    // Explicit insertion order of fluid connections so multi-port wiring and
    // ConnId-indexed Refs survive BTreeMap serialization intact.
    let conn_order: Vec<Json> = network
        .connections
        .iter()
        .map(|c| Json::Str(c.base().label.clone()))
        .collect();
    nw.insert("connection_order".to_string(), Json::Arr(conn_order));
    if !network.power_connections.is_empty() {
        let p_order: Vec<Json> = network
            .power_connections
            .iter()
            .map(|c| Json::Str(c.base.label.clone()))
            .collect();
        nw.insert("power_connection_order".to_string(), Json::Arr(p_order));
    }
    if !network.heat_connections.is_empty() {
        let h_order: Vec<Json> = network
            .heat_connections
            .iter()
            .map(|c| Json::Str(c.base.label.clone()))
            .collect();
        nw.insert("heat_connection_order".to_string(), Json::Arr(h_order));
    }
    if !network.ha_connections.is_empty() {
        let ha_order: Vec<Json> = network
            .ha_connections
            .iter()
            .map(|c| Json::Str(c.base.label.clone()))
            .collect();
        nw.insert("ha_connection_order".to_string(), Json::Arr(ha_order));
    }
    obj.insert("Network".to_string(), Json::Obj(nw));

    // Fluid connections, keyed by label.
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
        if b.spec.t || b.t_spec.is_finite() {
            entry.insert("t_spec".to_string(), num_or_null(b.t_spec));
        }
        if b.spec.v || b.v_spec.is_finite() {
            entry.insert("v_spec".to_string(), num_or_null(b.v_spec));
        }
        if b.spec.x || b.x_spec.is_finite() {
            entry.insert("x_spec".to_string(), num_or_null(b.x_spec));
        }
        if b.spec.td_dew || b.td_dew_spec.is_finite() {
            entry.insert("td_dew_spec".to_string(), num_or_null(b.td_dew_spec));
        }
        if b.spec.td_bubble || b.td_bubble_spec.is_finite() {
            entry.insert("td_bubble_spec".to_string(), num_or_null(b.td_bubble_spec));
        }
        let mut spec = BTreeMap::new();
        spec.insert("m".to_string(), Json::Bool(b.spec.m));
        spec.insert("p".to_string(), Json::Bool(b.spec.p));
        spec.insert("h".to_string(), Json::Bool(b.spec.h));
        spec.insert("t".to_string(), Json::Bool(b.spec.t));
        if b.spec.v {
            spec.insert("v".to_string(), Json::Bool(true));
        }
        if b.spec.x {
            spec.insert("x".to_string(), Json::Bool(true));
        }
        if b.spec.td_dew {
            spec.insert("td_dew".to_string(), Json::Bool(true));
        }
        if b.spec.td_bubble {
            spec.insert("td_bubble".to_string(), Json::Bool(true));
        }
        entry.insert("spec".to_string(), Json::Obj(spec));
        // fluid
        let mut fluid = BTreeMap::new();
        for (i, name) in b.fluid.fluids.iter().enumerate() {
            let x = b.fluid.mass_fractions.get(i).copied().unwrap_or(0.0);
            fluid.insert(name.clone(), num_or_null(x));
        }
        entry.insert("fluid".to_string(), Json::Obj(fluid));
        if b.fluid.fluids.len() > 1 {
            entry.insert(
                "fluid_order".to_string(),
                Json::Arr(b.fluid.fluids.iter().cloned().map(Json::Str).collect()),
            );
        }
        conns.insert(b.label.clone(), Json::Obj(entry));
    }
    obj.insert("Connection".to_string(), Json::Obj(conns));

    // Optional PowerConnection section.
    if !network.power_connections.is_empty() {
        let mut pconns = BTreeMap::new();
        for pc in &network.power_connections {
            let mut entry = BTreeMap::new();
            entry.insert("label".to_string(), Json::Str(pc.base.label.clone()));
            entry.insert(
                "source_comp".to_string(),
                Json::Num(pc.base.source.0 .0 as f64),
            );
            entry.insert(
                "source_port".to_string(),
                Json::Str(pc.base.source.1.clone()),
            );
            entry.insert(
                "target_comp".to_string(),
                Json::Num(pc.base.target.0 .0 as f64),
            );
            entry.insert(
                "target_port".to_string(),
                Json::Str(pc.base.target.1.clone()),
            );
            entry.insert("e".to_string(), num_or_null(pc.core.e));
            entry.insert("spec_e".to_string(), Json::Bool(pc.core.spec_e));
            pconns.insert(pc.base.label.clone(), Json::Obj(entry));
        }
        obj.insert("PowerConnection".to_string(), Json::Obj(pconns));
    }

    // Optional HeatConnection section.
    if !network.heat_connections.is_empty() {
        let mut hconns = BTreeMap::new();
        for hc in &network.heat_connections {
            let mut entry = BTreeMap::new();
            entry.insert("label".to_string(), Json::Str(hc.base.label.clone()));
            entry.insert(
                "source_comp".to_string(),
                Json::Num(hc.base.source.0 .0 as f64),
            );
            entry.insert(
                "source_port".to_string(),
                Json::Str(hc.base.source.1.clone()),
            );
            entry.insert(
                "target_comp".to_string(),
                Json::Num(hc.base.target.0 .0 as f64),
            );
            entry.insert(
                "target_port".to_string(),
                Json::Str(hc.base.target.1.clone()),
            );
            entry.insert("e".to_string(), num_or_null(hc.core.e));
            entry.insert("spec_e".to_string(), Json::Bool(hc.core.spec_e));
            hconns.insert(hc.base.label.clone(), Json::Obj(entry));
        }
        obj.insert("HeatConnection".to_string(), Json::Obj(hconns));
    }

    // Optional HAConnection section.
    if !network.ha_connections.is_empty() {
        let mut haconns = BTreeMap::new();
        for ha in &network.ha_connections {
            let b = &ha.base;
            let mut entry = BTreeMap::new();
            entry.insert("label".to_string(), Json::Str(b.label.clone()));
            entry.insert("source_comp".to_string(), Json::Num(b.source.0 .0 as f64));
            entry.insert("source_port".to_string(), Json::Str(b.source.1.clone()));
            entry.insert("target_comp".to_string(), Json::Num(b.target.0 .0 as f64));
            entry.insert("target_port".to_string(), Json::Str(b.target.1.clone()));
            entry.insert("m".to_string(), num_or_null(b.m));
            entry.insert("p".to_string(), num_or_null(b.p));
            entry.insert("h".to_string(), num_or_null(b.h));
            if b.spec.t || b.t_spec.is_finite() {
                entry.insert("t_spec".to_string(), num_or_null(b.t_spec));
            }
            let mut spec = BTreeMap::new();
            spec.insert("m".to_string(), Json::Bool(b.spec.m));
            spec.insert("p".to_string(), Json::Bool(b.spec.p));
            spec.insert("h".to_string(), Json::Bool(b.spec.h));
            spec.insert("t".to_string(), Json::Bool(b.spec.t));
            entry.insert("spec".to_string(), Json::Obj(spec));
            entry.insert("w".to_string(), num_or_null(ha.w));
            entry.insert("r_spec".to_string(), num_or_null(ha.r_spec));
            entry.insert("spec_w".to_string(), Json::Bool(ha.spec_w));
            entry.insert("spec_r".to_string(), Json::Bool(ha.spec_r));
            haconns.insert(b.label.clone(), Json::Obj(entry));
        }
        obj.insert("HAConnection".to_string(), Json::Obj(haconns));
    }

    // Optional Ref section.
    if !network.refs.is_empty() {
        let refs: Vec<Json> = network
            .refs
            .iter()
            .map(|(target, r)| {
                let mut entry = BTreeMap::new();
                entry.insert("target".to_string(), Json::Num(target.0 as f64));
                entry.insert("obj".to_string(), Json::Num(r.obj.0 as f64));
                entry.insert(
                    "quantity".to_string(),
                    Json::Str(r.quantity.as_str().to_string()),
                );
                entry.insert("factor".to_string(), Json::Num(r.factor));
                entry.insert("delta".to_string(), Json::Num(r.delta));
                Json::Obj(entry)
            })
            .collect();
        obj.insert("Ref".to_string(), Json::Arr(refs));
    }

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
            let has_si = p.val_si.is_some_and(f64::is_finite);
            let has_val = p.val.is_some_and(f64::is_finite);
            if let Some(v) = p.val_si.filter(|v| v.is_finite()) {
                pj.insert("val_SI".to_string(), Json::Num(v));
            }
            if let Some(v) = p.val.filter(|v| v.is_finite()) {
                pj.insert("val".to_string(), Json::Num(v));
            }
            pj.insert(
                "is_set".to_string(),
                Json::Bool(p.is_set && (has_si || has_val)),
            );
            pj.insert("is_var".to_string(), Json::Bool(p.is_var));
            params.insert(name.clone(), Json::Obj(pj));
        }
        export_component_extra_params(comp.as_ref(), network, &mut params);
        entry.insert("params".to_string(), Json::Obj(params));
        comps.insert(base.label.clone(), Json::Obj(entry));
    }
    obj.insert("Component".to_string(), Json::Obj(comps));
    Json::Obj(obj)
}

fn param_num_entry(val: f64, is_set: bool, is_var: bool) -> Json {
    let mut pj = BTreeMap::new();
    if val.is_finite() {
        pj.insert("val_SI".to_string(), Json::Num(val));
        pj.insert("val".to_string(), Json::Num(val));
    }
    pj.insert("is_set".to_string(), Json::Bool(is_set && val.is_finite()));
    pj.insert("is_var".to_string(), Json::Bool(is_var));
    Json::Obj(pj)
}

fn set_param_opt(params: &mut BTreeMap<String, Json>, name: &str, val: Option<f64>) {
    if let Some(v) = val.filter(|v| v.is_finite()) {
        params.insert(name.to_string(), param_num_entry(v, true, false));
    } else if params.contains_key(name) {
        params.insert(name.to_string(), param_num_entry(f64::NAN, false, false));
    }
}

fn sync_hx_export(hx: &HeatExchanger, params: &mut BTreeMap<String, Json>) {
    set_param_opt(params, "UA", hx.ua.is_finite().then_some(hx.ua));
    set_param_opt(params, "pr1", hx.pr1);
    set_param_opt(params, "pr2", hx.pr2);
    set_param_opt(params, "ttd_u", hx.ttd_u.is_finite().then_some(hx.ttd_u));
    set_param_opt(params, "ttd_l", hx.ttd_l.is_finite().then_some(hx.ttd_l));
    set_param_opt(
        params,
        "ttd_min",
        hx.ttd_min.is_finite().then_some(hx.ttd_min),
    );
    set_param_opt(
        params,
        "eff_hot",
        hx.eff_hot.is_finite().then_some(hx.eff_hot),
    );
    set_param_opt(
        params,
        "eff_cold",
        hx.eff_cold.is_finite().then_some(hx.eff_cold),
    );
    set_param_opt(
        params,
        "eff_max",
        hx.eff_max.is_finite().then_some(hx.eff_max),
    );
}

/// Synchronize concrete component fields not stored in `base.params` (or
/// mutated directly on the struct) into the exported `params` map.
fn export_component_extra_params(
    comp: &dyn Component,
    network: &Network,
    params: &mut BTreeMap<String, Json>,
) {
    let any = comp.as_any();
    if let Some(p) = any.downcast_ref::<Pump>() {
        set_param_opt(params, "eta_s", p.eta_s.is_finite().then_some(p.eta_s));
        set_param_opt(params, "pr", p.pr);
    } else if let Some(c) = any.downcast_ref::<Compressor>() {
        set_param_opt(params, "eta_s", c.eta_s.is_finite().then_some(c.eta_s));
        set_param_opt(params, "pr", c.pr);
    } else if let Some(t) = any.downcast_ref::<Turbine>() {
        set_param_opt(params, "eta_s", t.eta_s.is_finite().then_some(t.eta_s));
        set_param_opt(params, "pr", t.pr);
        set_param_opt(params, "cone", t.cone);
    } else if let Some(st) = any.downcast_ref::<SteamTurbine>() {
        set_param_opt(
            params,
            "eta_s_dry",
            st.eta_s_dry.is_finite().then_some(st.eta_s_dry),
        );
        set_param_opt(params, "alpha", st.alpha.is_finite().then_some(st.alpha));
        set_param_opt(params, "pr", st.pr);
        set_param_opt(params, "cone", st.cone);
    } else if let Some(tc) = any.downcast_ref::<TurboCompressor>() {
        set_param_opt(params, "igva", tc.igva.is_finite().then_some(tc.igva));
        set_param_opt(params, "eta_s", tc.eta_s.is_finite().then_some(tc.eta_s));
        set_param_opt(params, "pr", tc.pr_fixed);
        if tc.m_design.is_finite() && (tc.m_design - 1.0).abs() > 1e-12 {
            params.insert(
                "m_design".to_string(),
                param_num_entry(tc.m_design, true, false),
            );
        }
    } else if let Some(v) = any.downcast_ref::<Valve>() {
        set_param_opt(params, "pr", v.pr);
        set_param_opt(params, "zeta", v.zeta);
    } else if let Some(pipe) = any.downcast_ref::<Pipe>() {
        set_param_opt(params, "pr", pipe.pr);
        set_param_opt(params, "zeta", pipe.zeta);
        set_param_opt(params, "L", pipe.length);
        set_param_opt(params, "D", pipe.diameter);
        set_param_opt(params, "ks", pipe.roughness);
        set_param_opt(params, "kA", pipe.ka);
        set_param_opt(params, "Tamb", pipe.t_amb);
    } else if let Some(shx) = any.downcast_ref::<SimpleHeatExchanger>() {
        set_param_opt(params, "pr", shx.pr);
    } else if let Some(hx) = any.downcast_ref::<HeatExchanger>() {
        sync_hx_export(hx, params);
    } else if let Some(cond) = any.downcast_ref::<Condenser>() {
        sync_hx_export(&cond.base, params);
        set_param_opt(
            params,
            "subcooling",
            cond.subcooling.is_finite().then_some(cond.subcooling),
        );
    } else if let Some(dsh) = any.downcast_ref::<Desuperheater>() {
        sync_hx_export(&dsh.base, params);
    } else if let Some(pf) = any.downcast_ref::<ParallelFlowHeatExchanger>() {
        sync_hx_export(&pf.base, params);
    } else if let Some(ntu) = any.downcast_ref::<NTUHeatExchanger>() {
        sync_hx_export(&ntu.base, params);
        set_param_opt(params, "NTU", ntu.ntu.is_finite().then_some(ntu.ntu));
        set_param_opt(params, "eps", ntu.eps.is_finite().then_some(ntu.eps));
        params.insert(
            "arrangement".to_string(),
            Json::Str(ntu.arrangement.clone()),
        );
        params.insert(
            "num_shell_passes".to_string(),
            param_num_entry(ntu.num_shell_passes as f64, true, false),
        );
    } else if let Some(sec) = any.downcast_ref::<SectionedHeatExchanger>() {
        sync_hx_export(&sec.base, params);
        params.insert(
            "num_sections".to_string(),
            param_num_entry(sec.num_sections as f64, true, false),
        );
    } else if let Some(mb) = any.downcast_ref::<MovingBoundaryHeatExchanger>() {
        sync_hx_export(&mb.base.base, params);
        params.insert(
            "num_sections".to_string(),
            param_num_entry(mb.base.num_sections as f64, true, false),
        );
    } else if let Some(sc) = any.downcast_ref::<SolarCollector>() {
        set_param_opt(params, "pr", sc.base.pr);
    } else if let Some(pt) = any.downcast_ref::<ParabolicTrough>() {
        set_param_opt(params, "pr", pt.base.pr);
        set_param_opt(params, "doc", pt.doc.is_finite().then_some(pt.doc));
    } else if let Some(sp) = any.downcast_ref::<Splitter>() {
        params.insert(
            "num_out".to_string(),
            param_num_entry(sp.num_out as f64, true, false),
        );
    } else if let Some(node) = any.downcast_ref::<Node>() {
        params.insert(
            "num_out".to_string(),
            param_num_entry(node.splitter.num_out as f64, true, false),
        );
    } else if let Some(ps) = any.downcast_ref::<PowerSource>() {
        if ps.e.is_finite() {
            let solved_free = network.status == Status::Success
                && !ps.base.power_outl.is_empty()
                && ps.base.power_outl.iter().all(|id| {
                    network
                        .power_connections
                        .get(id.0)
                        .is_some_and(|pc| !pc.is_specified())
                });
            params.insert(
                "E".to_string(),
                param_num_entry(ps.e, !solved_free, solved_free),
            );
        }
    } else if let Some(pk) = any.downcast_ref::<PowerSink>() {
        if pk.e.is_finite() {
            let solved_free = network.status == Status::Success
                && !pk.base.power_inl.is_empty()
                && pk.base.power_inl.iter().all(|id| {
                    network
                        .power_connections
                        .get(id.0)
                        .is_some_and(|pc| !pc.is_specified())
                });
            params.insert(
                "E".to_string(),
                param_num_entry(pk.e, !solved_free, solved_free),
            );
        }
    } else if let Some(hs) = any.downcast_ref::<HeatSource>() {
        if hs.q.is_finite() {
            let solved_free = network.status == Status::Success
                && !hs.base.heat_outl.is_empty()
                && hs.base.heat_outl.iter().all(|id| {
                    network
                        .heat_connections
                        .get(id.0)
                        .is_some_and(|hc| !hc.is_specified())
                });
            params.insert(
                "Q".to_string(),
                param_num_entry(hs.q, !solved_free, solved_free),
            );
        }
    } else if let Some(hk) = any.downcast_ref::<HeatSink>() {
        if hk.q.is_finite() {
            let solved_free = network.status == Status::Success
                && !hk.base.heat_inl.is_empty()
                && hk.base.heat_inl.iter().all(|id| {
                    network
                        .heat_connections
                        .get(id.0)
                        .is_some_and(|hc| !hc.is_specified())
                });
            params.insert(
                "Q".to_string(),
                param_num_entry(hk.q, !solved_free, solved_free),
            );
        }
    } else if let Some(abs) = any.downcast_ref::<Absorber>() {
        if abs.q.is_finite() {
            let user_param = abs.base.params.get("Q").is_some_and(|d| d.has_value());
            let solved_free = !user_param
                && network.status == Status::Success
                && is_sorption_q_solved_free(
                    &abs.base.inl,
                    &abs.base.outl,
                    &abs.base.heat_inl,
                    &abs.base.heat_outl,
                    2,
                    1,
                    network,
                );
            params.insert(
                "Q".to_string(),
                param_num_entry(abs.q, !solved_free, solved_free),
            );
        }
        set_param_opt(params, "xi_weak", abs.xi_weak);
        set_param_opt(params, "p_abs", abs.p_abs);
    } else if let Some(des) = any.downcast_ref::<Desorber>() {
        if des.q.is_finite() {
            let user_param = des.base.params.get("Q").is_some_and(|d| d.has_value());
            let solved_free = !user_param
                && network.status == Status::Success
                && is_sorption_q_solved_free(
                    &des.base.inl,
                    &des.base.outl,
                    &des.base.heat_inl,
                    &des.base.heat_outl,
                    1,
                    2,
                    network,
                );
            params.insert(
                "Q".to_string(),
                param_num_entry(des.q, !solved_free, solved_free),
            );
        }
    } else if let Some(ej) = any.downcast_ref::<Ejector>() {
        params.insert(
            "model".to_string(),
            Json::Str(ej.model.id().to_string()),
        );
        match ej.model {
            EjectorModelKind::HemConstantPressure {
                eta_nozzle,
                eta_mix,
                eta_diffuser,
            } => {
                params.insert(
                    "eta_nozzle".to_string(),
                    param_num_entry(eta_nozzle, true, false),
                );
                params.insert("eta_mix".to_string(), param_num_entry(eta_mix, true, false));
                params.insert(
                    "eta_diffuser".to_string(),
                    param_num_entry(eta_diffuser, true, false),
                );
            }
            EjectorModelKind::Elbel0D { eta } => {
                params.insert("eta".to_string(), param_num_entry(eta, true, false));
            }
            EjectorModelKind::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma,
            } => {
                params.insert(
                    "eta_nozzle".to_string(),
                    param_num_entry(eta_nozzle, true, false),
                );
                params.insert("phi_mix".to_string(), param_num_entry(phi_mix, true, false));
                params.insert(
                    "eta_diffuser".to_string(),
                    param_num_entry(eta_diffuser, true, false),
                );
                params.insert("gamma".to_string(), param_num_entry(gamma, true, false));
            }
        }
    }
}

/// Detect whether `Q` on a solved `Absorber`/`Desorber` was solver-determined
/// rather than user-specified (so post-solve export leaves `Q` free on re-import).
fn is_sorption_q_solved_free(
    inl: &[ConnId],
    outl: &[ConnId],
    heat_inl: &[ConnId],
    heat_outl: &[ConnId],
    min_in: usize,
    min_out: usize,
    network: &Network,
) -> bool {
    let has_fixed_heat_conn = heat_inl.iter().chain(heat_outl.iter()).any(|id| {
        network
            .heat_connections
            .get(id.0)
            .is_some_and(|hc| hc.is_specified())
    });
    if has_fixed_heat_conn {
        return true;
    }
    if inl.len() < min_in || outl.len() < min_out {
        return false;
    }
    let all_h_fixed = inl.iter().chain(outl.iter()).all(|id| {
        network.connections.get(id.0).is_some_and(|c| {
            let s = c.base().spec;
            s.h || s.t
        })
    });
    let any_m_fixed = inl
        .iter()
        .chain(outl.iter())
        .any(|id| network.connections.get(id.0).is_some_and(|c| c.base().spec.m));
    all_h_fixed && any_m_fixed
}

fn num_or_null(v: f64) -> Json {
    if v.is_nan() || v.is_infinite() {
        Json::Null
    } else {
        Json::Num(v)
    }
}

/// Extract ordered object entries from a JSON object (honoring an optional
/// label order array) or a JSON array.
fn ordered_entries<'a>(
    section: &'a Json,
    order: Option<&'a [Json]>,
) -> Vec<&'a BTreeMap<String, Json>> {
    match section {
        Json::Arr(items) => items
            .iter()
            .filter_map(|item| match item {
                Json::Obj(m) => Some(m),
                _ => None,
            })
            .collect(),
        Json::Obj(map) => {
            let mut out = Vec::with_capacity(map.len());
            let mut seen: HashSet<&str> = HashSet::new();
            if let Some(order_arr) = order {
                for key_json in order_arr {
                    if let Some(k) = key_json.as_str() {
                        if let Some(Json::Obj(m)) = map.get(k) {
                            if seen.insert(k) {
                                out.push(m);
                            }
                        }
                    }
                }
            }
            for (k, v) in map {
                if !seen.contains(k.as_str()) {
                    if let Json::Obj(m) = v {
                        out.push(m);
                    }
                }
            }
            out
        }
        _ => Vec::new(),
    }
}

fn resolve_comp_id(val: Option<&Json>, comp_index: &HashMap<String, usize>) -> usize {
    match val {
        Some(Json::Num(n)) if n.is_finite() && *n >= 0.0 => *n as usize,
        Some(Json::Str(s)) => comp_index.get(s).copied().unwrap_or(0),
        _ => 0,
    }
}

fn resolve_conn_id(
    val: Option<&Json>,
    conn_index: &HashMap<String, usize>,
) -> Result<ConnId, String> {
    match val {
        Some(Json::Num(n)) if n.is_finite() && *n >= 0.0 => Ok(ConnId(*n as usize)),
        Some(Json::Str(s)) => conn_index
            .get(s)
            .copied()
            .map(ConnId)
            .ok_or_else(|| format!("unknown connection label in Ref: {s}")),
        _ => Err("missing or invalid connection id in Ref".to_string()),
    }
}

fn quantity_from_str(s: &str) -> Result<Quantity, String> {
    match s {
        "m" | "MassFlow" => Ok(Quantity::MassFlow),
        "p" | "Pressure" => Ok(Quantity::Pressure),
        "dp" | "PressureDifference" => Ok(Quantity::PressureDifference),
        "h" | "Enthalpy" => Ok(Quantity::Enthalpy),
        "T" | "t" | "Temperature" => Ok(Quantity::Temperature),
        "dT" | "TemperatureDifference" => Ok(Quantity::TemperatureDifference),
        "s" | "Entropy" => Ok(Quantity::Entropy),
        "v" | "SpecificVolume" => Ok(Quantity::SpecificVolume),
        "P" | "Power" => Ok(Quantity::Power),
        "Q" | "HeatTransfer" => Ok(Quantity::HeatTransfer),
        "vol" | "VolumeFlow" => Ok(Quantity::VolumeFlow),
        "f" | "Frequency" => Ok(Quantity::Frequency),
        "angle" | "Angle" => Ok(Quantity::Angle),
        other => Err(format!("unknown Ref quantity {other}")),
    }
}

fn backend_from_name(name: &str) -> Result<Box<dyn crate::fluid::FluidBackend>, String> {
    match name {
        "IF97" | "if97" => Ok(Box::new(crate::fluid::IF97Backend::new())),
        "incompressible" => Ok(Box::new(crate::fluid::IncompressibleBackend::new())),
        "mock" => Ok(Box::new(crate::fluid::MockFluidBackend::new())),
        "coolprop" => {
            #[cfg(feature = "coolprop")]
            {
                Ok(Box::new(crate::fluid::CoolPropBackend::new()))
            }
            #[cfg(not(feature = "coolprop"))]
            {
                Err(
                    "JSON specifies backend 'coolprop' which requires the `coolprop` feature; \
                     use network_from_dict_with_backend(...) to supply a different backend"
                        .to_string(),
                )
            }
        }
        other => Err(format!(
            "unknown backend '{other}' in JSON; use network_from_dict_with_backend(...)"
        )),
    }
}

/// Reconstruct a network from an exported JSON object.
///
/// If `"Network"."backend"` is present in the JSON (`"IF97"`, `"incompressible"`,
/// `"coolprop"`, or `"mock"`), that backend is instantiated automatically.
/// Legacy JSON payloads that omit `"Network"."backend"` fall back to
/// [`MockFluidBackend`](crate::fluid::MockFluidBackend); prefer
/// [`network_from_dict_with_backend`] whenever you want to enforce an explicit
/// backend.
pub fn network_from_dict(data: &Json) -> Result<Network, String> {
    let backend: Box<dyn crate::fluid::FluidBackend> = match data
        .get("Network")
        .and_then(|n| n.get("backend"))
        .and_then(|b| b.as_str())
    {
        Some(name) => backend_from_name(name)?,
        None => Box::new(crate::fluid::MockFluidBackend::new()),
    };
    network_from_dict_with_backend(data, backend)
}

/// Reconstruct a network from an exported JSON object using an explicit
/// [`FluidBackend`](crate::fluid::FluidBackend).
pub fn network_from_dict_with_backend(
    data: &Json,
    backend: Box<dyn crate::fluid::FluidBackend>,
) -> Result<Network, String> {
    let mut network = Network::with_backend(backend);
    let comps_json = data.get("Component").ok_or("missing Component")?;
    let conns_json = data.get("Connection").ok_or("missing Connection")?;

    // Build a label → (class, data) map for components.
    let mut comp_specs: Vec<ComponentSpec> = Vec::new();
    let mut by_label: HashMap<String, ComponentSpec> = HashMap::new();
    if let Json::Obj(map) = comps_json {
        for entry in map.values() {
            if let Json::Obj(entry) = entry {
                let label = entry
                    .get("label")
                    .and_then(|l| l.as_str())
                    .unwrap_or("comp")
                    .to_string();
                let class = entry
                    .get("class")
                    .and_then(|c| c.as_str())
                    .ok_or("missing class")?
                    .to_string();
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
    let mut remaining: Vec<(String, ComponentSpec)> = by_label.into_iter().collect();
    remaining.sort_by(|a, b| a.0.cmp(&b.0));
    for (_, spec) in remaining {
        comp_specs.push(spec);
    }

    // Add components (labels are preserved for connection wiring).
    let mut comp_index: HashMap<String, usize> = HashMap::new();
    for (class, comp_data) in comp_specs {
        let label = comp_data
            .get("label")
            .and_then(|l| l.as_str())
            .unwrap_or("comp")
            .to_string();
        let comp = construct_component(&class, &label, &comp_data)?;
        let id = network.add_boxed_component(comp);
        comp_index.insert(label, id.0);
    }

    // Add fluid connections (preserving connection_order when present).
    let conn_order = data
        .get("Network")
        .and_then(|n| n.get("connection_order"))
        .and_then(|o| o.as_arr());
    let mut conn_index: HashMap<String, usize> = HashMap::new();
    for entry in ordered_entries(conns_json, conn_order) {
        let label = entry
            .get("label")
            .and_then(|l| l.as_str())
            .unwrap_or("conn")
            .to_string();
        let src_comp = resolve_comp_id(entry.get("source_comp"), &comp_index);
        let src_port = entry
            .get("source_port")
            .and_then(|p| p.as_str())
            .unwrap_or("out1")
            .to_string();
        let tgt_comp = resolve_comp_id(entry.get("target_comp"), &comp_index);
        let tgt_port = entry
            .get("target_port")
            .and_then(|p| p.as_str())
            .unwrap_or("in1")
            .to_string();
        let mut base = ConnectionBase::new(
            ConnId(network.connections.len()),
            &label,
            (CompId(src_comp), src_port),
            (CompId(tgt_comp), tgt_port),
        );
        if let Some(m) = entry.get("m").and_then(|v| v.as_f64()).filter(|v| v.is_finite()) {
            base.m = m;
        }
        if let Some(p) = entry.get("p").and_then(|v| v.as_f64()).filter(|v| v.is_finite()) {
            base.p = p;
        }
        if let Some(h) = entry.get("h").and_then(|v| v.as_f64()).filter(|v| v.is_finite()) {
            base.h = h;
        }
        if let Some(t) = entry
            .get("t_spec")
            .and_then(|v| v.as_f64())
            .filter(|v| v.is_finite())
        {
            base.t_spec = t;
        }
        if let Some(v) = entry
            .get("v_spec")
            .and_then(|v| v.as_f64())
            .filter(|v| v.is_finite())
        {
            base.v_spec = v;
        }
        if let Some(x) = entry
            .get("x_spec")
            .and_then(|v| v.as_f64())
            .filter(|v| v.is_finite())
        {
            base.x_spec = x;
        }
        if let Some(td) = entry
            .get("td_dew_spec")
            .and_then(|v| v.as_f64())
            .filter(|v| v.is_finite())
        {
            base.td_dew_spec = td;
        }
        if let Some(tb) = entry
            .get("td_bubble_spec")
            .and_then(|v| v.as_f64())
            .filter(|v| v.is_finite())
        {
            base.td_bubble_spec = tb;
        }

        // Preserve explicit `spec` flags when present; otherwise fall back to
        // legacy behavior (finite values imply specified).
        if let Some(Json::Obj(spec)) = entry.get("spec") {
            base.spec.m = spec.get("m").and_then(|v| v.as_bool()).unwrap_or(false);
            base.spec.p = spec.get("p").and_then(|v| v.as_bool()).unwrap_or(false);
            base.spec.h = spec.get("h").and_then(|v| v.as_bool()).unwrap_or(false);
            base.spec.t = spec.get("t").and_then(|v| v.as_bool()).unwrap_or(false);
            base.spec.v = spec.get("v").and_then(|v| v.as_bool()).unwrap_or(false);
            base.spec.x = spec.get("x").and_then(|v| v.as_bool()).unwrap_or(false);
            base.spec.td_dew = spec
                .get("td_dew")
                .and_then(|v| v.as_bool())
                .unwrap_or(false);
            base.spec.td_bubble = spec
                .get("td_bubble")
                .and_then(|v| v.as_bool())
                .unwrap_or(false);
        } else {
            base.spec.m = base.m.is_finite();
            base.spec.p = base.p.is_finite();
            base.spec.h = base.h.is_finite();
            base.spec.t = base.t_spec.is_finite();
            base.spec.v = base.v_spec.is_finite();
            base.spec.x = base.x_spec.is_finite();
            base.spec.td_dew = base.td_dew_spec.is_finite();
            base.spec.td_bubble = base.td_bubble_spec.is_finite();
        }

        if let Some(Json::Obj(fluid)) = entry.get("fluid") {
            let mut map = Vec::new();
            let mut seen_fluids: HashSet<&str> = HashSet::new();
            if let Some(order_arr) = entry.get("fluid_order").and_then(|o| o.as_arr()) {
                for name_json in order_arr {
                    if let Some(name) = name_json.as_str() {
                        if let Some(x) = fluid.get(name) {
                            if seen_fluids.insert(name) {
                                let val = match x {
                                    Json::Null => f64::NAN,
                                    _ => x.as_f64().unwrap_or(0.0),
                                };
                                map.push((name.to_string(), val));
                            }
                        }
                    }
                }
            }
            for (name, x) in fluid {
                if !seen_fluids.contains(name.as_str()) {
                    let val = match x {
                        Json::Null => f64::NAN,
                        _ => x.as_f64().unwrap_or(0.0),
                    };
                    map.push((name.clone(), val));
                }
            }
            base.fluid = FluidComposition::from_map(&map);
        }
        let id = network.add_connection(Connection::new(base));
        conn_index.insert(label, id.0);
    }

    // Optional PowerConnection section.
    if let Some(pconns_json) = data.get("PowerConnection") {
        let p_order = data
            .get("Network")
            .and_then(|n| n.get("power_connection_order"))
            .and_then(|o| o.as_arr());
        for entry in ordered_entries(pconns_json, p_order) {
            let label = entry
                .get("label")
                .and_then(|l| l.as_str())
                .unwrap_or("pconn")
                .to_string();
            let src_comp = resolve_comp_id(entry.get("source_comp"), &comp_index);
            let src_port = entry
                .get("source_port")
                .and_then(|p| p.as_str())
                .unwrap_or("power_out1")
                .to_string();
            let tgt_comp = resolve_comp_id(entry.get("target_comp"), &comp_index);
            let tgt_port = entry
                .get("target_port")
                .and_then(|p| p.as_str())
                .unwrap_or("power_in1")
                .to_string();
            let mut pc = PowerConnection::new(
                ConnId(network.power_connections.len()),
                &label,
                (CompId(src_comp), src_port),
                (CompId(tgt_comp), tgt_port),
            );
            let e_val = entry
                .get("e")
                .and_then(|v| v.as_f64())
                .filter(|v| v.is_finite());
            let spec_e = entry.get("spec_e").and_then(|v| v.as_bool());
            match (e_val, spec_e) {
                (Some(e), Some(true)) | (Some(e), None) => pc.set_e(e),
                (Some(e), Some(false)) => {
                    pc.core.e = e;
                    pc.core.spec_e = false;
                }
                (None, Some(true)) => pc.core.spec_e = true,
                _ => {}
            }
            network.add_power_connection(pc);
        }
    }

    // Optional HeatConnection section.
    if let Some(hconns_json) = data.get("HeatConnection") {
        let h_order = data
            .get("Network")
            .and_then(|n| n.get("heat_connection_order"))
            .and_then(|o| o.as_arr());
        for entry in ordered_entries(hconns_json, h_order) {
            let label = entry
                .get("label")
                .and_then(|l| l.as_str())
                .unwrap_or("hconn")
                .to_string();
            let src_comp = resolve_comp_id(entry.get("source_comp"), &comp_index);
            let src_port = entry
                .get("source_port")
                .and_then(|p| p.as_str())
                .unwrap_or("heat_out1")
                .to_string();
            let tgt_comp = resolve_comp_id(entry.get("target_comp"), &comp_index);
            let tgt_port = entry
                .get("target_port")
                .and_then(|p| p.as_str())
                .unwrap_or("heat_in1")
                .to_string();
            let mut hc = HeatConnection::new(
                ConnId(network.heat_connections.len()),
                &label,
                (CompId(src_comp), src_port),
                (CompId(tgt_comp), tgt_port),
            );
            let e_val = entry
                .get("e")
                .and_then(|v| v.as_f64())
                .filter(|v| v.is_finite());
            let spec_e = entry.get("spec_e").and_then(|v| v.as_bool());
            match (e_val, spec_e) {
                (Some(e), Some(true)) | (Some(e), None) => hc.set_e(e),
                (Some(e), Some(false)) => {
                    hc.core.e = e;
                    hc.core.spec_e = false;
                }
                (None, Some(true)) => hc.core.spec_e = true,
                _ => {}
            }
            network.add_heat_connection(hc);
        }
    }

    // Optional HAConnection section.
    if let Some(haconns_json) = data.get("HAConnection") {
        let ha_order = data
            .get("Network")
            .and_then(|n| n.get("ha_connection_order"))
            .and_then(|o| o.as_arr());
        for entry in ordered_entries(haconns_json, ha_order) {
            let label = entry
                .get("label")
                .and_then(|l| l.as_str())
                .unwrap_or("haconn")
                .to_string();
            let src_comp = resolve_comp_id(entry.get("source_comp"), &comp_index);
            let src_port = entry
                .get("source_port")
                .and_then(|p| p.as_str())
                .unwrap_or("out1")
                .to_string();
            let tgt_comp = resolve_comp_id(entry.get("target_comp"), &comp_index);
            let tgt_port = entry
                .get("target_port")
                .and_then(|p| p.as_str())
                .unwrap_or("in1")
                .to_string();
            let mut ha = HAConnection::new(
                ConnId(network.ha_connections.len()),
                &label,
                (CompId(src_comp), src_port),
                (CompId(tgt_comp), tgt_port),
            );
            if let Some(m) = entry.get("m").and_then(|v| v.as_f64()).filter(|v| v.is_finite()) {
                ha.base.m = m;
            }
            if let Some(p) = entry.get("p").and_then(|v| v.as_f64()).filter(|v| v.is_finite()) {
                ha.base.p = p;
            }
            if let Some(h) = entry.get("h").and_then(|v| v.as_f64()).filter(|v| v.is_finite()) {
                ha.base.h = h;
            }
            if let Some(t) = entry
                .get("t_spec")
                .and_then(|v| v.as_f64())
                .filter(|v| v.is_finite())
            {
                ha.base.t_spec = t;
            }
            if let Some(Json::Obj(spec)) = entry.get("spec") {
                ha.base.spec.m = spec.get("m").and_then(|v| v.as_bool()).unwrap_or(false);
                ha.base.spec.p = spec.get("p").and_then(|v| v.as_bool()).unwrap_or(false);
                ha.base.spec.h = spec.get("h").and_then(|v| v.as_bool()).unwrap_or(false);
                ha.base.spec.t = spec.get("t").and_then(|v| v.as_bool()).unwrap_or(false);
            } else {
                ha.base.spec.m = ha.base.m.is_finite();
                ha.base.spec.p = ha.base.p.is_finite();
                ha.base.spec.h = ha.base.h.is_finite();
                ha.base.spec.t = ha.base.t_spec.is_finite();
            }
            let w_val = entry
                .get("w")
                .and_then(|v| v.as_f64())
                .filter(|v| v.is_finite());
            let spec_w = entry.get("spec_w").and_then(|v| v.as_bool());
            match (w_val, spec_w) {
                (Some(w), Some(true)) | (Some(w), None) => ha.set_w(w),
                (Some(w), Some(false)) => {
                    ha.w = w;
                    ha.spec_w = false;
                }
                (None, Some(true)) => ha.spec_w = true,
                _ => {}
            }
            let r_val = entry
                .get("r_spec")
                .and_then(|v| v.as_f64())
                .filter(|v| v.is_finite());
            let spec_r = entry.get("spec_r").and_then(|v| v.as_bool());
            match (r_val, spec_r) {
                (Some(r), Some(true)) | (Some(r), None) => ha.set_r(r),
                (Some(r), Some(false)) => {
                    ha.r_spec = r;
                    ha.spec_r = false;
                }
                (None, Some(true)) => ha.spec_r = true,
                _ => {}
            }
            network.add_ha_connection(ha);
        }
    }

    // Optional Ref section.
    if let Some(refs_arr) = data.get("Ref").and_then(|r| r.as_arr()) {
        for item in refs_arr {
            if let Json::Obj(entry) = item {
                let target = resolve_conn_id(entry.get("target"), &conn_index)?;
                let obj = resolve_conn_id(entry.get("obj"), &conn_index)?;
                let qty_str = entry
                    .get("quantity")
                    .and_then(|q| q.as_str())
                    .unwrap_or("m");
                let quantity = quantity_from_str(qty_str)?;
                let factor = entry
                    .get("factor")
                    .and_then(|f| f.as_f64())
                    .filter(|v| v.is_finite())
                    .unwrap_or(1.0);
                let delta = entry
                    .get("delta")
                    .and_then(|d| d.as_f64())
                    .filter(|v| v.is_finite())
                    .unwrap_or(0.0);
                network.add_ref(target, Ref::with_quantity(obj, quantity, factor, delta));
            }
        }
    }

    Ok(network)
}

/// Apply common `HeatExchanger` parameters from the JSON getter.
fn apply_hx_params(hx: &mut HeatExchanger, get: &impl Fn(&str) -> Option<f64>) {
    if let Some(v) = get("Q") {
        hx.set_q(v);
    }
    if let Some(v) = get("UA") {
        hx.set_ua(v);
    }
    if let Some(v) = get("ttd_u") {
        hx.set_ttd_u(v);
    }
    if let Some(v) = get("ttd_l") {
        hx.set_ttd_l(v);
    }
    if let Some(v) = get("ttd_min") {
        hx.set_ttd_min(v);
    }
    if let Some(v) = get("pr1") {
        hx.set_pr1(v);
    }
    if let Some(v) = get("pr2") {
        hx.set_pr2(v);
    }
    if let Some(v) = get("eff_hot") {
        hx.set_eff_hot(v);
    }
    if let Some(v) = get("eff_cold") {
        hx.set_eff_cold(v);
    }
    if let Some(v) = get("eff_max") {
        hx.set_eff_max(v);
    }
}

/// Apply common `EnergyConverter` parameters (`eta`, `delta_power`, `E_in`, `E_out`).
fn apply_energy_converter_params(ec: &mut EnergyConverter, get: &impl Fn(&str) -> Option<f64>) {
    if let Some(v) = get("eta") {
        ec.set_eta(v);
    }
    if let Some(v) = get("delta_power") {
        ec.set_delta_power(v);
    }
    if let Some(v) = get("E_in") {
        ec.set_e_in(v);
    }
    if let Some(v) = get("E_out") {
        ec.set_e_out(v);
    }
}

/// Apply common `PolynomialCompressor` parameters.
fn apply_poly_comp_params(pc: &mut PolynomialCompressor, get: &impl Fn(&str) -> Option<f64>) {
    if let Some(v) = get("dissipation_ratio") {
        pc.base.set_dissipation_ratio(v);
    }
    if let Some(v) = get("eta_s") {
        pc.set_eta_s(v);
    }
    if let Some(v) = get("eta_vol") {
        pc.set_eta_vol(v);
    }
    if let Some(v) = get("swept_volume") {
        pc.set_swept_volume(v);
    }
    if let Some(v) = get("rpm") {
        pc.set_rpm(v);
    }
    if let Some(v) = get("frequency") {
        pc.set_frequency(v);
    }
    if let Some(v) = get("P") {
        pc.set_p(v);
    }
    if let Some(v) = get("pr") {
        pc.base
            .base
            .params
            .set("pr", SimpleDataContainer::with_value(v, v, None));
    }
}

/// Build a component instance from its class name and exported data.
fn construct_component(class: &str, label: &str, data: &Json) -> Result<Box<dyn Component>, String> {
    let id = CompId(0);
    let params = data
        .get("params")
        .cloned()
        .unwrap_or_else(|| Json::Obj(BTreeMap::new()));
    // Support both flat numeric params (`{"eta_s": 0.8}`) and exported
    // `SimpleDataContainer` objects (`{"eta_s": {"val_SI": 0.8, "is_set": true}}`).
    let get = |name: &str| -> Option<f64> {
        let v = params.get(name)?;
        if let Some(n) = v.as_f64() {
            return n.is_finite().then_some(n);
        }
        if let Json::Obj(_) = v {
            if v.get("is_set").and_then(|b| b.as_bool()) == Some(false) {
                return None;
            }
            return v
                .get("val_SI")
                .or_else(|| v.get("val"))
                .and_then(|x| x.as_f64())
                .filter(|x| x.is_finite());
        }
        None
    };
    let get_str = |name: &str| -> Option<&str> {
        params
            .get(name)
            .and_then(|v| v.as_str().or_else(|| v.get("val").and_then(|x| x.as_str())))
            .or_else(|| data.get(name).and_then(|v| v.as_str()))
    };

    let comp: Box<dyn Component> = match class {
        "Source" => Box::new(Source::new(id, label)),
        "Sink" => Box::new(Sink::new(id, label)),
        "CycleCloser" => Box::new(CycleCloser::new(id, label)),
        "SubsystemInterface" => {
            let ni = get("num_inter").unwrap_or(1.0) as usize;
            let npi = get("num_power_inter").unwrap_or(0.0) as usize;
            let nhi = get("num_heat_inter").unwrap_or(0.0) as usize;
            Box::new(SubsystemInterface::new(id, label, ni, npi, nhi))
        }
        "Pump" => {
            let mut c = Pump::new(id, label);
            if let Some(v) = get("eta_s") {
                c.set_eta_s(v);
            }
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("P") {
                c.set_power(v);
            }
            Box::new(c)
        }
        "Compressor" => {
            let mut c = Compressor::new(id, label);
            if let Some(v) = get("eta_s") {
                c.set_eta_s(v);
            }
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("P") {
                c.set_power(v);
            }
            Box::new(c)
        }
        "Turbine" => {
            let mut c = Turbine::new(id, label);
            if let Some(v) = get("eta_s") {
                c.set_eta_s(v);
            }
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("cone") {
                c.set_cone(v);
            }
            if let Some(v) = get("P") {
                c.set_power(v);
            }
            Box::new(c)
        }
        "SteamTurbine" => {
            let mut c = SteamTurbine::new(id, label);
            if let Some(v) = get("eta_s_dry") {
                c.set_eta_s_dry(v);
            }
            if let Some(v) = get("alpha") {
                c.set_alpha(v);
            }
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("cone") {
                c.set_cone(v);
            }
            if let Some(v) = get("P") {
                c.set_power(v);
            }
            Box::new(c)
        }
        "TurboCompressor" => {
            let mut c = TurboCompressor::new(id, label);
            if let Some(v) = get("igva") {
                c.set_igva(v);
            }
            if let Some(v) = get("eta_s") {
                c.set_eta_s(v);
            }
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("m_design") {
                c.set_m_design(v);
            }
            if let Some(v) = get("P") {
                c.set_power(v);
            }
            Box::new(c)
        }
        "Valve" => {
            let mut c = Valve::new(id, label);
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("zeta") {
                c.set_zeta(v);
            }
            Box::new(c)
        }
        "Pipe" => {
            let mut c = Pipe::new(id, label);
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("zeta") {
                c.set_zeta(v);
            }
            if let (Some(l), Some(d), Some(ks)) = (get("L"), get("D"), get("ks")) {
                c.set_darcy(l, d, ks);
            } else if let Some(d) = get("D") {
                c.diameter = Some(d);
                c.base
                    .params
                    .set("D", SimpleDataContainer::with_value(d, d, None));
            }
            if let (Some(ka), Some(tamb)) = (get("kA"), get("Tamb")) {
                c.set_thermal_loss(ka, tamb);
            }
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            Box::new(c)
        }
        "SimpleHeatExchanger" => {
            let mut c = SimpleHeatExchanger::new(id, label);
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            Box::new(c)
        }
        "HeatExchanger" => {
            let mut c = HeatExchanger::new(id, label);
            apply_hx_params(&mut c, &get);
            Box::new(c)
        }
        "Condenser" => {
            let mut c = Condenser::new(id, label);
            apply_hx_params(&mut c.base, &get);
            if let Some(v) = get("subcooling") {
                c.set_subcooling(v);
            }
            Box::new(c)
        }
        "Desuperheater" => {
            let mut c = Desuperheater::new(id, label);
            apply_hx_params(&mut c.base, &get);
            Box::new(c)
        }
        "ParallelFlowHeatExchanger" => {
            let mut c = ParallelFlowHeatExchanger::new(id, label);
            apply_hx_params(&mut c.base, &get);
            Box::new(c)
        }
        "NTUHeatExchanger" => {
            let mut c = NTUHeatExchanger::new(id, label);
            apply_hx_params(&mut c.base, &get);
            if let Some(v) = get("NTU") {
                c.set_ntu(v);
            }
            if let Some(v) = get("eps") {
                c.set_eps(v);
            }
            if let Some(arr) = get_str("arrangement") {
                c.set_arrangement(arr);
            }
            if let Some(n) = get("num_shell_passes") {
                c.set_num_shell_passes(n as i32);
            }
            Box::new(c)
        }
        "SectionedHeatExchanger" => {
            let ns = get("num_sections").unwrap_or(2.0) as usize;
            let mut c = SectionedHeatExchanger::new(id, label, ns);
            apply_hx_params(&mut c.base, &get);
            Box::new(c)
        }
        "MovingBoundaryHeatExchanger" => {
            let ns = get("num_sections").unwrap_or(2.0) as usize;
            let mut c = MovingBoundaryHeatExchanger::new(id, label, ns);
            apply_hx_params(&mut c.base.base, &get);
            Box::new(c)
        }
        "SolarCollector" => {
            let solar = SolarParams {
                a: get("A").unwrap_or(1.0),
                e: get("E").unwrap_or(1000.0),
                eta_opt: get("eta_opt").unwrap_or(0.8),
                tamb: get("Tamb").unwrap_or(293.15),
                lkf_lin: get("lkf_lin").unwrap_or(3.0),
                lkf_quad: get("lkf_quad").unwrap_or(0.01),
            };
            let mut c = SolarCollector::new(id, label, solar);
            if let Some(v) = get("pr") {
                c.base.set_pr(v);
            }
            if let Some(v) = get("Q") {
                c.base.set_q(v);
            }
            Box::new(c)
        }
        "ParabolicTrough" => {
            let solar = SolarParams {
                a: get("A").unwrap_or(1.0),
                e: get("E").unwrap_or(1000.0),
                eta_opt: get("eta_opt").unwrap_or(0.8),
                tamb: get("Tamb").unwrap_or(293.15),
                lkf_lin: get("lkf_lin").unwrap_or(3.0),
                lkf_quad: get("lkf_quad").unwrap_or(0.01),
            };
            let mut c = ParabolicTrough::new(id, label, solar);
            if let Some(v) = get("doc") {
                c.set_doc(v);
            }
            if let Some(v) = get("aoi") {
                c.set_aoi(v);
            }
            if let (Some(i1), Some(i2)) = (get("iam_1"), get("iam_2")) {
                c.set_iam(i1, i2);
            }
            if let (Some(c1), Some(c2)) = (get("c_1"), get("c_2")) {
                c.set_loss_coeffs(c1, c2);
            }
            if let Some(v) = get("pr") {
                c.base.set_pr(v);
            }
            if let Some(v) = get("Q") {
                c.base.set_q(v);
            }
            Box::new(c)
        }
        "Merge" => Box::new(Merge::new(id, label)),
        "Splitter" => {
            let num_out = get("num_out").unwrap_or(2.0) as usize;
            Box::new(Splitter::new(id, label, num_out))
        }
        "Separator" => Box::new(Separator::new(id, label)),
        "DropletSeparator" => Box::new(DropletSeparator::new(id, label)),
        "Drum" => Box::new(Drum::new(id, label)),
        "EquilibriumSeparator" => Box::new(EquilibriumSeparator::new(id, label)),
        "Node" => {
            let num_out = get("num_out").unwrap_or(2.0) as usize;
            Box::new(Node::new(id, label, num_out))
        }
        "EnergyBus" => Box::new(EnergyBus::new(id, label)),
        "PowerBus" => Box::new(PowerBus::new(id, label)),
        "HeatBus" => Box::new(HeatBus::new(id, label)),
        "PowerSource" => {
            let mut c = PowerSource::new(id, label);
            if let Some(v) = get("E") {
                c.set_e(v);
            }
            Box::new(c)
        }
        "PowerSink" => {
            let mut c = PowerSink::new(id, label);
            if let Some(v) = get("E") {
                c.set_e(v);
            }
            Box::new(c)
        }
        "HeatSource" => {
            let mut c = HeatSource::new(id, label);
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            Box::new(c)
        }
        "HeatSink" => {
            let mut c = HeatSink::new(id, label);
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            Box::new(c)
        }
        "EnergyConverter" => {
            let mut c = EnergyConverter::new(id, label);
            apply_energy_converter_params(&mut c, &get);
            Box::new(c)
        }
        "Generator" => {
            let mut c = Generator::new(id, label);
            apply_energy_converter_params(&mut c.base, &get);
            Box::new(c)
        }
        "Motor" => {
            let mut c = Motor::new(id, label);
            apply_energy_converter_params(&mut c.base, &get);
            Box::new(c)
        }
        "CombustionChamber" => {
            let mut c = CombustionChamber::new(id, label);
            if let Some(v) = get("lamb") {
                c.set_lamb(v);
            }
            if let Some(v) = get("ti") {
                c.set_ti(v);
            }
            if let Some(v) = get("f_nox") {
                c.set_f_nox(v);
            }
            Box::new(c)
        }
        "DiabaticCombustionChamber" => {
            let mut c = DiabaticCombustionChamber::new(id, label);
            if let Some(v) = get("lamb") {
                c.base.set_lamb(v);
            }
            if let Some(v) = get("ti") {
                c.base.set_ti(v);
            }
            if let Some(v) = get("f_nox") {
                c.base.set_f_nox(v);
            }
            if let Some(v) = get("eta") {
                c.set_eta(v);
            }
            if let Some(v) = get("pr") {
                c.set_pr(v);
            }
            Box::new(c)
        }
        "CombustionEngine" => {
            let mut c = CombustionEngine::new(id, label);
            if let Some(v) = get("lamb") {
                c.base.set_lamb(v);
            }
            if let Some(v) = get("ti") {
                c.base.set_ti(v);
            }
            if let Some(v) = get("f_nox") {
                c.base.set_f_nox(v);
            }
            if let Some(v) = get("P") {
                c.set_p(v);
            }
            if let Some(v) = get("Q1") {
                c.set_q1(v);
            }
            if let Some(v) = get("Q2") {
                c.set_q2(v);
            }
            if let Some(v) = get("eta_mech") {
                c.set_eta_mech(v);
            }
            Box::new(c)
        }
        "FuelCell" => {
            let mut c = FuelCell::new(id, label);
            if let Some(v) = get("P") {
                c.set_p(v);
            }
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            if let Some(v) = get("eta") {
                c.set_eta(v);
            }
            if let Some(v) = get("e") {
                c.e = v;
                c.base
                    .params
                    .set("e", SimpleDataContainer::with_value(v, v, None));
            }
            Box::new(c)
        }
        "WaterElectrolyzer" => {
            let mut c = WaterElectrolyzer::new(id, label);
            if let Some(v) = get("P") {
                c.set_p(v);
            }
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            if let Some(v) = get("eta") {
                c.set_eta(v);
            }
            if let Some(v) = get("e") {
                c.e = v;
                c.base
                    .params
                    .set("e", SimpleDataContainer::with_value(v, v, None));
            }
            Box::new(c)
        }
        "DisplacementMachine" => {
            let mut c = DisplacementMachine::new(id, label);
            if let Some(v) = get("dissipation_ratio") {
                c.set_dissipation_ratio(v);
            }
            if let Some(v) = get("P") {
                c.base
                    .params
                    .set("P", SimpleDataContainer::with_value(v, v, None));
            }
            if let Some(v) = get("pr") {
                c.base
                    .params
                    .set("pr", SimpleDataContainer::with_value(v, v, None));
            }
            Box::new(c)
        }
        "PolynomialCompressor" => {
            let mut c = PolynomialCompressor::new(id, label);
            apply_poly_comp_params(&mut c, &get);
            Box::new(c)
        }
        "PolynomialCompressorWithCooling" => {
            let mut c = PolynomialCompressorWithCooling::new(id, label);
            apply_poly_comp_params(&mut c.base, &get);
            Box::new(c)
        }
        "Absorber" => {
            let mut c = Absorber::new(id, label);
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            if let Some(v) = get("xi_weak") {
                c.xi_weak = Some(v);
            }
            if let Some(v) = get("p_abs") {
                c.p_abs = Some(v);
            }
            Box::new(c)
        }
        "Desorber" => {
            let mut c = Desorber::new(id, label);
            if let Some(v) = get("Q") {
                c.set_q(v);
            }
            Box::new(c)
        }
        "Ejector" => {
            let ej = match get_str("model").unwrap_or("hem_constant_pressure") {
                "elbel_0d" | "elbel" | "Elbel0D" => {
                    Ejector::elbel(id, label, get("eta").unwrap_or(0.25))
                }
                "keenan_huang_1d" | "keenan_huang" | "KeenanHuang1D" => Ejector::keenan_huang(
                    id,
                    label,
                    get("eta_nozzle").unwrap_or(0.85),
                    get("phi_mix").unwrap_or(0.85),
                    get("eta_diffuser").unwrap_or(0.85),
                    get("gamma").unwrap_or(1.33),
                ),
                _ => Ejector::hem(
                    id,
                    label,
                    get("eta_nozzle").unwrap_or(0.85),
                    get("eta_mix").unwrap_or(0.85),
                    get("eta_diffuser").unwrap_or(0.85),
                ),
            };
            Box::new(ej)
        }
        other => return Err(format!("unknown component class {other}")),
    };
    Ok(comp)
}

/// The JSON schema for the network export format.
pub fn network_schema() -> Json {
    let mut obj = BTreeMap::new();
    obj.insert("title".to_string(), Json::Str("tesrust network".to_string()));
    obj.insert("type".to_string(), Json::Str("object".to_string()));
    let obj_type = || {
        Json::Obj(BTreeMap::from([(
            "type".to_string(),
            Json::Str("object".to_string()),
        )]))
    };
    let arr_type = || {
        Json::Obj(BTreeMap::from([(
            "type".to_string(),
            Json::Str("array".to_string()),
        )]))
    };
    let mut props = BTreeMap::new();
    props.insert("meta".to_string(), obj_type());
    props.insert("Network".to_string(), obj_type());
    props.insert("Connection".to_string(), obj_type());
    props.insert("Component".to_string(), obj_type());
    props.insert("PowerConnection".to_string(), obj_type());
    props.insert("HeatConnection".to_string(), obj_type());
    props.insert("HAConnection".to_string(), obj_type());
    props.insert("Ref".to_string(), arr_type());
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
        "Source" => make(("in{n}", "0", 0), ("out{n}", "1", 1)),
        "Sink" => make(("in{n}", "1", 1), ("out{n}", "0", 0)),
        "SubsystemInterface" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "num_inter", 1)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "num_inter", 1)));
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "num_power_inter", 0)),
            );
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "num_power_inter", 0)),
            );
            m.insert(
                "heatinlets".to_string(),
                port_entry(("heat_in{n}", "num_heat_inter", 0)),
            );
            m.insert(
                "heatoutlets".to_string(),
                port_entry(("heat_out{n}", "num_heat_inter", 0)),
            );
            Json::Obj(m)
        }
        "HeatExchanger"
        | "Condenser"
        | "Desuperheater"
        | "ParallelFlowHeatExchanger"
        | "NTUHeatExchanger"
        | "SectionedHeatExchanger"
        | "MovingBoundaryHeatExchanger"
        | "Drum" => make(("in{n}", "2", 2), ("out{n}", "2", 2)),
        "DropletSeparator" | "EquilibriumSeparator" | "Separator" => {
            make(("in{n}", "1", 1), ("out{n}", "2", 2))
        }
        "Merge" => make(("in{n}", "num_in", 2), ("out{n}", "1", 1)),
        "Splitter" => make(("in{n}", "1", 1), ("out{n}", "num_out", 2)),
        "Node" => make(("in{n}", "num_in", 1), ("out{n}", "num_out", 1)),
        "Absorber" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "2", 2)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "1", 1)));
            m.insert(
                "heatoutlets".to_string(),
                port_entry(("heat_out{n}", "1", 0)),
            );
            Json::Obj(m)
        }
        "Desorber" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "1", 1)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "2", 2)));
            m.insert("heatinlets".to_string(), port_entry(("heat_in{n}", "1", 0)));
            Json::Obj(m)
        }
        "Ejector" => make(("in{n}", "2", 2), ("out{n}", "1", 1)),
        "PowerBus" | "EnergyBus" => {
            let mut m = BTreeMap::new();
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "num_in", 1)),
            );
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "num_out", 1)),
            );
            Json::Obj(m)
        }
        "HeatBus" => {
            let mut m = BTreeMap::new();
            m.insert(
                "heatinlets".to_string(),
                port_entry(("heat_in{n}", "num_in", 1)),
            );
            m.insert(
                "heatoutlets".to_string(),
                port_entry(("heat_out{n}", "num_out", 1)),
            );
            Json::Obj(m)
        }
        "Generator" | "Motor" | "EnergyConverter" => {
            let mut m = BTreeMap::new();
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "1", 1)),
            );
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "1", 1)),
            );
            Json::Obj(m)
        }
        "PowerSource" => {
            let mut m = BTreeMap::new();
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "1", 1)),
            );
            Json::Obj(m)
        }
        "PowerSink" => {
            let mut m = BTreeMap::new();
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "1", 1)),
            );
            Json::Obj(m)
        }
        "HeatSource" => {
            let mut m = BTreeMap::new();
            m.insert(
                "heatoutlets".to_string(),
                port_entry(("heat_out{n}", "1", 1)),
            );
            Json::Obj(m)
        }
        "HeatSink" => {
            let mut m = BTreeMap::new();
            m.insert("heatinlets".to_string(), port_entry(("heat_in{n}", "1", 1)));
            Json::Obj(m)
        }
        "CombustionChamber" | "DiabaticCombustionChamber" => {
            make(("in{n}", "2", 2), ("out{n}", "1", 1))
        }
        "CombustionEngine" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "4", 4)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "3", 3)));
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "1", 0)),
            );
            Json::Obj(m)
        }
        "FuelCell" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "3", 3)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "2", 2)));
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "1", 0)),
            );
            Json::Obj(m)
        }
        "WaterElectrolyzer" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "2", 2)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "3", 3)));
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "1", 0)),
            );
            Json::Obj(m)
        }
        "Pump"
        | "Compressor"
        | "TurboCompressor"
        | "DisplacementMachine"
        | "PolynomialCompressor" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "1", 1)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "1", 1)));
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "1", 0)),
            );
            Json::Obj(m)
        }
        "PolynomialCompressorWithCooling" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "1", 1)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "1", 1)));
            m.insert(
                "powerinlets".to_string(),
                port_entry(("power_in{n}", "1", 0)),
            );
            m.insert(
                "heatoutlets".to_string(),
                port_entry(("heat_out{n}", "1", 0)),
            );
            Json::Obj(m)
        }
        "Turbine" | "SteamTurbine" => {
            let mut m = BTreeMap::new();
            m.insert("inlets".to_string(), port_entry(("in{n}", "1", 1)));
            m.insert("outlets".to_string(), port_entry(("out{n}", "1", 1)));
            m.insert(
                "poweroutlets".to_string(),
                port_entry(("power_out{n}", "1", 0)),
            );
            Json::Obj(m)
        }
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
///
/// Respects `"Network"."backend"` when present and falls back to
/// [`MockFluidBackend`](crate::fluid::MockFluidBackend) for legacy files.
/// Prefer [`network_from_json_with_backend`] to specify a backend explicitly.
pub fn network_from_json(json_file_path: &str) -> Result<Network, String> {
    let text =
        std::fs::read_to_string(json_file_path).map_err(|e| format!("read {json_file_path}: {e}"))?;
    let data = Json::parse(&text)?;
    network_from_dict(&data)
}

/// Load a network from a JSON file path using an explicit
/// [`FluidBackend`](crate::fluid::FluidBackend).
pub fn network_from_json_with_backend(
    json_file_path: &str,
    backend: Box<dyn crate::fluid::FluidBackend>,
) -> Result<Network, String> {
    let text =
        std::fs::read_to_string(json_file_path).map_err(|e| format!("read {json_file_path}: {e}"))?;
    let data = Json::parse(&text)?;
    network_from_dict_with_backend(&data, backend)
}

/// The CSV of connection results (label + m, p, h, T if available), written
/// with the `csv` crate (RFC 4180 compliant).
pub fn save_csv(network: &Network, backend: &dyn crate::fluid::FluidBackend) -> String {
    let mut wtr = csv::Writer::from_writer(Vec::new());
    let _ = wtr.write_record(["label", "m [kg/s]", "p [Pa]", "h [J/kg]", "T [K]"]);
    for c in &network.connections {
        let b = c.base();
        let t = c.temperature(backend).unwrap_or(f64::NAN);
        let _ = wtr.write_record([
            b.label.as_str(),
            &b.m.to_string(),
            &b.p.to_string(),
            &b.h.to_string(),
            &t.to_string(),
        ]);
    }
    String::from_utf8(wtr.into_inner().unwrap_or_default()).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::components::CompVar;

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
        let mut nw = Network::mock();
        nw.add_component(Source::new(CompId(0), "src"));
        nw.add_component(SimpleHeatExchanger::new(CompId(1), "hx"));
        let c = nw.add_connection(Connection::new(ConnectionBase::new(
            ConnId(0),
            "c1",
            (CompId(0), "out1".into()),
            (CompId(1), "in1".into()),
        )));
        {
            let conn = nw.connection_mut(c);
            conn.base_mut().m = 1.0;
            conn.base_mut().p = 1e5;
            conn.base_mut().h = 300e3;
            conn.base_mut().fluid =
                FluidComposition::from_map(&[("water".to_string(), 1.0)]);
        }
        let export = export_network(&nw);
        let text = export.to_string_pretty();
        let imported = Json::parse(&text).unwrap();
        let nw2 = network_from_dict(&imported).unwrap();
        assert_eq!(nw2.connections.len(), 1);
        assert_eq!(nw2.components.len(), 2);
    }

    #[test]
    fn port_schema_covers_all_required_classes() {
        let check_key = |class: &str, key: &str| {
            let s = port_schema(class);
            let Json::Obj(m) = s else {
                panic!("expected object for {class}");
            };
            assert!(m.contains_key(key), "{class} missing key {key}");
        };
        check_key("SubsystemInterface", "inlets");
        check_key("SubsystemInterface", "poweroutlets");
        for class in ["HeatExchanger", "Condenser", "Drum"] {
            let s = port_schema(class);
            assert_eq!(
                s.get("inlets").and_then(|x| x.get("min")).and_then(|x| x.as_f64()),
                Some(2.0)
            );
            assert_eq!(
                s.get("outlets").and_then(|x| x.get("min")).and_then(|x| x.as_f64()),
                Some(2.0)
            );
        }
        assert_eq!(
            port_schema("Merge")
                .get("inlets")
                .and_then(|x| x.get("parameter"))
                .and_then(|x| x.as_str()),
            Some("num_in")
        );
        assert_eq!(
            port_schema("Splitter")
                .get("outlets")
                .and_then(|x| x.get("parameter"))
                .and_then(|x| x.as_str()),
            Some("num_out")
        );
        assert_eq!(
            port_schema("Absorber")
                .get("inlets")
                .and_then(|x| x.get("min"))
                .and_then(|x| x.as_f64()),
            Some(2.0)
        );
        assert_eq!(
            port_schema("Desorber")
                .get("outlets")
                .and_then(|x| x.get("min"))
                .and_then(|x| x.as_f64()),
            Some(2.0)
        );
        assert_eq!(
            port_schema("Ejector")
                .get("inlets")
                .and_then(|x| x.get("min"))
                .and_then(|x| x.as_f64()),
            Some(2.0)
        );
        check_key("PowerBus", "powerinlets");
        check_key("PowerBus", "poweroutlets");
        check_key("HeatBus", "heatinlets");
        check_key("HeatBus", "heatoutlets");
        check_key("Generator", "powerinlets");
        check_key("Generator", "poweroutlets");
        check_key("Motor", "powerinlets");
        check_key("Motor", "poweroutlets");
    }

    /// Build a rich integrated network containing:
    /// `Pump`, `Pipe`, `Valve`, `HeatExchanger`, `Turbine`, `PowerConnection`,
    /// `Generator`, `PowerSink`, `Absorber`, `Ejector`, and `Ref`.
    fn build_full_roundtrip_network() -> Network {
        let mut nw = Network::mock();
        let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

        // --- Branch 1: Source -> Pump -> Pipe -> HeatExchanger (hot) -> Valve -> Sink
        //               Source -> HeatExchanger (cold, m via Ref) -> Sink
        let src_hot = nw.add_component(Source::new(CompId(0), "src_hot"));
        let mut pump = Pump::new(CompId(0), "pump");
        pump.set_eta_s(0.82);
        pump.set_pr(5.0);
        let pump_id = nw.add_component(pump);

        let mut pipe = Pipe::new(CompId(0), "pipe");
        pipe.set_pr(0.98);
        pipe.set_q(-2_000.0);
        let pipe_id = nw.add_component(pipe);

        let mut hx = HeatExchanger::new(CompId(0), "hx");
        hx.set_ttd_u(10.0);
        hx.set_pr1(0.99);
        hx.set_pr2(0.99);
        let hx_id = nw.add_component(hx);

        let mut valve = Valve::new(CompId(0), "valve");
        valve.set_pr(0.5);
        let valve_id = nw.add_component(valve);
        let snk_hot = nw.add_component(Sink::new(CompId(0), "snk_hot"));

        let src_cold = nw.add_component(Source::new(CompId(0), "src_cold"));
        let snk_cold = nw.add_component(Sink::new(CompId(0), "snk_cold"));

        let mut c0 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "hot_in",
            (src_hot, "out1".into()),
            (pump_id, "in1".into()),
        ));
        c0.set_m(2.0);
        c0.set_p(1e5);
        c0.set_t(350.0);
        c0.base_mut().fluid = water.clone();
        let c0_id = nw.add_connection(c0);

        let mut c1 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "pump_out",
            (pump_id, "out1".into()),
            (pipe_id, "in1".into()),
        ));
        c1.base_mut().fluid = water.clone();
        nw.add_connection(c1);

        let mut c2 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "pipe_out",
            (pipe_id, "out1".into()),
            (hx_id, "in1".into()),
        ));
        c2.base_mut().fluid = water.clone();
        nw.add_connection(c2);

        let mut c3 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "hx_hot_out",
            (hx_id, "out1".into()),
            (valve_id, "in1".into()),
        ));
        c3.base_mut().fluid = water.clone();
        nw.add_connection(c3);

        let mut c4 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "valve_out",
            (valve_id, "out1".into()),
            (snk_hot, "in1".into()),
        ));
        c4.base_mut().fluid = water.clone();
        nw.add_connection(c4);

        // Intentionally use a label ("a_cold_in") that sorts before "pipe_out"
        // to verify connection_order preserves hot/cold port ordering.
        let mut c5 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "a_cold_in",
            (src_cold, "out1".into()),
            (hx_id, "in2".into()),
        ));
        c5.set_p(2e5);
        c5.set_t(290.0);
        c5.base_mut().fluid = water.clone();
        let c5_id = nw.add_connection(c5);

        let mut c6 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "a_cold_out",
            (hx_id, "out2".into()),
            (snk_cold, "in1".into()),
        ));
        c6.base_mut().fluid = water.clone();
        nw.add_connection(c6);

        // Ref: cold mass flow = 1.5 * hot mass flow + 0.0 -> 3.0 kg/s.
        nw.add_ref(c5_id, Ref::with_quantity(c0_id, Quantity::MassFlow, 1.5, 0.0));

        // --- Branch 2: Turbine -> PowerConnection -> Generator -> PowerConnection -> PowerSink
        let src_t = nw.add_component(Source::new(CompId(0), "src_turb"));
        let mut tb = Turbine::new(CompId(0), "turb");
        tb.set_eta_s(0.85);
        tb.set_pr(0.2);
        let tb_id = nw.add_component(tb);
        let snk_t = nw.add_component(Sink::new(CompId(0), "snk_turb"));

        let mut gen = Generator::new(CompId(0), "gen");
        gen.set_eta(0.96);
        let gen_id = nw.add_component(gen);
        let psnk_id = nw.add_component(PowerSink::new(CompId(0), "grid"));

        let mut ct0 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "turb_in",
            (src_t, "out1".into()),
            (tb_id, "in1".into()),
        ));
        ct0.set_m(1.5);
        ct0.set_p(10e5);
        ct0.set_t(600.0);
        ct0.base_mut().fluid = water.clone();
        nw.add_connection(ct0);

        let mut ct1 = Connection::new(ConnectionBase::new(
            ConnId(0),
            "turb_out",
            (tb_id, "out1".into()),
            (snk_t, "in1".into()),
        ));
        ct1.base_mut().fluid = water.clone();
        nw.add_connection(ct1);

        nw.add_power_connection(PowerConnection::new(
            ConnId(0),
            "shaft",
            (tb_id, "power_out1".into()),
            (gen_id, "power_in1".into()),
        ));
        nw.add_power_connection(PowerConnection::new(
            ConnId(0),
            "elec",
            (gen_id, "power_out1".into()),
            (psnk_id, "power_in1".into()),
        ));

        // --- Branch 3: Absorber (LiBr-water solution; Q specified, weak outlet h solved)
        let src_vap = nw.add_component(Source::new(CompId(0), "src_vap"));
        let src_str = nw.add_component(Source::new(CompId(0), "src_str"));
        let mut abs = Absorber::new(CompId(0), "absorber");
        abs.set_q(-137_200.0);
        abs.xi_weak = Some(0.54);
        abs.p_abs = Some(1_000.0);
        let abs_id = nw.add_component(abs);
        let snk_weak = nw.add_component(Sink::new(CompId(0), "snk_weak"));

        let mut ca_vap = Connection::new(ConnectionBase::new(
            ConnId(0),
            "abs_vapor_in",
            (src_vap, "out1".into()),
            (abs_id, "in1".into()),
        ));
        ca_vap.set_m(0.05);
        ca_vap.set_p(1_000.0);
        ca_vap.set_h(2_514_000.0);
        ca_vap.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.0), ("water".into(), 1.0)]);
        nw.add_connection(ca_vap);

        let mut ca_str = Connection::new(ConnectionBase::new(
            ConnId(0),
            "abs_strong_in",
            (src_str, "out1".into()),
            (abs_id, "in2".into()),
        ));
        ca_str.set_p(1_000.0);
        ca_str.set_h(120_000.0);
        ca_str.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.60), ("water".into(), 0.40)]);
        nw.add_connection(ca_str);

        let mut ca_wk = Connection::new(ConnectionBase::new(
            ConnId(0),
            "abs_weak_out",
            (abs_id, "out1".into()),
            (snk_weak, "in1".into()),
        ));
        ca_wk.base_mut().fluid =
            FluidComposition::from_map(&[("LiBr".into(), 0.54), ("water".into(), 0.46)]);
        nw.add_connection(ca_wk);

        // --- Branch 4: Ejector (HEM model)
        let src_ej_m = nw.add_component(Source::new(CompId(0), "src_ej_m"));
        let src_ej_s = nw.add_component(Source::new(CompId(0), "src_ej_s"));
        let ej_id = nw.add_component(Ejector::hem(CompId(0), "ejector", 0.85, 0.85, 0.85));
        let snk_ej = nw.add_component(Sink::new(CompId(0), "snk_ej"));

        let mut ce_m = Connection::new(ConnectionBase::new(
            ConnId(0),
            "ej_motive",
            (src_ej_m, "out1".into()),
            (ej_id, "in1".into()),
        ));
        ce_m.set_m(1.0);
        ce_m.set_p(5e5);
        ce_m.set_h(500_000.0);
        ce_m.base_mut().fluid = water.clone();
        nw.add_connection(ce_m);

        let mut ce_s = Connection::new(ConnectionBase::new(
            ConnId(0),
            "ej_suction",
            (src_ej_s, "out1".into()),
            (ej_id, "in2".into()),
        ));
        ce_s.set_m(0.5);
        ce_s.set_p(1e5);
        ce_s.set_h(100_000.0);
        ce_s.base_mut().fluid = water.clone();
        nw.add_connection(ce_s);

        let mut ce_o = Connection::new(ConnectionBase::new(
            ConnId(0),
            "ej_discharge",
            (ej_id, "out1".into()),
            (snk_ej, "in1".into()),
        ));
        ce_o.base_mut().fluid = water;
        nw.add_connection(ce_o);

        nw
    }

    #[test]
    fn roundtrip_full_network_pre_and_post_solve() {
        // 1. Pre-solve export -> JSON -> re-import -> solve("design")
        let mut nw_orig = build_full_roundtrip_network();
        let json_pre = export_network(&nw_orig).to_string_pretty();
        let mut nw_re = network_from_dict(&Json::parse(&json_pre).unwrap()).unwrap();

        assert_eq!(nw_orig.solve("design").unwrap(), Status::Success);
        assert_eq!(nw_re.solve("design").unwrap(), Status::Success);

        assert_eq!(nw_re.connections.len(), nw_orig.connections.len());
        assert_eq!(nw_re.power_connections.len(), 2);
        assert_eq!(nw_re.refs.len(), 1);

        // Every fluid connection (m, p, h) matches after round-trip solve.
        for (c1, c2) in nw_orig.connections.iter().zip(nw_re.connections.iter()) {
            assert_eq!(c1.base().label, c2.base().label);
            assert!(
                (c1.base().m - c2.base().m).abs() < 1e-6,
                "{}: m mismatch {} vs {}",
                c1.base().label,
                c1.base().m,
                c2.base().m
            );
            assert!(
                (c1.base().p - c2.base().p).abs() < 1e-3,
                "{}: p mismatch {} vs {}",
                c1.base().label,
                c1.base().p,
                c2.base().p
            );
            assert!(
                (c1.base().h - c2.base().h).abs() < 1e-2,
                "{}: h mismatch {} vs {}",
                c1.base().label,
                c1.base().h,
                c2.base().h
            );
        }

        // Verify Ref worked (cold inlet m = 3.0 kg/s).
        let cold_in = nw_re
            .connections
            .iter()
            .find(|c| c.base().label == "a_cold_in")
            .unwrap();
        assert!((cold_in.base().m - 3.0).abs() < 1e-6);

        // Verify PowerConnection / Generator / PowerSink results.
        let p_turb = nw_re
            .components
            .iter()
            .find(|c| c.base().label == "turb")
            .unwrap()
            .comp_var_value(CompVar::Power);
        let e_elec = nw_re.power_connections[1].e();
        assert!(p_turb < 0.0);
        assert!((e_elec - (-p_turb) * 0.96).abs() < 1e-3);
        let psnk = nw_re
            .components
            .iter()
            .find(|c| c.base().label == "grid")
            .unwrap()
            .as_any()
            .downcast_ref::<PowerSink>()
            .unwrap();
        assert!((psnk.e - e_elec).abs() < 1e-3);

        // Verify Absorber solved weak outlet h = 85_000 J/kg and m = 0.50 kg/s.
        let abs_out = nw_re
            .connections
            .iter()
            .find(|c| c.base().label == "abs_weak_out")
            .unwrap();
        assert!((abs_out.base().m - 0.50).abs() < 1e-6);
        assert!((abs_out.base().h - 85_000.0).abs() < 1e-2);

        // Verify Ejector lifted discharge pressure between suction (1 bar) and motive (5 bar).
        let ej_out = nw_re
            .connections
            .iter()
            .find(|c| c.base().label == "ej_discharge")
            .unwrap();
        assert!((ej_out.base().m - 1.5).abs() < 1e-6);
        assert!(ej_out.base().p > 1e5 && ej_out.base().p < 5e5);

        // 2. Post-solve export -> JSON -> re-import -> solve("design") again!
        let json_post = export_network(&nw_orig).to_string_pretty();
        let mut nw_post = network_from_dict(&Json::parse(&json_post).unwrap()).unwrap();
        assert_eq!(nw_post.solve("design").unwrap(), Status::Success);
        assert!((nw_post.power_connections[1].e() - e_elec).abs() < 1e-3);
        let ej_out_post = nw_post
            .connections
            .iter()
            .find(|c| c.base().label == "ej_discharge")
            .unwrap();
        assert!((ej_out_post.base().p - ej_out.base().p).abs() < 1e-3);
    }

    #[test]
    fn roundtrip_heat_connection_ha_connection_and_ejector_models() {
        let mut nw = Network::mock();
        let hs = nw.add_component(HeatSource::new(CompId(0), "hsrc"));
        let hb = nw.add_component(HeatBus::new(CompId(0), "hbus"));
        let hk = nw.add_component(HeatSink::new(CompId(0), "hsnk"));
        nw.components[hs.0]
            .as_any_mut()
            .downcast_mut::<HeatSource>()
            .unwrap()
            .set_q(5_000.0);

        nw.add_heat_connection(HeatConnection::new(
            ConnId(0),
            "q_in",
            (hs, "heat_out1".into()),
            (hb, "heat_in1".into()),
        ));
        nw.add_heat_connection(HeatConnection::new(
            ConnId(0),
            "q_out",
            (hb, "heat_out1".into()),
            (hk, "heat_in1".into()),
        ));

        let s_ha = nw.add_component(Source::new(CompId(0), "ha_src"));
        let k_ha = nw.add_component(Sink::new(CompId(0), "ha_snk"));
        let mut ha = HAConnection::new(
            ConnId(0),
            "air_stream",
            (s_ha, "out1".into()),
            (k_ha, "in1".into()),
        );
        ha.set_m(2.5);
        ha.set_p(101_325.0);
        ha.set_h(50_000.0);
        ha.set_w(0.012);
        ha.set_r(0.55);
        nw.add_ha_connection(ha);

        // Also include Elbel and Keenan-Huang ejectors to verify model round-trip.
        nw.add_component(Ejector::elbel(CompId(0), "ej_elbel", 0.31));
        nw.add_component(Ejector::keenan_huang(
            CompId(0),
            "ej_kh",
            0.88,
            0.84,
            0.82,
            1.28,
        ));

        let json_text = export_network(&nw).to_string_pretty();
        let parsed = Json::parse(&json_text).unwrap();
        assert!(parsed.get("HeatConnection").is_some());
        assert!(parsed.get("HAConnection").is_some());

        let mut nw2 = network_from_dict(&parsed).unwrap();
        assert_eq!(nw2.heat_connections.len(), 2);
        assert_eq!(nw2.ha_connections.len(), 1);
        let ha2 = &nw2.ha_connections[0];
        assert_eq!(ha2.base.label, "air_stream");
        assert!((ha2.base.m - 2.5).abs() < 1e-12);
        assert!((ha2.base.p - 101_325.0).abs() < 1e-12);
        assert!((ha2.base.h - 50_000.0).abs() < 1e-12);
        assert!((ha2.w - 0.012).abs() < 1e-12);
        assert!((ha2.r_spec - 0.55).abs() < 1e-12);
        assert!(ha2.spec_w);
        assert!(ha2.spec_r);

        // Verify Ejector model variants and parameters survived.
        let ej_elbel = nw2
            .components
            .iter()
            .find(|c| c.base().label == "ej_elbel")
            .unwrap()
            .as_any()
            .downcast_ref::<Ejector>()
            .unwrap();
        match ej_elbel.model {
            EjectorModelKind::Elbel0D { eta } => assert!((eta - 0.31).abs() < 1e-12),
            _ => panic!("expected Elbel0D"),
        }
        let ej_kh = nw2
            .components
            .iter()
            .find(|c| c.base().label == "ej_kh")
            .unwrap()
            .as_any()
            .downcast_ref::<Ejector>()
            .unwrap();
        match ej_kh.model {
            EjectorModelKind::KeenanHuang1D {
                eta_nozzle,
                phi_mix,
                eta_diffuser,
                gamma,
            } => {
                assert!((eta_nozzle - 0.88).abs() < 1e-12);
                assert!((phi_mix - 0.84).abs() < 1e-12);
                assert!((eta_diffuser - 0.82).abs() < 1e-12);
                assert!((gamma - 1.28).abs() < 1e-12);
            }
            _ => panic!("expected KeenanHuang1D"),
        }

        // Solve the heat-bus portion (drop standalone ejectors/HA so system is square).
        nw2.components.retain(|c| !matches!(c.kind(), "Ejector" | "Source" | "Sink"));
        nw2.ha_connections.clear();
        assert_eq!(nw2.solve("design").unwrap(), Status::Success);
        assert!((nw2.heat_connections[1].e() - 5_000.0).abs() < 1e-6);
    }

    #[test]
    fn all_component_classes_roundtrip() {
        let solar = SolarParams {
            a: 25.0,
            e: 850.0,
            eta_opt: 0.78,
            tamb: 298.15,
            lkf_lin: 2.5,
            lkf_quad: 0.008,
        };
        let mut nw = Network::mock();
        nw.add_component(Source::new(CompId(0), "c_source"));
        nw.add_component(Sink::new(CompId(0), "c_sink"));
        nw.add_component(CycleCloser::new(CompId(0), "c_cycle"));
        nw.add_component(SubsystemInterface::new(CompId(0), "c_sub", 2, 1, 1));
        nw.add_component(Pump::new(CompId(0), "c_pump"));
        nw.add_component(Compressor::new(CompId(0), "c_comp"));
        nw.add_component(Turbine::new(CompId(0), "c_turb"));
        nw.add_component(SteamTurbine::new(CompId(0), "c_sturb"));
        nw.add_component(TurboCompressor::new(CompId(0), "c_tcomp"));
        nw.add_component(DisplacementMachine::new(CompId(0), "c_disp"));
        nw.add_component(PolynomialCompressor::new(CompId(0), "c_poly"));
        nw.add_component(PolynomialCompressorWithCooling::new(CompId(0), "c_polyc"));
        nw.add_component(Valve::new(CompId(0), "c_valve"));
        let mut pipe = Pipe::new(CompId(0), "c_pipe");
        pipe.set_darcy(50.0, 0.1, 1e-4);
        pipe.set_thermal_loss(12.0, 293.15);
        nw.add_component(pipe);
        nw.add_component(SimpleHeatExchanger::new(CompId(0), "c_shx"));
        nw.add_component(HeatExchanger::new(CompId(0), "c_hx"));
        let mut cond = Condenser::new(CompId(0), "c_cond");
        cond.set_subcooling(5.0);
        nw.add_component(cond);
        nw.add_component(Desuperheater::new(CompId(0), "c_dsh"));
        nw.add_component(ParallelFlowHeatExchanger::new(CompId(0), "c_pfhx"));
        let mut ntu = NTUHeatExchanger::new(CompId(0), "c_ntu");
        ntu.set_ntu(2.5);
        ntu.set_arrangement("shell");
        ntu.set_num_shell_passes(2);
        nw.add_component(ntu);
        nw.add_component(SectionedHeatExchanger::new(CompId(0), "c_sec", 4));
        nw.add_component(MovingBoundaryHeatExchanger::new(CompId(0), "c_mb", 3));
        nw.add_component(SolarCollector::new(CompId(0), "c_solar", solar.clone()));
        nw.add_component(ParabolicTrough::new(CompId(0), "c_trough", solar));
        nw.add_component(Merge::new(CompId(0), "c_merge"));
        nw.add_component(Splitter::new(CompId(0), "c_split", 3));
        nw.add_component(Separator::new(CompId(0), "c_sep"));
        nw.add_component(DropletSeparator::new(CompId(0), "c_dsep"));
        nw.add_component(Drum::new(CompId(0), "c_drum"));
        nw.add_component(EquilibriumSeparator::new(CompId(0), "c_eqsep"));
        nw.add_component(Node::new(CompId(0), "c_node", 3));
        nw.add_component(EnergyBus::new(CompId(0), "c_ebus"));
        nw.add_component(PowerBus::new(CompId(0), "c_pbus"));
        nw.add_component(HeatBus::new(CompId(0), "c_hbus"));
        nw.add_component(PowerSource::new(CompId(0), "c_psrc"));
        nw.add_component(PowerSink::new(CompId(0), "c_psnk"));
        nw.add_component(HeatSource::new(CompId(0), "c_hsrc"));
        nw.add_component(HeatSink::new(CompId(0), "c_hsnk"));
        nw.add_component(EnergyConverter::new(CompId(0), "c_econv"));
        nw.add_component(Generator::new(CompId(0), "c_gen"));
        nw.add_component(Motor::new(CompId(0), "c_mot"));
        nw.add_component(CombustionChamber::new(CompId(0), "c_cc"));
        nw.add_component(DiabaticCombustionChamber::new(CompId(0), "c_dcc"));
        nw.add_component(CombustionEngine::new(CompId(0), "c_ce"));
        nw.add_component(FuelCell::new(CompId(0), "c_fc"));
        nw.add_component(WaterElectrolyzer::new(CompId(0), "c_we"));
        nw.add_component(Absorber::new(CompId(0), "c_abs"));
        let mut des = Desorber::new(CompId(0), "c_des");
        des.set_q(147_000.0);
        nw.add_component(des);
        nw.add_component(Ejector::hem(CompId(0), "c_ej", 0.85, 0.85, 0.85));

        let exported = export_network(&nw).to_string_pretty();
        let nw2 = network_from_dict(&Json::parse(&exported).unwrap()).unwrap();
        assert_eq!(nw2.components.len(), nw.components.len());
        for (a, b) in nw.components.iter().zip(nw2.components.iter()) {
            assert_eq!(a.kind(), b.kind());
            assert_eq!(a.base().label, b.base().label);
        }

        // Spot-check restored specialized parameters.
        let pipe2 = nw2
            .components
            .iter()
            .find(|c| c.base().label == "c_pipe")
            .unwrap()
            .as_any()
            .downcast_ref::<Pipe>()
            .unwrap();
        assert_eq!(pipe2.length, Some(50.0));
        assert_eq!(pipe2.diameter, Some(0.1));
        assert_eq!(pipe2.roughness, Some(1e-4));
        assert_eq!(pipe2.ka, Some(12.0));
        assert_eq!(pipe2.t_amb, Some(293.15));

        let cond2 = nw2
            .components
            .iter()
            .find(|c| c.base().label == "c_cond")
            .unwrap()
            .as_any()
            .downcast_ref::<Condenser>()
            .unwrap();
        assert_eq!(cond2.subcooling, 5.0);

        let ntu2 = nw2
            .components
            .iter()
            .find(|c| c.base().label == "c_ntu")
            .unwrap()
            .as_any()
            .downcast_ref::<NTUHeatExchanger>()
            .unwrap();
        assert_eq!(ntu2.ntu, 2.5);
        assert_eq!(ntu2.arrangement, "shell");
        assert_eq!(ntu2.num_shell_passes, 2);

        let split2 = nw2
            .components
            .iter()
            .find(|c| c.base().label == "c_split")
            .unwrap()
            .as_any()
            .downcast_ref::<Splitter>()
            .unwrap();
        assert_eq!(split2.num_out, 3);

        let des2 = nw2
            .components
            .iter()
            .find(|c| c.base().label == "c_des")
            .unwrap()
            .as_any()
            .downcast_ref::<Desorber>()
            .unwrap();
        assert_eq!(des2.q, 147_000.0);
    }

    #[test]
    fn export_and_import_preserve_explicit_backend() {
        let mut nw = Network::if97();
        let src = nw.add_component(Source::new(CompId(0), "src"));
        let snk = nw.add_component(Sink::new(CompId(1), "snk"));
        let mut c = Connection::new(ConnectionBase::new(
            ConnId(0),
            "c0",
            (src, "out1".into()),
            (snk, "in1".into()),
        ));
        c.set_m(1.0);
        c.set_p(1e5);
        c.set_t(293.15);
        c.base_mut().fluid = FluidComposition::from_map(&[("water".into(), 1.0)]);
        nw.add_connection(c);

        let exported = export_network(&nw);
        assert_eq!(
            exported
                .get("Network")
                .and_then(|n| n.get("backend"))
                .and_then(|b| b.as_str()),
            Some("IF97")
        );

        let restored = network_from_dict(&exported).unwrap();
        assert_eq!(restored.backend.name(), "IF97");

        let overridden = network_from_dict_with_backend(
            &exported,
            Box::new(crate::fluid::IncompressibleBackend::new()),
        )
        .unwrap();
        assert_eq!(overridden.backend.name(), "incompressible");
    }
}
