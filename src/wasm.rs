//! Zero-dependency WebAssembly (`wasm32-unknown-unknown`) bindings for running
//! `tesrust` simulations directly in the browser (e.g. GitHub Pages mdBook).

use std::cell::RefCell;

use crate::components::{CompId, CompVar, Ejector, Pump, Sink, Source};
use crate::connections::{ConnId, Connection, ConnectionBase};
use crate::data::FluidComposition;
use crate::fluid::MockFluidBackend;
use crate::solver::Network;

thread_local! {
    static OUT_BUF: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

fn store_output(s: String) -> usize {
    let bytes = s.into_bytes();
    let len = bytes.len();
    OUT_BUF.with(|b| *b.borrow_mut() = bytes);
    len
}

/// Pointer to the last UTF-8 output buffer in WASM linear memory.
#[no_mangle]
pub extern "C" fn wasm_out_ptr() -> *const u8 {
    OUT_BUF.with(|b| b.borrow().as_ptr())
}

/// Byte length of the last UTF-8 output buffer.
#[no_mangle]
pub extern "C" fn wasm_out_len() -> usize {
    OUT_BUF.with(|b| b.borrow().len())
}

fn json_f64(v: f64, prec: usize) -> String {
    if v.is_finite() {
        format!("{v:.prec$}")
    } else {
        "null".to_string()
    }
}

fn escape_json(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 16);
    for ch in s.chars() {
        match ch {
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

/// Solve `Source -> Pump -> Sink` (water) in WASM and return JSON with solved
/// values plus live P&ID circuit SVG and `log(p)-h` SVG.
#[no_mangle]
pub extern "C" fn wasm_run_pump(
    m: f64,
    p_in_bar: f64,
    p_out_bar: f64,
    t_c: f64,
    eta_s: f64,
) -> usize {
    let mut nw = Network::new();
    let src = nw.add_component(Source::new(CompId(0), "src"));
    let snk = nw.add_component(Sink::new(CompId(1), "snk"));
    let pu = nw.add_component(Pump::new(CompId(2), "pump"));

    let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);
    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0),
        "inc",
        (src, "out1".into()),
        (pu, "in1".into()),
    ));
    inc.set_m(m);
    inc.set_p(p_in_bar * 1e5);
    inc.set_t(t_c + 273.15);
    inc.base_mut().fluid = fl.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1),
        "outg",
        (pu, "out1".into()),
        (snk, "in1".into()),
    ));
    outg.set_p(p_out_bar * 1e5);
    outg.base_mut().fluid = fl;

    nw.add_connection(inc);
    nw.add_connection(outg);
    if let Some(p) = nw.components[2].as_any_mut().downcast_mut::<Pump>() {
        p.set_eta_s(eta_s);
    }

    let status = nw
        .solve("design")
        .map(|s| format!("{s:?}"))
        .unwrap_or_else(|e| format!("Error: {e}"));
    let h_in = nw.connection(ConnId(0)).base().h / 1e3;
    let h_out = nw.connection(ConnId(1)).base().h / 1e3;
    let p_w = nw.components[2].comp_var_value(CompVar::Power);
    let circuit_svg = escape_json(&nw.to_circuit_svg());
    let ph_svg = escape_json(&nw.to_ph_svg());
    let ts_svg = escape_json(&nw.to_ts_svg());

    let json = format!(
        "{{\"status\":\"{status}\",\"h_in_kj\":{},\"h_out_kj\":{},\"power_w\":{},\"circuit_svg\":\"{circuit_svg}\",\"ph_svg\":\"{ph_svg}\",\"ts_svg\":\"{ts_svg}\"}}",
        json_f64(h_in, 4),
        json_f64(h_out, 4),
        json_f64(p_w, 3),
    );
    store_output(json)
}

/// Allocate an input buffer in WASM linear memory so JS can write a JSON
/// network string and pass `(ptr, len)` to [`wasm_solve_json`].
#[no_mangle]
pub extern "C" fn wasm_in_ptr(len: usize) -> *mut u8 {
    IN_BUF.with(|b| {
        let mut buf = b.borrow_mut();
        buf.resize(len, 0);
        buf.as_mut_ptr()
    })
}

thread_local! {
    static IN_BUF: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Parse a `tesrust` network JSON from the input buffer, solve it in WASM, and
/// return JSON with solved connection states plus P&ID, `log(p)-h`, and `T-s` SVGs.
#[no_mangle]
pub extern "C" fn wasm_solve_json(len: usize) -> usize {
    let input = IN_BUF.with(|b| {
        let buf = b.borrow();
        String::from_utf8_lossy(&buf[..len.min(buf.len())]).into_owned()
    });
    let parsed = crate::io::Json::parse(&input).and_then(|j| crate::io::network_from_dict(&j));
    match parsed {
        Ok(mut nw) => {
            let status = nw
                .solve("design")
                .map(|s| format!("{s:?}"))
                .unwrap_or_else(|e| format!("Error: {e}"));
            let mut conns = String::from("[");
            for (i, c) in nw.connections.iter().enumerate() {
                if i > 0 {
                    conns.push(',');
                }
                let b = c.base();
                conns.push_str(&format!(
                    "{{\"label\":\"{}\",\"m\":{},\"p_bar\":{},\"h_kj\":{}}}",
                    escape_json(&b.label),
                    json_f64(b.m, 4),
                    json_f64(b.p / 1e5, 4),
                    json_f64(b.h / 1e3, 3),
                ));
            }
            conns.push(']');
            let circuit_svg = escape_json(&nw.to_circuit_svg());
            let ph_svg = escape_json(&nw.to_ph_svg());
            let ts_svg = escape_json(&nw.to_ts_svg());
            store_output(format!(
                "{{\"ok\":true,\"status\":\"{status}\",\"connections\":{conns},\"circuit_svg\":\"{circuit_svg}\",\"ph_svg\":\"{ph_svg}\",\"ts_svg\":\"{ts_svg}\"}}"
            ))
        }
        Err(e) => store_output(format!(
            "{{\"ok\":false,\"error\":\"{}\"}}",
            escape_json(&e.to_string())
        )),
    }
}

/// Evaluate one of the 3 ejector models (`0=HEM`, `1=Elbel0D`, `2=KeenanHuang1D`)
/// in WASM and return JSON with `p_out_bar`, `h_out_kj`, and `second_law_ok`.
#[no_mangle]
pub extern "C" fn wasm_run_ejector(
    model_id: u32,
    p_m_bar: f64,
    p_s_bar: f64,
    w: f64,
    eta: f64,
) -> usize {
    let backend = MockFluidBackend::new();
    let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c_m = Connection::new(ConnectionBase::new(
        ConnId(0),
        "motive",
        (CompId(0), "out1".into()),
        (CompId(2), "in1".into()),
    ));
    c_m.set_m(1.0);
    c_m.set_p(p_m_bar * 1e5);
    c_m.set_h(2_800_000.0);
    c_m.base_mut().fluid = fl.clone();

    let mut c_s = Connection::new(ConnectionBase::new(
        ConnId(1),
        "suction",
        (CompId(1), "out1".into()),
        (CompId(2), "in2".into()),
    ));
    c_s.set_m(w);
    c_s.set_p(p_s_bar * 1e5);
    c_s.set_h(2_600_000.0);
    c_s.base_mut().fluid = fl.clone();

    let mut c_o = Connection::new(ConnectionBase::new(
        ConnId(2),
        "discharge",
        (CompId(2), "out1".into()),
        (CompId(3), "in1".into()),
    ));
    c_o.set_m(1.0 + w);
    c_o.set_p(0.5 * (p_m_bar + p_s_bar) * 1e5);
    c_o.set_h((2_800_000.0 + w * 2_600_000.0) / (1.0 + w));
    c_o.base_mut().fluid = fl;

    let conns = [c_m, c_s, c_o];
    let mut ej = match model_id {
        1 => Ejector::elbel(CompId(2), "ej", eta),
        2 => Ejector::keenan_huang(CompId(2), "ej", eta, eta, eta, 1.33),
        _ => Ejector::hem(CompId(2), "ej", eta, eta, eta),
    };
    ej.base.inl = vec![ConnId(0), ConnId(1)];
    ej.base.outl = vec![ConnId(2)];

    let json = match ej.operating_point(&conns, &backend) {
        Ok(pt) => format!(
            "{{\"ok\":true,\"model\":\"{}\",\"p_out_bar\":{:.4},\"h_out_kj\":{:.2},\"second_law_ok\":{}}}",
            ej.model.id(),
            pt.p_out / 1e5,
            pt.h_out / 1e3,
            pt.second_law_ok
        ),
        Err(e) => format!("{{\"ok\":false,\"error\":\"{}\"}}", escape_json(&e.to_string())),
    };
    store_output(json)
}
