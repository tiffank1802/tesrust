#!/usr/bin/env python3
"""Golden fixture generator for the tesrust project.

Runs against the pinned reference implementation (TESPy v0.11.4, installed in
the sandbox) and dumps, for each reference case, the model definition, the
solver status and all connection / component results to a versioned JSON file
under ``tools/fixtures/``.

These JSON fixtures are the single source of truth that the Rust test suite
consumes to verify numerical parity (see ARCHITECTURE.md §11 and DIRECTIVES.md
§5.1).

Output schema: see ``tools/fixture_schema.json``.

Usage:
    python3 tools/gen_reference.py            # generate all fixtures
    python3 tools/gen_reference.py --list     # list the generated fixtures
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

from tespy.networks import Network
from tespy.components import (
    Source, Sink, CycleCloser, Compressor, Turbine, Valve, Pipe,
    SimpleHeatExchanger, Pump,
)
from tespy.connections import Connection, Ref

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE_DIR = os.path.join(HERE, "fixtures")

# Version stamp: the fixtures are tied to the pinned TESPy reference.
REFERENCE_VERSION = "tespy-0.11.4"


# ---------------------------------------------------------------------------
# Dump helpers
# ---------------------------------------------------------------------------

def _num(x):
    """Convert a numpy/python scalar to a JSON-safe float (NaN -> null)."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def dump_connection(c) -> dict:
    """Dump all relevant connection properties (SI + display values)."""
    data = {
        "label": c.label,
        "m": _num(c.m.val_SI),
        "p": _num(c.p.val_SI),
        "h": _num(c.h.val_SI),
        "T": _num(c.T.val_SI),
        "v": _num(c.v.val_SI),
        "x": _num(c.x.val_SI),
        "vol": _num(c.vol.val_SI),
        "s": _num(c.s.val_SI),
        "fluid": {k: _num(v) for k, v in c.fluid.val.items()},
        "mixing_rule": c.mixing_rule,
    }
    # specifications actually imposed on this connection
    specs = {}
    for key in ("m", "p", "h", "T", "v", "x", "td_dew", "td_bubble"):
        if key in c.property_data:
            attr = c.get_attr(key)
            if getattr(attr, "is_set", False):
                specs[key] = {
                    "val": _num(getattr(attr, "val", None)),
                    "val_SI": _num(getattr(attr, "val_SI", None)),
                }
    data["specifications"] = specs
    return data


def dump_component(comp) -> dict:
    """Dump all component parameters (dc_cp scalars + characteristic markers)."""
    params = {}
    for key, dc in comp.parameters.items():
        attr = comp.get_attr(key)
        entry = {"container": type(dc).__name__}
        if hasattr(attr, "val_SI"):
            entry["val_SI"] = _num(attr.val_SI)
        if hasattr(attr, "val"):
            entry["val"] = _num(attr.val)
        if hasattr(attr, "is_set"):
            entry["is_set"] = bool(attr.is_set)
        if hasattr(attr, "is_var"):
            entry["is_var"] = bool(attr.is_var)
        if hasattr(attr, "design") and not (
            isinstance(attr.design, float) and math.isnan(attr.design)
        ):
            entry["design"] = _num(attr.design)
        if hasattr(attr, "unit"):
            entry["unit"] = attr.unit
        params[key] = entry
    return {"label": comp.label, "type": type(comp).__name__, "parameters": params}


def dump_network(nw, conns, comps) -> dict:
    return {
        "connections": {c.label: dump_connection(c) for c in conns},
        "components": {c.label: dump_component(c) for c in comps},
    }


# ---------------------------------------------------------------------------
# Case: minimal Source -> Pump -> Sink
# ---------------------------------------------------------------------------

def case_source_pump_sink() -> dict:
    """A minimal single-component model exercising the Pump equations."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        temperature="degC", pressure="bar", pressure_difference="bar",
        enthalpy="kJ/kg", mass_flow="kg/s",
    )
    so = Source("source")
    si = Sink("sink")
    pu = Pump("pump")
    inc = Connection(so, "out1", pu, "in1", label="inc")
    outg = Connection(pu, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"water": 1}, p=1, T=20, m=1.0)
    outg.set_attr(p=5)
    pu.set_attr(eta_s=0.8)
    nw.solve("design")
    return {
        "name": "source_pump_sink",
        "description": "Minimal Source -> Pump -> Sink, single-component vertical slice.",
        "status": int(nw.status),
        "network": dump_network(nw, [inc, outg], [pu]),
    }


# ---------------------------------------------------------------------------
# Case: full vapour-compression refrigeration cycle (design + offdesign)
# ---------------------------------------------------------------------------

def _build_vc_cycle():
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        temperature="degC", pressure="bar", pressure_difference="bar",
        enthalpy="kJ/kg", mass_flow="kg/s",
    )
    cycle = CycleCloser("cycle")
    comp = Compressor("compressor")
    cond = SimpleHeatExchanger("condenser")
    valve = Valve("valve")
    evap = SimpleHeatExchanger("evaporator")

    c1 = Connection(comp, "out1", cond, "in1", label="c1")
    c2 = Connection(cond, "out1", valve, "in1", label="c2")
    c3 = Connection(valve, "out1", evap, "in1", label="c3")
    c4 = Connection(evap, "out1", cycle, "in1", label="c4")
    cc = Connection(cycle, "out1", comp, "in1", label="cc")
    nw.add_conns(c1, c2, c3, c4, cc)

    c4.set_attr(fluid={"R134a": 1}, m=0.05, T=10)
    c1.set_attr(p=12)
    comp.set_attr(eta_s=0.8)
    cond.set_attr(pr=0.98, Q={"is_var": True})
    evap.set_attr(pr=0.97, Q=5.0)
    valve.set_attr(pr=0.3)
    return nw, cycle, comp, cond, valve, evap, [c1, c2, c3, c4, cc]


def case_vc_design() -> dict:
    nw, cycle, comp, cond, valve, evap, conns = _build_vc_cycle()
    nw.solve("design")
    design_state = nw.save(as_dict=True)
    return {
        "name": "vc_design",
        "description": "Vapour-compression refrigeration cycle, design point.",
        "status": int(nw.status),
        "network": dump_network(nw, conns, [cycle, comp, cond, valve, evap]),
        "design_state": design_state,
    }


def case_vc_offdesign() -> dict:
    nw, cycle, comp, cond, valve, evap, conns = _build_vc_cycle()
    nw.solve("design")
    design_state = nw.save(as_dict=True)
    # offdesign: change the refrigeration load
    c4 = conns[3]
    c4.set_attr(m=0.06)
    evap.set_attr(Q=6.0)
    nw.solve("offdesign", design_path=design_state)
    return {
        "name": "vc_offdesign",
        "description": "Vapour-compression refrigeration cycle, offdesign point.",
        "status": int(nw.status),
        "network": dump_network(nw, conns, [cycle, comp, cond, valve, evap]),
    }


# ---------------------------------------------------------------------------
# Case: per-component equation evaluation unit fixtures
# ---------------------------------------------------------------------------
# For each Phase-1 component, set known connection SI values and evaluate every
# equation function (mandatory constraints + set parameters), recording the
# residual. This lets the Rust side verify each equation in isolation from the
# solver (DIRECTIVES.md §5.1).

def _set_conn_state(c, m, p, h, fluid):
    c.m.val_SI = m
    c.p.val_SI = p
    c.h.val_SI = h
    c.fluid.val = dict(fluid)


def _eval_equations(comp) -> dict:
    """Evaluate every equation function of a component at the current state."""
    equations = {}
    # mandatory constraints
    for name, dc in comp.get_mandatory_constraints().items():
        if dc.func is not None:
            try:
                equations[name] = _num(dc.func())
            except Exception as exc:  # noqa: BLE001
                equations[name] = {"error": str(exc)}
    # parameters with a func (set parameters / variables)
    for key, dc in comp.parameters.items():
        if getattr(dc, "func", None) is not None:
            try:
                equations[key] = _num(dc.func())
            except Exception as exc:  # noqa: BLE001
                equations[key] = {"error": str(exc)}
    return equations


def _equation_fixture(name, description, nw, comp, conns, perturb=None) -> dict:
    """Build a single equation-unit fixture.

    The network must already be solved so that the connection fluid wrappers
    (CoolProp) are initialised. ``perturb`` is an optional ``(conn, dh)`` tuple
    that bumps a connection's enthalpy to produce non-zero residuals, exercising
    the equation computation rather than only the satisfied (zero) state.
    """
    if perturb is not None:
        conn, dh = perturb
        conn.h.val_SI = conn.h.val_SI + dh
    return {
        "name": name,
        "description": description,
        "type": "equation_unit",
        "component": {"label": comp.label, "type": type(comp).__name__},
        "connections": [
            {"label": c.label, "m": _num(c.m.val_SI), "p": _num(c.p.val_SI),
             "h": _num(c.h.val_SI), "fluid": dict(c.fluid.val)}
            for c in conns
        ],
        "equations": _eval_equations(comp),
    }


def case_equation_units() -> list[dict]:
    """Build per-component equation evaluation fixtures for Phase-1 components.

    Each component is solved in a minimal determined network (which sets up the
    fluid property backend), then every equation function is evaluated at the
    solved state with a small enthalpy perturbation on the outlet to produce
    non-zero residuals for the Rust side to match.
    """
    fixtures = []

    # --- Pump: energy balance + eta_s + P ---
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", enthalpy="kJ/kg",
        mass_flow="kg/s", temperature="degC",
    )
    so, si = Source("src"), Sink("snk")
    pu = Pump("pump")
    inc = Connection(so, "out1", pu, "in1", label="inc")
    outg = Connection(pu, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"water": 1}, p=1, T=20, m=1.0)
    outg.set_attr(p=5)
    pu.set_attr(eta_s=0.8)
    nw.solve("design")
    fixtures.append(_equation_fixture(
        "equation_pump",
        "Pump: energy balance, eta_s, P evaluated at a perturbed state.",
        nw, pu, [inc, outg], perturb=(outg, 1e3),
    ))

    # --- Compressor: energy balance + eta_s ---
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", enthalpy="kJ/kg",
        mass_flow="kg/s", temperature="degC",
    )
    so, si = Source("src"), Sink("snk")
    cp = Compressor("compressor")
    inc = Connection(so, "out1", cp, "in1", label="inc")
    outg = Connection(cp, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"air": 1}, p=1, T=25, m=1.0)
    outg.set_attr(p=4)
    cp.set_attr(eta_s=0.8)
    nw.solve("design")
    fixtures.append(_equation_fixture(
        "equation_compressor",
        "Compressor: energy balance and eta_s at a perturbed state.",
        nw, cp, [inc, outg], perturb=(outg, 1e3),
    ))

    # --- Turbine: energy balance + eta_s ---
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", enthalpy="kJ/kg",
        mass_flow="kg/s", temperature="degC",
    )
    so, si = Source("src"), Sink("snk")
    tu = Turbine("turbine")
    inc = Connection(so, "out1", tu, "in1", label="inc")
    outg = Connection(tu, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"water": 1}, p=10, T=500, m=1.0)
    outg.set_attr(p=1)
    tu.set_attr(eta_s=0.85)
    nw.solve("design")
    fixtures.append(_equation_fixture(
        "equation_turbine",
        "Turbine: energy balance and eta_s at a perturbed state.",
        nw, tu, [inc, outg], perturb=(outg, 1e3),
    ))

    # --- Valve: enthalpy equality + pr ---
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", enthalpy="kJ/kg",
        mass_flow="kg/s", temperature="degC",
    )
    so, si = Source("src"), Sink("snk")
    va = Valve("valve")
    inc = Connection(so, "out1", va, "in1", label="inc")
    outg = Connection(va, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"R134a": 1}, p=10, T=50, m=1.0)
    outg.set_attr(p=3)
    nw.solve("design")
    fixtures.append(_equation_fixture(
        "equation_valve",
        "Valve: enthalpy equality and pressure-ratio structure at a perturbed state.",
        nw, va, [inc, outg], perturb=(outg, 1e3),
    ))

    # --- Pipe: energy balance + zeta_d4 + darcy ---
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", enthalpy="kJ/kg",
        mass_flow="kg/s", temperature="degC",
    )
    so, si = Source("src"), Sink("snk")
    pi = Pipe("pipe")
    inc = Connection(so, "out1", pi, "in1", label="inc")
    outg = Connection(pi, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"water": 1}, p=3, T=20, m=1.0)
    pi.set_attr(D=0.05, L=10, ks=1e-4, Q=-1000.0)
    nw.solve("design")
    fixtures.append(_equation_fixture(
        "equation_pipe",
        "Pipe: energy balance, zeta_d4 and darcy pressure drop at a perturbed state.",
        nw, pi, [inc, outg], perturb=(outg, 1e3),
    ))

    # --- SimpleHeatExchanger: energy balance + UA + darcy ---
    nw = Network(iterinfo=False)
    nw.units.set_defaults(
        pressure="bar", pressure_difference="bar", enthalpy="kJ/kg",
        mass_flow="kg/s", temperature="degC",
    )
    so, si = Source("src"), Sink("snk")
    hx = SimpleHeatExchanger("hx")
    inc = Connection(so, "out1", hx, "in1", label="inc")
    outg = Connection(hx, "out1", si, "in1", label="outg")
    nw.add_conns(inc, outg)
    inc.set_attr(fluid={"water": 1}, p=3, T=20, m=1.0)
    hx.set_attr(D=0.05, L=5, ks=1e-4, Tamb=293.15, Q=-1000.0)
    nw.solve("design")
    fixtures.append(_equation_fixture(
        "equation_simple_heat_exchanger",
        "SimpleHeatExchanger: energy balance, UA and darcy at a perturbed state.",
        nw, hx, [inc, outg], perturb=(outg, 1e3),
    ))

    # --- CycleCloser: pressure/enthalpy equality structure ---
    nw, cycle, comp, cond, valve, evap, conns = _build_vc_cycle()
    nw.solve("design")
    # The CycleCloser links c4 (evaporator out) to the compressor inlet.
    cc_in = next(c for c in conns if c.label == "c4")
    cc_out = next(c for c in conns if c.label == "cc")
    fixtures.append(_equation_fixture(
        "equation_cycle_closer",
        "CycleCloser: pressure and enthalpy equality structure at a perturbed state.",
        nw, cycle, [cc_in, cc_out], perturb=(cc_out, 1e3),
    ))

    return fixtures


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def build_all_fixtures() -> list[dict]:
    fixtures = [case_source_pump_sink(), case_vc_design(), case_vc_offdesign()]
    fixtures.extend(case_equation_units())
    return fixtures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="list fixtures only")
    args = parser.parse_args()

    os.makedirs(FIXTURE_DIR, exist_ok=True)
    fixtures = build_all_fixtures()

    for fx in fixtures:
        path = os.path.join(FIXTURE_DIR, fx["name"] + ".json")
        payload = {
            "reference": REFERENCE_VERSION,
            "generator": "tools/gen_reference.py",
            **fx,
        }
        with open(path, "w") as fh:
            json.dump(payload, fh, indent=2, default=_num)
        status = fx.get("status")
        print(f"[{status}] {fx['name']} -> {os.path.relpath(path)}")

    if args.list:
        return
    # sanity: report non-converged cases
    bad = [fx["name"] for fx in fixtures
           if fx.get("type") != "equation_unit" and fx.get("status") != 0]
    if bad:
        print(f"\nWARNING: non-converged solve cases: {bad}", file=sys.stderr)


if __name__ == "__main__":
    main()
