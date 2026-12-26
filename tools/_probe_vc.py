"""Smoke test: build a vapour-compression refrigeration cycle in TESPy 0.11.4
and confirm it solves in both design and offdesign. This validates the fixture
generator design before any Rust code is written.

Uses Phase-1 components only: CycleCloser, Compressor, Valve,
SimpleHeatExchanger (condenser + evaporator).
"""
import json

from tespy.networks import Network
from tespy.components import (
    CycleCloser, Compressor, Valve, SimpleHeatExchanger,
)
from tespy.connections import Connection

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

# closed refrigerant loop: comp -> condenser -> valve -> evaporator -> comp
c1 = Connection(comp, "out1", cond, "in1", label="c1")
c2 = Connection(cond, "out1", valve, "in1", label="c2")
c3 = Connection(valve, "out1", evap, "in1", label="c3")
c4 = Connection(evap, "out1", cycle, "in1", label="c4")
cc = Connection(cycle, "out1", comp, "in1", label="cc")

nw.add_conns(c1, c2, c3, c4, cc)

# compressor: isentropic efficiency, discharge pressure, suction temperature
c4.set_attr(fluid={"R134a": 1}, m=0.05, T=10)
c1.set_attr(p=12)
comp.set_attr(eta_s=0.8)

# condenser: pressure ratio; heat rejection is a variable (determined by the
# cycle energy balance)
cond.set_attr(pr=0.98, Q={"is_var": True})
# evaporator: pressure ratio + specified heat input (the refrigeration load)
evap.set_attr(pr=0.97, Q=5.0)  # Q in kW (heat added to refrigerant)

# valve: pressure ratio
valve.set_attr(pr=0.3)

try:
    nw.solve("design")
except Exception as e:
    print("SOLVE ERROR:", e)
    nw.print_structural_analysis()
    raise
print("design status:", nw.status)
assert nw.status == 0, "design did not converge"

design_state = nw.save(as_dict=True)

# offdesign: change the refrigeration load; use Q as the offdesign variable
c4.set_attr(m=0.06)
evap.set_attr(Q=6.0)

nw.solve("offdesign", design_path=design_state)
print("offdesign status:", nw.status)

out = {"design_status": int(nw.status), "connections": {}, "components": {}}
for c in [c1, c2, c3, c4, cc]:
    out["connections"][c.label] = {
        "m": c.m.val, "p": c.p.val, "h": c.h.val,
        "T": c.T.val, "v": c.v.val, "x": c.x.val,
        "fluid": dict(c.fluid.val),
    }
for comp_obj in [comp, cond, valve, evap]:
    cparams = {}
    for k, dc in comp_obj.parameters.items():
        attr = getattr(comp_obj, k)
        if hasattr(attr, "val"):
            cparams[k] = attr.val
        else:
            cparams[k] = str(type(attr).__name__)
    out["components"][comp_obj.label] = cparams

print(json.dumps(out, indent=2, default=float))
