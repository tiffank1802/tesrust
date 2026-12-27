# Tutoriel 1 : Pompe à chaleur / Cycle frigorifique R134a

Ce tutoriel reproduit pas-à-pas le **tutoriel pompe à chaleur de TESPy** : construire une boucle fermée de réfrigération au **R134a**, comprendre les degrés de liberté, résoudre le point de design, calculer le **COP** et exporter les diagrammes.

> 💡 **Compilation interactive** : les blocs marqués `editable` disposent d'un éditeur intégré (Rust Playground) ; tu peux aussi tester localement avec `cargo run --example parity_report --features coolprop` ou sur [Compiler Explorer (godbolt.org)](https://godbolt.org/).

---

## 1. Topologie du circuit

Le cycle comporte **5 composants** reliés en boucle fermée :
1. **`Compressor`** : comprime la vapeur basse pression (`cc`) vers haute pression (`c1`, 12 bar) avec un rendement isentropique $\eta_s = 0.80$.
2. **`SimpleHeatExchanger` (condenser)** : rejette la chaleur vers la source chaude (perte de charge `pr = 0.98`).
3. **`Valve`** : détente isenthalpique ($h_3 = h_2$) avec `pr = 0.30`.
4. **`SimpleHeatExchanger` (evaporator)** : absorbe la puissance frigorifique $Q_{\text{evap}}$ (`pr = 0.97`).
5. **`CycleCloser`** : referme la boucle ($p_{\text{out}} = p_{\text{in}}$, $h_{\text{out}} = h_{\text{in}}$) sans sur-contraindre le débit massique.

```mermaid
flowchart LR
    compressor["compressor (Compressor)"] -->|"c1 · 12.0 bar"| condenser["condenser (SimpleHX)"]
    condenser -->|"c2 · 11.76 bar"| valve["valve (Valve)"]
    valve -->|"c3 · 3.53 bar"| evaporator["evaporator (SimpleHX)"]
    evaporator -->|"c4 · 3.42 bar · 10°C"| cycle["cycle (CycleCloser)"]
    cycle -->|"cc"| compressor
```

---

## 2. Degrés de liberté (pourquoi le système est bien posé ?)

Sur 5 connexions, chaque connexion a 3 inconnues principales $(m, p, h)$ :
- **Débit massique** : 4 égalités de débit (`comp`, `cond`, `valve`, `evap`) + 1 spécification `c4.m = 0.05 kg/s` → tous les débits sont déterminés.
- **Pressions** : `c1.p = 12 bar` + 3 rapports de pression (`cond.pr`, `valve.pr`, `evap.pr`) + 1 égalité (`CycleCloser`) → toutes les pressions sont déterminées dès le `presolve`.
- **Enthalpies & puissances** : `c4.T = 10 °C` ancre `c4.h` (et `cc.h`), `comp.eta_s = 0.80` détermine `c1.h` et `P_comp`, `evap.Q = 5 W` détermine `c3.h` (et `c2.h` via la vanne isenthalpique), et le bilan du condenseur détermine `Q_cond`.

---

## 3. Code complet (exécutable)

```rust,editable
use tesrust::components::{
    CompId, Compressor, CycleCloser, SimpleHeatExchanger, Valve,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};

fn main() {
    let mut nw = Network::new(); // ou Network::with_backend(Box::new(CoolPropBackend::new()))
    let cyc   = nw.add_component(CycleCloser::new(CompId(0), "cycle"));
    let comp  = nw.add_component(Compressor::new(CompId(1), "compressor"));
    let cond  = nw.add_component(SimpleHeatExchanger::new(CompId(2), "condenser"));
    let valve = nw.add_component(Valve::new(CompId(3), "valve"));
    let evap  = nw.add_component(SimpleHeatExchanger::new(CompId(4), "evaporator"));

    let fluid = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(0), "c1", (comp, "out1".into()), (cond, "in1".into())));
    c1.set_p(1_200_000.0);
    c1.base_mut().fluid = fluid.clone();

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(1), "c2", (cond, "out1".into()), (valve, "in1".into())));
    c2.base_mut().fluid = fluid.clone();

    let mut c3 = Connection::new(ConnectionBase::new(ConnId(2), "c3", (valve, "out1".into()), (evap, "in1".into())));
    c3.base_mut().fluid = fluid.clone();

    let mut c4 = Connection::new(ConnectionBase::new(ConnId(3), "c4", (evap, "out1".into()), (cyc, "in1".into())));
    c4.set_m(0.05);
    c4.set_t(283.15);
    c4.base_mut().fluid = fluid.clone();

    let mut cc = Connection::new(ConnectionBase::new(ConnId(4), "cc", (cyc, "out1".into()), (comp, "in1".into())));
    cc.base_mut().fluid = fluid;

    for c in [c1, c2, c3, c4, cc] {
        nw.add_connection(c);
    }

    nw.components[1].as_any_mut().downcast_mut::<Compressor>().unwrap().set_eta_s(0.80);
    nw.components[2].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(0.98);
    nw.components[3].as_any_mut().downcast_mut::<Valve>().unwrap().set_pr(0.30);
    let e = nw.components[4].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap();
    e.set_pr(0.97);
    e.set_q(5.0);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);

    let h1 = nw.connection(ConnId(0)).base().h;
    let h2 = nw.connection(ConnId(1)).base().h;
    let h4 = nw.connection(ConnId(3)).base().h;
    let p_comp = 0.05 * (h1 - h4);
    let q_cond = 0.05 * (h1 - h2);
    println!("P_comp = {p_comp:.2} W | Q_cond = {q_cond:.2} W | COP_chauffage = {:.2}", q_cond / p_comp);
}
```

---

## 4. Validation numérique (CoolProp v8.1.0 vs TESPy v0.11.4)

| Grandeur | `tesrust` | TESPy `v0.11.4` | Erreur relative |
|---|---:|---:|---:|
| `c1.h` | `439 893.562665` J/kg | `439 893.562665` J/kg | `1.12e-13` |
| `c2.p` | `1 176 000.0` Pa | `1 176 000.0` Pa | `0.00e+00` |
| `c2.h` | `406 164.101947` J/kg | `406 164.101947` J/kg | `1.01e-13` |
| `c4.h` | `406 264.101947` J/kg | `406 264.101947` J/kg | `1.01e-13` |
