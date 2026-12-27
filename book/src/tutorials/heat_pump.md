# Tutoriel 1 : Pompe à chaleur / Cycle frigorifique R134a

Ce tutoriel reproduit pas-à-pas le **tutoriel pompe à chaleur de TESPy** : construire une boucle fermée au **R134a**, vérifier les degrés de liberté, résoudre le point de design, contrôler les résultats comme dans un test unitaire et générer les figures SVG (`P&ID`, `log(p)–h` et `T–s`).

> Exemple exécutable complet : `cargo run --example book_examples --features coolprop` (voir `examples/book_examples.rs`).

---

## 1. Topologie P&ID générée par `tesrust`

![Circuit P&ID du cycle frigorifique R134a](../assets/vc_circuit.svg)

Le cycle comporte **5 composants** reliés en boucle fermée :
1. **`Compressor`** : comprime la vapeur basse pression (`cc`) vers `12 bar` (`c1`) avec \\(\eta_s = 0.80\\).
2. **`SimpleHeatExchanger` (condenser)** : rejette la chaleur vers la source chaude (`pr = 0.98`).
3. **`Valve`** : détente isenthalpique (\\(h_3 = h_2\\)) avec `pr = 0.30`.
4. **`SimpleHeatExchanger` (evaporator)** : absorbe \\(Q_{\text{evap}} = 5.0\text{ W}\\) (`pr = 0.97`).
5. **`CycleCloser`** : referme la boucle (\\(p_{\text{out}} = p_{\text{in}}\\), \\(h_{\text{out}} = h_{\text{in}}\\)).

---

## 2. Code Rust complet avec assertions

```rust,noplayground
use tesrust::components::{
    CompId, CompVar, Compressor, CycleCloser, SimpleHeatExchanger, Valve,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::CoolPropBackend;
use tesrust::solver::{Network, Status};

fn main() {
    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let comp  = nw.add_component(Compressor::new(CompId(0), "compressor"));
    let cond  = nw.add_component(SimpleHeatExchanger::new(CompId(1), "condenser"));
    let valve = nw.add_component(Valve::new(CompId(2), "valve"));
    let evap  = nw.add_component(SimpleHeatExchanger::new(CompId(3), "evaporator"));
    let cyc   = nw.add_component(CycleCloser::new(CompId(4), "cycle"));

    let r134a = FluidComposition::from_map(&[("R134a".into(), 1.0)]);

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(0), "c1", (comp, "out1".into()), (cond, "in1".into())));
    c1.set_p(1_200_000.0);
    c1.base_mut().fluid = r134a.clone();

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(1), "c2", (cond, "out1".into()), (valve, "in1".into())));
    c2.base_mut().fluid = r134a.clone();

    let mut c3 = Connection::new(ConnectionBase::new(ConnId(2), "c3", (valve, "out1".into()), (evap, "in1".into())));
    c3.base_mut().fluid = r134a.clone();

    let mut c4 = Connection::new(ConnectionBase::new(ConnId(3), "c4", (evap, "out1".into()), (cyc, "in1".into())));
    c4.set_m(0.05);
    c4.set_t(283.15); // 10 °C
    c4.base_mut().fluid = r134a.clone();

    let mut cc = Connection::new(ConnectionBase::new(ConnId(4), "cc", (cyc, "out1".into()), (comp, "in1".into())));
    cc.base_mut().fluid = r134a;

    for c in [c1, c2, c3, c4, cc] {
        nw.add_connection(c);
    }

    nw.components[0].as_any_mut().downcast_mut::<Compressor>().unwrap().set_eta_s(0.80);
    nw.components[1].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(0.98);
    nw.components[2].as_any_mut().downcast_mut::<Valve>().unwrap().set_pr(0.30);
    let e = nw.components[3].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap();
    e.set_pr(0.97);
    e.set_q(5.0);

    let status = nw.solve("design").unwrap();
    assert_eq!(status, Status::Success);

    let p_comp = nw.components[0].comp_var_value(CompVar::Power);
    let q_cond = nw.components[1].comp_var_value(CompVar::Heat);
    // Conservation globale de l'énergie : P_comp + Q_evap + Q_cond == 0
    assert!((p_comp + 5.0 + q_cond).abs() < 1e-6);

    nw.export_circuit_svg("vc_circuit.svg").unwrap();
    nw.export_ph_svg("vc_ph.svg").unwrap();
    nw.export_ts_svg("vc_ts.svg").unwrap();
}
```

---

## 3. Sortie réelle mesurée (`CoolProp v8.1.0`)

```text
=== [EX2] Cycle frigorifique R134a (boucle fermée) ===
status = Success
  c1  | m=0.050 kg/s | p=12.000 bar | h=439.894 kJ/kg | T= 61.90 C
  c2  | m=0.050 kg/s | p=11.760 bar | h=406.164 kJ/kg | T= 45.53 C
  c3  | m=0.050 kg/s | p= 3.528 bar | h=406.164 kJ/kg | T= 10.19 C
  c4  | m=0.050 kg/s | p= 3.422 bar | h=406.264 kJ/kg | T= 10.00 C
  cc  | m=0.050 kg/s | p= 3.422 bar | h=406.264 kJ/kg | T= 10.00 C
P_comp = 1681.47 W | Q_cond = -1686.47 W | COP_chaud = 1.003
```

### Contrôle de parité contre TESPy `v0.11.4` (`vc_design.json`)

| Grandeur | `tesrust` (CoolProp 8.1.0) | TESPy `v0.11.4` | Erreur relative |
|---|---:|---:|---:|
| `c1.h` | `439 893.562665` J/kg | `439 893.562665` J/kg | `1.12e-13` |
| `c2.p` | `1 176 000.0` Pa | `1 176 000.0` Pa | `0.00e+00` |
| `c2.h` | `406 164.101947` J/kg | `406 164.101947` J/kg | `1.01e-13` |
| `c4.h` | `406 264.101947` J/kg | `406 264.101947` J/kg | `1.01e-13` |

---

## 4. Courbes thermodynamiques générées par `tesrust`

### Diagramme \\(\log(p)\text{–}h\\)
![Diagramme log(p)-h R134a](../assets/vc_ph.svg)

### Diagramme \\(T\text{–}s\\)
![Diagramme T-s R134a](../assets/vc_ts.svg)
