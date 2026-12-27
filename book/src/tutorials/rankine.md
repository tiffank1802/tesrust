# Tutoriel 2 : Cycle de Clausius-Rankine (centrale vapeur)

Ce tutoriel reproduit le **tutoriel Clausius-Rankine de TESPy** en **boucle fermée complète** : pompe alimentaire (`1 → 50 bar`), générateur de vapeur (jusqu'à `500 °C`), turbine vapeur (`50 → 1 bar`, \\(\eta_s = 0.85\\)), condenseur (condensat à `40 °C`) et `CycleCloser`.

> Exemple exécutable complet : `cargo run --example book_examples --features coolprop`.

---

## 1. Topologie P&ID générée par `tesrust`

![Circuit P&ID Clausius-Rankine](../assets/rankine_circuit.svg)

Le rendement thermique net du cycle vaut :

$$\eta_{\text{th}} = \frac{|P_{\text{turb}}| - P_{\text{pump}}}{Q_{\text{in}}}$$

---

## 2. Code Rust complet avec assertions

```rust,noplayground
use tesrust::components::{
    CompId, CompVar, CycleCloser, Pump, SimpleHeatExchanger, Turbine,
};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::CoolPropBackend;
use tesrust::solver::{Network, Status};

fn main() {
    let mut nw = Network::with_backend(Box::new(CoolPropBackend::new()));
    let pu  = nw.add_component(Pump::new(CompId(0), "pump"));
    let sg  = nw.add_component(SimpleHeatExchanger::new(CompId(1), "steam_gen"));
    let tb  = nw.add_component(Turbine::new(CompId(2), "turbine"));
    let cd  = nw.add_component(SimpleHeatExchanger::new(CompId(3), "condenser"));
    let cyc = nw.add_component(CycleCloser::new(CompId(4), "cycle"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c1 = Connection::new(ConnectionBase::new(ConnId(0), "c1", (pu, "out1".into()), (sg, "in1".into())));
    c1.set_p(5_000_000.0); // 50 bar
    c1.base_mut().fluid = water.clone();

    let mut c2 = Connection::new(ConnectionBase::new(ConnId(1), "c2", (sg, "out1".into()), (tb, "in1".into())));
    c2.set_t(773.15);      // 500 °C vapeur vive
    c2.base_mut().fluid = water.clone();

    let mut c3 = Connection::new(ConnectionBase::new(ConnId(2), "c3", (tb, "out1".into()), (cd, "in1".into())));
    c3.set_p(100_000.0);   // 1 bar échappement
    c3.base_mut().fluid = water.clone();

    let mut c4 = Connection::new(ConnectionBase::new(ConnId(3), "c4", (cd, "out1".into()), (cyc, "in1".into())));
    c4.set_m(2.0);         // 2.0 kg/s
    c4.set_t(313.15);      // 40 °C condensat
    c4.base_mut().fluid = water.clone();

    let mut cc = Connection::new(ConnectionBase::new(ConnId(4), "cc", (cyc, "out1".into()), (pu, "in1".into())));
    cc.base_mut().fluid = water;

    for c in [c1, c2, c3, c4, cc] {
        nw.add_connection(c);
    }

    nw.components[0].as_any_mut().downcast_mut::<Pump>().unwrap().set_eta_s(0.80);
    nw.components[1].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);
    nw.components[2].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);
    nw.components[3].as_any_mut().downcast_mut::<SimpleHeatExchanger>().unwrap().set_pr(1.0);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);

    let p_pump = nw.components[0].comp_var_value(CompVar::Power);
    let q_in   = nw.components[1].comp_var_value(CompVar::Heat);
    let p_turb = nw.components[2].comp_var_value(CompVar::Power);
    let q_cond = nw.components[3].comp_var_value(CompVar::Heat);

    // Bilan premier principe sur le cycle fermé : somme des flux == 0
    assert!((p_pump + q_in + p_turb + q_cond).abs() < 1e-4);
    let eta_th = (p_turb.abs() - p_pump) / q_in;
    assert!((eta_th - 0.2331).abs() < 1e-3);
}
```

---

## 3. Sortie réelle mesurée (`CoolProp v8.1.0`)

```text
=== [EX3] Cycle de Clausius-Rankine (eau 1 <-> 50 bar, 500 C) ===
status = Success
  c1  | m=2.00 kg/s | p=50.00 bar | h=  173.78 kJ/kg | T= 40.44 C
  c2  | m=2.00 kg/s | p=50.00 bar | h= 3434.66 kJ/kg | T=500.00 C
  c3  | m=2.00 kg/s | p= 1.00 bar | h= 2668.26 kJ/kg | T= 99.61 C
  c4  | m=2.00 kg/s | p= 1.00 bar | h=  167.62 kJ/kg | T= 40.00 C
  cc  | m=2.00 kg/s | p= 1.00 bar | h=  167.62 kJ/kg | T= 40.00 C
P_pump = 12.3 kW | Q_in = 6521.7 kW | P_turb = -1532.8 kW | Q_cond = -5001.3 kW | eta_th = 23.31 %
```

Vérification du 1er principe : `12.3 + 6521.7 - 1532.8 - 5001.3 = -0.1 kW` (arrondi d'affichage ; exact à `10⁻¹⁰` en double précision).

---

## 4. Diagramme \\(T\text{–}s\\) généré par `tesrust`

![Diagramme T-s Clausius-Rankine](../assets/rankine_ts.svg)
