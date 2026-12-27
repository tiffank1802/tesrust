# Tutoriel 3 : Éjecteurs (`HEM 1D`, `Elbel 0D`, `Keenan/Huang 1D`)

Ce tutoriel compare les **3 modèles d'éjecteur** intégrés dans `tesrust` sur un même point de fonctionnement en **vapeur d'eau (R718)** : flux moteur à `5 bar / 200 °C`, flux aspiré à `1 bar / 120 °C`, taux d'entraînement \\(w = m_s / m_m = 0.40\\).

> Exemple exécutable complet : `cargo run --example book_examples --features coolprop`.

---

## 1. Code Rust complet avec assertions de test

```rust,noplayground
use tesrust::components::{CompId, Ejector};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::{CoolPropBackend, FluidBackend};

fn main() {
    let backend = CoolPropBackend::new();
    let p_m = 500_000.0; // 5 bar (motive)
    let p_s = 100_000.0; // 1 bar (suction)
    let h_m = backend.h_pt("water", p_m, 473.15).unwrap(); // 200 °C
    let h_s = backend.h_pt("water", p_s, 393.15).unwrap(); // 120 °C
    let w = 0.40;
    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c_m = Connection::new(ConnectionBase::new(ConnId(0), "motive", (CompId(0), "out1".into()), (CompId(2), "in1".into())));
    c_m.set_m(1.0); c_m.set_p(p_m); c_m.set_h(h_m); c_m.base_mut().fluid = water.clone();

    let mut c_s = Connection::new(ConnectionBase::new(ConnId(1), "suction", (CompId(1), "out1".into()), (CompId(2), "in2".into())));
    c_s.set_m(w); c_s.set_p(p_s); c_s.set_h(h_s); c_s.base_mut().fluid = water.clone();

    let mut c_o = Connection::new(ConnectionBase::new(ConnId(2), "discharge", (CompId(2), "out1".into()), (CompId(3), "in1".into())));
    c_o.set_m(1.0 + w); c_o.set_p(200_000.0); c_o.set_h((h_m + w * h_s) / (1.0 + w)); c_o.base_mut().fluid = water;

    let conns = [c_m, c_s, c_o];

    for mut ej in [
        Ejector::hem(CompId(2), "hem", 0.85, 0.85, 0.85),
        Ejector::elbel(CompId(2), "elbel", 0.25),
        Ejector::keenan_huang(CompId(2), "kh", 0.85, 0.85, 0.85, 1.33),
    ] {
        ej.base.inl = vec![ConnId(0), ConnId(1)];
        ej.base.outl = vec![ConnId(2)];
        let pt = ej.operating_point(&conns, &backend).unwrap();

        // Assertions physiques : recompression effective et respect du 2e principe
        assert!(pt.p_out > p_s && pt.p_out < p_m);
        assert!(pt.second_law_ok);
    }
}
```

---

## 2. Sortie réelle mesurée (`CoolProp v8.1.0`)

```text
=== [EX4] Ejector (vapeur d'eau 5 bar / 1 bar, w=0.40) ===
  hem_constant_pressure   | p_out = 1.504 bar | lift = 1.50x | h_out = 2816.07 kJ/kg | 2nd_law = true
  elbel_0d                | p_out = 1.846 bar | lift = 1.85x | h_out = 2816.07 kJ/kg | 2nd_law = true
  keenan_huang_1d         | p_out = 1.438 bar | lift = 1.44x | h_out = 2816.07 kJ/kg | 2nd_law = true
```

### Interprétation physique
- Les 3 modèles donnent exactement la même enthalpie de sortie \\(h_{\text{out}} = 2816.07\text{ kJ/kg}\\) (bilan d'énergie adiabatique identique).
- **HEM 1D** (`1.504 bar`) et **Keenan/Huang 1D** (`1.438 bar`) sont très proches car ils modélisent tous deux le mélange à pression constante \\(p_s\\) avec pertes cinétiques explicites (Keenan/Huang pénalisant en plus le choc normal).
- **Elbel 0D** (`1.846 bar` pour \\(\eta = 0.25\\)) dépend directement du rendement global \\(\eta\\) calibré expérimentalement.

---

## 3. Mode prédictif par géométrie (R718, `IF97Backend`)

Avec `EjectorGeometry` et `MixingConfig`, l'éjecteur prédit \\(w\\), \\(p_{\text{crit}}\\) et le régime (`Critical`, `Subcritical`, `Breakdown`) sans imposer `w` par les connexions :

```rust,noplayground
use tesrust::components::{CompId, Ejector, EjectorGeometry, MixingConfig};
use tesrust::fluid::IF97Backend;

let backend = IF97Backend::new();
let p_m = IF97Backend::psat_t(120.0 + 273.15).unwrap();
let h_m = IF97Backend::h_vap_sat(p_m).unwrap();
let p_s = IF97Backend::psat_t(5.0 + 273.15).unwrap();
let h_s = IF97Backend::h_vap_sat(p_s).unwrap();

let ej = Ejector::hem(CompId(0), "ej_r718", 0.9, 0.95, 0.75)
    .with_mixing(MixingConfig::new(0.95, 1.0))
    .with_geometry(EjectorGeometry::new(1e-4, 1.5e-2));

let pt = ej.predict_point(&backend, "water", p_m, h_m, p_s, h_s, 4_000.0).unwrap();
println!("regime={:?}, w={:.4}, p_crit={:?}, s_gen={:?}", pt.regime, pt.w, pt.p_crit, pt.s_gen_per_kg_motive);
```

> **Note de validation :** aucune donnée expérimentale R718 dans l'enveloppe datacenter (évaporation 5–15 °C, condensation 25–45 °C) n'est disponible dans les sources consultées. Les plages de Šarevski (2016) (\\(\psi = 0.92\text{–}0.98\\), \\(\eta_{mc} = 0.95\text{–}0.98\\), \\(\eta_d = 0.60\text{–}0.80\\)) sont des ordres de grandeur à calibrer.
