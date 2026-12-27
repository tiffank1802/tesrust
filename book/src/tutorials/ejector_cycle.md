# Tutoriel 3 : Éjecteurs (`HEM 1D`, `Elbel 0D`, `Keenan/Huang 1D`)

Un **éjecteur** utilise un flux primaire haute pression (*motive*, `in1`) pour entraîner et comprimer un flux secondaire basse pression (*suction*, `in2`) vers une pression intermédiaire (*discharge*, `out1`), sans aucune pièce mobile.

## 1. Les 3 modèles intégrés dans `tesrust`

| Modèle | Constructeur | Physique modélisée | Paramètres |
|---|---|---|---|
| **HEM 1D** | `Ejector::hem(...)` | Équilibre homogène diphasique, mélange à pression constante (E1–E12) | `eta_nozzle`, `eta_mix`, `eta_diffuser` |
| **Elbel 0D** | `Ejector::elbel(...)` | Corrélation empirique d'efficacité (Elbel & Hrnjak 2008) en forme produit + garde 2ᵉ loi | `eta` |
| **Keenan / Huang 1D** | `Ejector::keenan_huang(...)` | Mélange à pression constante + choc normal supersonique ($M_3 \to M_4$) + diffuseur | `eta_nozzle`, `phi_mix`, `eta_diffuser`, `gamma` |

## 2. Comparer les 3 modèles sur un même point de fonctionnement

```rust,noplayground
use tesrust::components::{CompId, Ejector};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::fluid::MockFluidBackend;

fn main() {
    let backend = MockFluidBackend::new();
    let fl = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut c_m = Connection::new(ConnectionBase::new(ConnId(0), "motive", (CompId(0), "out1".into()), (CompId(2), "in1".into())));
    c_m.set_m(1.0); c_m.set_p(500_000.0); c_m.set_h(2_800_000.0); c_m.base_mut().fluid = fl.clone();

    let mut c_s = Connection::new(ConnectionBase::new(ConnId(1), "suction", (CompId(1), "out1".into()), (CompId(2), "in2".into())));
    c_s.set_m(0.5); c_s.set_p(100_000.0); c_s.set_h(2_600_000.0); c_s.base_mut().fluid = fl.clone();

    let mut c_o = Connection::new(ConnectionBase::new(ConnId(2), "discharge", (CompId(2), "out1".into()), (CompId(3), "in1".into())));
    c_o.set_m(1.5); c_o.set_p(200_000.0); c_o.set_h(2_733_333.0); c_o.base_mut().fluid = fl;

    let conns = [c_m, c_s, c_o];

    for mut ej in [
        Ejector::hem(CompId(2), "hem", 0.85, 0.85, 0.85),
        Ejector::elbel(CompId(2), "elbel", 0.25),
        Ejector::keenan_huang(CompId(2), "kh", 0.85, 0.85, 0.85, 1.33),
    ] {
        ej.base.inl = vec![ConnId(0), ConnId(1)];
        ej.base.outl = vec![ConnId(2)];
        let pt = ej.operating_point(&conns, &backend).unwrap();
        println!("{:22} -> p_out = {:7.2} bar | 2nd law ok = {}", ej.model.id(), pt.p_out / 1e5, pt.second_law_ok);
    }
}
```
