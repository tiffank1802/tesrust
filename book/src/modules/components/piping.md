# Tuyauterie (`pipe`, `valve`)

Équivalent de `tespy.components.piping` (`Pipe`, `Valve`).

---

## 1. `Valve` (Vanne de détente / organe de laminage)

Modélise une détente **adiabatique isenthalpique** (sans échange de travail ni de chaleur).

- **Ports** : `in1`, `out1`.
- **Équations obligatoires** :
  - Masse : \\(m_{\text{in}} - m_{\text{out}} = 0\\)
  - Composition : \\(x_{\text{in},j} - x_{\text{out},j} = 0\\)
  - Bilan énergétique (isenthalpique) :
    $$h_{\text{out}} - h_{\text{in}} = 0$$
- **Paramètres optionnels** :
  - `pr` (`set_pr(pr)`) : \\(p_{\text{out}} - pr \cdot p_{\text{in}} = 0\\)
  - `dp` : \\((p_{\text{in}} - p_{\text{out}}) - dp = 0\\)

```rust,noplayground
use tesrust::components::{CompId, Valve};

let mut valve = Valve::new(CompId(3), "expansion_valve");
valve.set_pr(0.30);
```

---

## 2. `Pipe` (Conduite avec pertes thermiques et de charge)

Modélise une conduite industrielle avec perte de charge et échange thermique avec l'ambiance.

- **Ports** : `in1`, `out1`.
- **Équations obligatoires** :
  - Masse : \\(m_{\text{in}} - m_{\text{out}} = 0\\)
  - Composition : \\(x_{\text{in},j} - x_{\text{out},j} = 0\\)
  - Bilan énergétique : \\(Q - m_{\text{in}} (h_{\text{out}} - h_{\text{in}}) = 0\\) (variable `CompVar::Heat`, \\(Q = 0\\) pour une conduite adiabatique).
- **Paramètres optionnels** :
  - `pr` (`set_pr(pr)`) ou `dp` (perte de charge),
  - `Q` (`set_q(q)`) (flux thermique imposé ou calculé).

```rust,noplayground
use tesrust::components::{CompId, Component, EquationKey, Pipe};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::fluid::MockFluidBackend;

let mut pipe = Pipe::new(CompId(0), "line");
pipe.base.inl = vec![ConnId(0)];
pipe.base.outl = vec![ConnId(1)];
pipe.set_q(-10_000.0); // 10 kW de pertes thermiques
pipe.set_pr(0.95);

let mut c0 = Connection::new(ConnectionBase::new(ConnId(0), "in", (CompId(9), "out1".into()), (CompId(0), "in1".into())));
c0.set_m(2.0); c0.set_p(200_000.0); c0.set_h(500_000.0);
let mut c1 = Connection::new(ConnectionBase::new(ConnId(1), "out", (CompId(0), "out1".into()), (CompId(9), "in1".into())));
c1.set_m(2.0); c1.set_p(190_000.0); c1.set_h(495_000.0);

let backend = MockFluidBackend::new();
let r_e = pipe.eval_residual(&EquationKey::EnergyBalance, &[c0.clone(), c1.clone()], &backend).unwrap();
let r_p = pipe.eval_residual(&EquationKey::PressureRatio, &[c0, c1], &backend).unwrap();
assert_eq!(r_e, 0.0);
assert_eq!(r_p, 0.0);
```

**Sortie vérifiée :**
```text
Pipe (Q=-10 kW, pr=0.95) | r_energy = 0.00e0 | r_pr = 0.00e0
```
