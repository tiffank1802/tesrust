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
use tesrust::components::{CompId, Pipe};

let mut pipe = Pipe::new(CompId(4), "steam_line");
pipe.set_pr(0.98);
pipe.set_q(-1_500.0); // 1.5 kW de pertes thermiques
```
