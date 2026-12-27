# Tutoriel 2 : Cycle de Clausius-Rankine (centrale vapeur)

Ce tutoriel reproduit le **tutoriel Clausius-Rankine de TESPy** : une centrale vapeur simple composée d'une pompe alimentaire, d'un générateur de vapeur, d'une turbine et d'un condenseur.

## 1. Principe thermodynamique

1. **Compression liquide (`Pump`)** : eau liquide à 1 bar → 50 bar ($\eta_s = 0.80$).
2. **Vaporisation & surchauffe (`SimpleHeatExchanger`)** : apport thermique $Q_{\text{in}}$ jusqu'à 500 °C.
3. **Détente vapeur (`Turbine`)** : détente de 50 bar vers 1 bar ($\eta_s = 0.85$), produisant la puissance mécanique $P_{\text{turb}}$.
4. **Condensation (`SimpleHeatExchanger`)** : rejet thermique $Q_{\text{cond}}$ vers la source froide.

Le rendement thermique net du cycle vaut :

$$\eta_{\text{th}} = \frac{|P_{\text{turb}}| - P_{\text{pump}}}{Q_{\text{in}}}$$

## 2. Exemple exécutable : détente turbine vapeur (50 bar, 500 °C → 1 bar)

```rust,noplayground
use tesrust::components::{CompId, Sink, Source, Turbine};
use tesrust::connections::{ConnId, Connection, ConnectionBase};
use tesrust::data::FluidComposition;
use tesrust::solver::{Network, Status};

fn main() {
    let mut nw = Network::new();
    let src = nw.add_component(Source::new(CompId(0), "steam_gen"));
    let snk = nw.add_component(Sink::new(CompId(1), "condenser"));
    let tb  = nw.add_component(Turbine::new(CompId(2), "turbine"));

    let water = FluidComposition::from_map(&[("water".into(), 1.0)]);

    let mut inc = Connection::new(ConnectionBase::new(
        ConnId(0), "live_steam", (src, "out1".into()), (tb, "in1".into()),
    ));
    inc.set_m(2.0);
    inc.set_p(5_000_000.0); // 50 bar
    inc.set_t(773.15);      // 500 °C
    inc.base_mut().fluid = water.clone();

    let mut outg = Connection::new(ConnectionBase::new(
        ConnId(1), "exhaust", (tb, "out1".into()), (snk, "in1".into()),
    ));
    outg.set_p(100_000.0);  // 1 bar
    outg.base_mut().fluid = water;

    nw.add_connection(inc);
    nw.add_connection(outg);
    nw.components[2].as_any_mut().downcast_mut::<Turbine>().unwrap().set_eta_s(0.85);

    assert_eq!(nw.solve("design").unwrap(), Status::Success);
    println!("h_out = {:.2} kJ/kg", nw.connection(ConnId(1)).base().h / 1e3);
}
```
