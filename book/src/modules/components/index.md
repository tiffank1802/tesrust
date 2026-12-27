# Composants (`tesrust::components`) — Vue d'ensemble

Équivalent de `tespy.components`.

Chaque composant physique dans `tesrust` est un **fournisseur d'équations creuses** raccordé au réseau via ses ports (`inl`, `outl`, `power_inl`, `power_outl`, `heat_inl`, `heat_outl`).

---

## 1. Le trait `Component` et `ComponentBase`

Contrairement à Python (où tous les composants héritent de la classe `Component`), `tesrust` utilise la **composition** :

- **`ComponentBase`** regroupe l'état commun à tous les composants :
  - `id: CompId`, `label: String`
  - listes de ports connectés (`inl`, `outl`, `power_inl`, `power_outl`, `heat_inl`, `heat_outl`)
  - dictionnaire de paramètres `params: ComponentProperties` (`SimpleDataContainer`)
  - variables d'énergie optionnelles (`power: Option<f64>`, `heat: Option<f64>`)
- **Le trait `Component`** expose l'interface attendue par le solveur :
  - `base(&self)` / `base_mut(&mut self)`
  - `kind(&self) -> &str` (nom de classe TESPy, ex. `"Compressor"`, `"HeatExchanger"`, `"Ejector"`)
  - `equation_keys(&self) -> Vec<EquationKey>` — liste des équations actives du composant
  - `eval_residual(&self, key, conns, backend) -> Option<f64>` — évaluation du résidu \\(r_k(x) = 0\\)
  - `dependents(&self, key) -> Vec<(ConnId, Quantity)>` — variables dont dépend l'équation (structure creuse du Jacobien)
  - `comp_vars(&self) -> Vec<CompVar>` / `comp_var_value` / `set_comp_var` — variables internes du composant (`CompVar::Power`, `CompVar::Heat`)

---

## 2. Catalogue complet par famille (parité TESPy `v0.11.4` + extension Éjecteur)

| Famille | Composants implémentés | Chapitre |
|---|---|---|
| **Basiques** | `Source`, `Sink`, `CycleCloser`, `SubsystemInterface` | [Basiques](basics.md) |
| **Turbomachines** | `Pump`, `Compressor`, `Turbine`, `SteamTurbine`, `TurboCompressor` | [Turbomachines](turbomachinery.md) |
| **Machines volumétriques** | `DisplacementMachine`, `PolynomialCompressor`, `PolynomialCompressorWithCooling` | [Machines volumétriques](displacement.md) |
| **Tuyauterie** | `Pipe`, `Valve` | [Tuyauterie](piping.md) |
| **Échangeurs & Solaire** | `SimpleHeatExchanger`, `HeatExchanger`, `Condenser`, `Desuperheater`, `ParallelFlowHeatExchanger`, `NTUHeatExchanger`, `SectionedHeatExchanger`, `MovingBoundaryHeatExchanger`, `SolarCollector`, `ParabolicTrough` | [Échangeurs & Solaire](heat_exchangers.md) |
| **Nœuds & Séparateurs** | `Merge`, `Splitter`, `Node`, `Separator`, `DropletSeparator`, `Drum`, `EquilibriumSeparator` | [Nœuds & Séparateurs](nodes.md) |
| **Combustion** | `CombustionChamber`, `DiabaticCombustionChamber`, `CombustionEngine` | [Combustion](combustion.md) |
| **Réacteurs** | `FuelCell`, `WaterElectrolyzer` | [Réacteurs](reactors.md) |
| **Énergie & Bus** | `PowerBus`, `PowerSource`, `PowerSink`, `HeatBus`, `HeatSource`, `HeatSink`, `Generator`, `Motor` | [Énergie & Bus](energy.md) |
| **Éjecteurs** *(extension)* | `Ejector` (`HemConstantPressure`, `Elbel0D`, `KeenanHuang1D`) | [Éjecteurs](ejector.md) |
