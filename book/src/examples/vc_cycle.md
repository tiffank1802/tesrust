# Cycle frigorifique R134a (boucle fermée)

Exemple complet basé sur la fixture `vc_design.json` (parité mesurée ≤ `1.1e-13` avec TESPy `v0.11.4` sous CoolProp 8.1.0) :

```mermaid
flowchart LR
    compressor["compressor (Compressor)"] -->|"c1 | 12.00 bar | 439.9 kJ/kg"| condenser["condenser (SimpleHeatExchanger)"]
    condenser -->|"c2 | 11.76 bar | 406.2 kJ/kg"| valve["valve (Valve)"]
    valve -->|"c3 | 3.53 bar | 406.2 kJ/kg"| evaporator["evaporator (SimpleHeatExchanger)"]
    evaporator -->|"c4 | 3.42 bar | 406.3 kJ/kg"| cycle["cycle (CycleCloser)"]
    cycle -->|"cc | 3.42 bar | 406.3 kJ/kg"| compressor
```

Voir l'exemple exécutable complet dans `examples/parity_report.rs`.
