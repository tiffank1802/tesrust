# Simulateur interactif & Notebook (WebAssembly)

Cette page exécute la vraie crate **`tesrust` compilée en WebAssembly (`tesrust.wasm`)** directement dans ton navigateur, sans serveur externe.

<div id="wasm-status" style="padding:8px 12px;border-radius:6px;background:#1e293b;color:#e2e8f0;font-family:monospace;font-size:13px;margin-bottom:16px;">
  Chargement de tesrust.wasm…
</div>

## 1. Pompe (`Source → Pump → Sink`) — P&amp;ID + courbes `log(p)–h` et `T–s` en direct

<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-bottom:12px;">
  <label>Débit m (kg/s) : <strong id="v-m">1.0</strong><br><input id="in-m" type="range" min="0.1" max="5.0" step="0.1" value="1.0" style="width:100%"></label>
  <label>p_in (bar) : <strong id="v-pin">1.0</strong><br><input id="in-pin" type="range" min="0.5" max="10.0" step="0.5" value="1.0" style="width:100%"></label>
  <label>p_out (bar) : <strong id="v-pout">5.0</strong><br><input id="in-pout" type="range" min="2.0" max="50.0" step="1.0" value="5.0" style="width:100%"></label>
  <label>η_s : <strong id="v-eta">0.80</strong><br><input id="in-eta" type="range" min="0.50" max="0.95" step="0.01" value="0.80" style="width:100%"></label>
</div>

<pre id="pump-out" style="padding:10px;border-radius:6px;background:#0f172a;color:#38bdf8;"></pre>
<div id="pump-circuit" style="margin:12px 0;background:#fff;border-radius:8px;padding:8px;overflow-x:auto;"></div>
<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:12px;margin:12px 0;">
  <div id="pump-ph" style="background:#fff;border-radius:8px;padding:8px;overflow-x:auto;"></div>
  <div id="pump-ts" style="background:#fff;border-radius:8px;padding:8px;overflow-x:auto;"></div>
</div>

---

## 2. Notebook JSON interactif (`wasm_solve_json`)

Modifie directement le réseau ci-dessous (composants, connexions, pressions, températures) puis clique sur **▶ Résoudre en WASM** :

<textarea id="json-editor" rows="16" style="width:100%;font-family:monospace;font-size:12px;padding:10px;border-radius:6px;background:#0f172a;color:#e2e8f0;border:1px solid #334155;">{
  "Network": { "component_order": ["src", "pump", "snk"] },
  "Component": {
    "src":  { "class": "Source", "label": "src" },
    "pump": { "class": "Pump",   "label": "pump", "params": { "eta_s": 0.8 } },
    "snk":  { "class": "Sink",   "label": "snk" }
  },
  "Connection": {
    "inc":  { "label": "inc",  "source_comp": 0, "source_port": "out1", "target_comp": 1, "target_port": "in1", "m": 1.0, "p": 100000.0, "h": 84000.0, "fluid": { "water": 1.0 } },
    "outg": { "label": "outg", "source_comp": 1, "source_port": "out1", "target_comp": 2, "target_port": "in1", "p": 1000000.0, "fluid": { "water": 1.0 } }
  }
}</textarea>
<div style="margin:8px 0;">
  <button id="btn-solve-json" style="padding:8px 16px;border-radius:6px;background:#2563eb;color:#fff;border:none;cursor:pointer;font-weight:600;">▶ Résoudre en WASM</button>
</div>
<pre id="json-out" style="padding:10px;border-radius:6px;background:#0f172a;color:#facc15;"></pre>
<div id="json-circuit" style="margin:12px 0;background:#fff;border-radius:8px;padding:8px;overflow-x:auto;"></div>
<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:12px;margin:12px 0;">
  <div id="json-ph" style="background:#fff;border-radius:8px;padding:8px;overflow-x:auto;"></div>
  <div id="json-ts" style="background:#fff;border-radius:8px;padding:8px;overflow-x:auto;"></div>
</div>

---

## 3. Éjecteur : comparer `HEM 1D`, `Elbel 0D` et `Keenan/Huang 1D`

<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-bottom:12px;">
  <label>p_motive (bar) : <strong id="v-pm">5.0</strong><br><input id="in-pm" type="range" min="2.0" max="20.0" step="0.5" value="5.0" style="width:100%"></label>
  <label>p_suction (bar) : <strong id="v-ps">1.0</strong><br><input id="in-ps" type="range" min="0.2" max="4.0" step="0.1" value="1.0" style="width:100%"></label>
  <label>Taux w = m_s/m_m : <strong id="v-w">0.50</strong><br><input id="in-w" type="range" min="0.1" max="1.5" step="0.05" value="0.50" style="width:100%"></label>
  <label>Rendement η : <strong id="v-eeta">0.85</strong><br><input id="in-eeta" type="range" min="0.20" max="0.95" step="0.05" value="0.85" style="width:100%"></label>
</div>

<pre id="ejector-out" style="padding:10px;border-radius:6px;background:#0f172a;color:#34d399;"></pre>

<script>
(async () => {
  const statusEl = document.getElementById('wasm-status');
  try {
    const resp = await fetch('./tesrust.wasm?v=3', { cache: 'no-store' });
    const bytes = await resp.arrayBuffer();
    const { instance } = await WebAssembly.instantiate(bytes, {});
    const exp = instance.exports;
    const decoder = new TextDecoder('utf-8');
    const encoder = new TextEncoder();

    const readStr = (len) => {
      const ptr = exp.wasm_out_ptr();
      return decoder.decode(new Uint8Array(exp.memory.buffer, ptr, len));
    };

    const updatePump = () => {
      const m = parseFloat(document.getElementById('in-m').value);
      const pin = parseFloat(document.getElementById('in-pin').value);
      const pout = parseFloat(document.getElementById('in-pout').value);
      const eta = parseFloat(document.getElementById('in-eta').value);
      document.getElementById('v-m').textContent = m.toFixed(1);
      document.getElementById('v-pin').textContent = pin.toFixed(1);
      document.getElementById('v-pout').textContent = pout.toFixed(1);
      document.getElementById('v-eta').textContent = eta.toFixed(2);
      const len = exp.wasm_run_pump(m, pin, pout, 20.0, eta);
      const res = JSON.parse(readStr(len));
      document.getElementById('pump-out').textContent =
        `Status: ${res.status} | h_in = ${res.h_in_kj} kJ/kg | h_out = ${res.h_out_kj} kJ/kg | P = ${res.power_w} W`;
      document.getElementById('pump-circuit').innerHTML = res.circuit_svg;
      document.getElementById('pump-ph').innerHTML = res.ph_svg;
      document.getElementById('pump-ts').innerHTML = res.ts_svg;
    };

    const solveJson = () => {
      try {
        const src = document.getElementById('json-editor').value;
        const encoded = encoder.encode(src);
        const ptr = exp.wasm_in_ptr(encoded.length);
        new Uint8Array(exp.memory.buffer, ptr, encoded.length).set(encoded);
        const outLen = exp.wasm_solve_json(encoded.length);
        const res = JSON.parse(readStr(outLen));
        if (!res.ok) {
          document.getElementById('json-out').textContent = 'Erreur : ' + res.error;
          return;
        }
        document.getElementById('json-out').textContent =
          `Status: ${res.status}\n` +
          res.connections.map(c => `  ${c.label.padEnd(8)} | m=${c.m} kg/s | p=${c.p_bar} bar | h=${c.h_kj} kJ/kg`).join('\n');
        document.getElementById('json-circuit').innerHTML = res.circuit_svg;
        document.getElementById('json-ph').innerHTML = res.ph_svg;
        document.getElementById('json-ts').innerHTML = res.ts_svg;
      } catch (e) {
        document.getElementById('json-out').textContent = 'Erreur JS/WASM : ' + e;
      }
    };

    const updateEjector = () => {
      const pm = parseFloat(document.getElementById('in-pm').value);
      const ps = parseFloat(document.getElementById('in-ps').value);
      const w = parseFloat(document.getElementById('in-w').value);
      const eta = parseFloat(document.getElementById('in-eeta').value);
      document.getElementById('v-pm').textContent = pm.toFixed(1);
      document.getElementById('v-ps').textContent = ps.toFixed(1);
      document.getElementById('v-w').textContent = w.toFixed(2);
      document.getElementById('v-eeta').textContent = eta.toFixed(2);
      const lines = [0, 1, 2].map(id => {
        const eff = id === 1 ? Math.min(eta, 0.35) : eta;
        const len = exp.wasm_run_ejector(id, pm, ps, w, eff);
        const r = JSON.parse(readStr(len));
        return r.ok
          ? `${r.model.padEnd(23)} | p_out = ${r.p_out_bar.toFixed(3)} bar | h_out = ${r.h_out_kj} kJ/kg | 2nd_law=${r.second_law_ok}`
          : `model ${id}: ${r.error}`;
      });
      document.getElementById('ejector-out').textContent = lines.join('\n');
    };

    ['in-m', 'in-pin', 'in-pout', 'in-eta'].forEach(id => document.getElementById(id).addEventListener('input', updatePump));
    ['in-pm', 'in-ps', 'in-w', 'in-eeta'].forEach(id => document.getElementById(id).addEventListener('input', updateEjector));
    document.getElementById('btn-solve-json').addEventListener('click', solveJson);

    statusEl.textContent = 'tesrust.wasm chargé et prêt (exécution 100 % locale en WebAssembly)';
    updatePump();
    solveJson();
    updateEjector();
  } catch (e) {
    statusEl.textContent = 'Erreur chargement WASM : ' + e;
  }
})();
</script>
