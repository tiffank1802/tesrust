#!/usr/bin/env python3
"""Generate publication-grade log(p)-h and T-s diagrams with FluProDia
from a solved `tesrust` network exported as JSON.

Usage:
    python3 tools/plot_fluprodia.py <input.json> --fluid R134a --out-dir book/src/assets --prefix vc

Requirements:
    pip install fluprodia matplotlib CoolProp
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def load_cycle_points(path: Path) -> list[dict]:
    """Read connection states `(label, p_bar, h_kj, T_c, s_kj_kgk)` from a
    `tesrust` export JSON or TESPy fixture JSON."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if "Connection" in data and isinstance(data["Connection"], dict):
        raw_conns = data["Connection"]
    elif "network" in data and "connections" in data["network"]:
        raw_conns = data["network"]["connections"]
    else:
        raise ValueError(f"Unsupported JSON schema in {path}")

    points = []
    for key, c in raw_conns.items():
        if not isinstance(c, dict):
            continue
        label = str(c.get("label", key))
        p_pa = c.get("p")
        h_j = c.get("h")
        if p_pa is None or h_j is None:
            continue
        pt = {
            "label": label,
            "p_bar": float(p_pa) / 1e5,
            "h_kj": float(h_j) / 1e3,
        }
        if c.get("T") is not None:
            pt["T_c"] = float(c["T"]) - 273.15
        if c.get("s") is not None:
            pt["s_kj_kgk"] = float(c["s"]) / 1e3
        points.append(pt)
    return points


def build_diagram(fluid: str, diagram_type: str, points: list[dict], out_path: Path, title: str | None = None) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from fluprodia import FluidPropertyDiagram

    diagram = FluidPropertyDiagram(fluid)
    diagram.set_unit_system(T="°C", p="bar", h="kJ/kg", s="kJ/kgK")
    diagram.calc_isolines()

    # Compute cycle state coordinates first so we can frame the diagram cleanly
    if diagram_type == "logph":
        xs = [p["h_kj"] for p in points]
        ys = [p["p_bar"] for p in points]
        x_pad = max((max(xs) - min(xs)) * 1.4, 80.0)
        x_min, x_max = min(xs) - x_pad, max(xs) + x_pad * 0.6
        y_min, y_max = max(min(ys) * 0.35, 0.2), max(ys) * 3.5
    elif diagram_type == "ts":
        import CoolProp.CoolProp as CP
        xs = [
            p["s_kj_kgk"]
            if "s_kj_kgk" in p
            else CP.PropsSI("S", "P", p["p_bar"] * 1e5, "H", p["h_kj"] * 1e3, fluid) / 1e3
            for p in points
        ]
        ys = [
            p["T_c"]
            if "T_c" in p
            else CP.PropsSI("T", "P", p["p_bar"] * 1e5, "H", p["h_kj"] * 1e3, fluid) - 273.15
            for p in points
        ]
        x_pad = max((max(xs) - min(xs)) * 1.8, 0.4)
        y_pad = max((max(ys) - min(ys)) * 0.6, 40.0)
        x_min, x_max = min(xs) - x_pad, max(xs) + x_pad * 0.6
        y_min, y_max = min(ys) - y_pad, max(ys) + y_pad
    else:
        raise ValueError(f"Unsupported diagram type: {diagram_type}")

    fig, ax = plt.subplots(figsize=(9, 6))
    diagram.draw_isolines(fig, ax, diagram_type, x_min, x_max, y_min, y_max)

    if len(xs) >= 2:
        # Close the cycle if there are 4+ points
        path_x = xs + ([xs[0]] if len(xs) >= 4 else [])
        path_y = ys + ([ys[0]] if len(ys) >= 4 else [])
        ax.plot(path_x, path_y, color="#dc2626", linewidth=2.4, zorder=10, label="Cycle tesrust")

    ax.scatter(xs, ys, color="#dc2626", edgecolor="white", linewidth=1.2, s=55, zorder=11)
    for p, x, y in zip(points, xs, ys):
        ax.annotate(
            p["label"],
            (x, y),
            xytext=(7, 6),
            textcoords="offset points",
            fontsize=10,
            fontweight="bold",
            color="#0f172a",
            zorder=12,
        )

    ax.set_title(title or f"{fluid} — {diagram_type.upper()} (tesrust + FluProDia)")
    ax.legend(loc="best")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, format=out_path.suffix.lstrip(".") or "svg")
    plt.close(fig)
    print(f"Wrote {out_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot tesrust results with FluProDia")
    parser.add_argument("input", type=Path, help="Path to tesrust export JSON or fixture JSON")
    parser.add_argument("--fluid", required=True, help="CoolProp fluid name (e.g. R134a, water)")
    parser.add_argument("--out-dir", type=Path, default=Path("book/src/assets"))
    parser.add_argument("--prefix", default="cycle")
    parser.add_argument("--types", nargs="+", default=["logph", "ts"], choices=["logph", "ts"])
    args = parser.parse_args()

    points = load_cycle_points(args.input)
    if not points:
        raise SystemExit("No valid connection points found in JSON.")

    for dtype in args.types:
        suffix = "ph" if dtype == "logph" else "ts"
        out_file = args.out_dir / f"{args.prefix}_{suffix}.svg"
        build_diagram(args.fluid, dtype, points, out_file)


if __name__ == "__main__":
    main()
