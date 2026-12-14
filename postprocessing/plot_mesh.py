"""Plot the complete Cartesian mesh from the current solver geometry settings."""

import argparse
from pathlib import Path
import re

import matplotlib
import numpy as np


def read_geometry(source):
    """Read the numeric geometry initializers used in Geometry.cpp."""
    text = source.read_text()
    geometry = {}
    for name in (
        "X1", "X2", "Y1", "Y2", "NX", "NY",
        "BoxX", "BoxY", "BoxWidth", "BoxHeight",
    ):
        match = re.search(
            rf"^\s*(?:double|int)\s+{name}\s*=\s*([-+\d.eE]+)\s*;",
            text, re.MULTILINE,
        )
        if match is None:
            raise ValueError(f"Cannot read a numeric initializer for {name} in {source}")
        geometry[name] = float(match[1])
    return geometry


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=Path, default=root / "src/Geometry.cpp")
    parser.add_argument(
        "--output", type=Path, default=root / "results/plots/simulation_domain_mesh.png",
    )
    parser.add_argument("--show", action="store_true", help="Also open an interactive plot")
    args = parser.parse_args()
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    g = read_geometry(args.geometry)
    nx, ny = int(g["NX"]), int(g["NY"])
    x1, x2, y1, y2 = (g[key] for key in ("X1", "X2", "Y1", "Y2"))
    dx, dy = (x2 - x1) / nx, (y2 - y1) / ny

    fig, ax = plt.subplots(figsize=(10, 10), layout="constrained")
    ax.set_facecolor("#f6f9fc")
    ax.vlines(np.linspace(x1, x2, nx + 1), y1, y2, color="#8da7bc", linewidth=0.45)
    ax.hlines(np.linspace(y1, y2, ny + 1), x1, x2, color="#8da7bc", linewidth=0.45)
    ax.add_patch(Rectangle(
        (g["BoxX"] - g["BoxWidth"] / 2, g["BoxY"] - g["BoxHeight"] / 2),
        g["BoxWidth"], g["BoxHeight"], facecolor="#34495e", edgecolor="#172b3a",
        linewidth=1.5, zorder=3,
    ))
    ax.text(g["BoxX"], g["BoxY"], "Solid", ha="center", va="center", color="white", zorder=4)
    ax.set(xlim=(x1, x2), ylim=(y1, y2), xlabel="x [m]", ylabel="y [m]")
    ax.set_aspect("equal")
    ax.set_title(
        f"Full simulation domain · {nx} × {ny} Cartesian mesh\n"
        f"Δx = {dx:g} m, Δy = {dy:g} m · "
        f"{g['BoxWidth']:g} × {g['BoxHeight']:g} m solid obstacle",
        pad=14,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180, bbox_inches="tight")
    print(f"Saved {args.output}")
    if args.show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
