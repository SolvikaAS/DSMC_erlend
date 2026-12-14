"""Compare a saved DSMC profile with a SPARTA export."""

import argparse
import json
from pathlib import Path

import numpy as np

from plot_cli import read_field_data, save_figure


RESULTS_DIRECTORY = Path(__file__).resolve().parents[1] / "results"
SPARTA_DIRECTORY = RESULTS_DIRECTORY.parent / "sparta_results"



def resolve_field(path):
    path = Path(path)
    if path.is_dir():
        path = path / "DSMC2D_Field.plt"
    if not path.is_file():
        raise ValueError(f"Field file does not exist: {path}")
    return path


def read_field(field):
    return read_field_data(field)


def load_run(path):
    field = resolve_field(path)
    metadata_file = field.with_suffix(".json")
    if not metadata_file.is_file():
        raise ValueError(f"Missing run metadata: {metadata_file}")
    with metadata_file.open() as stream:
        metadata = json.load(stream)
    if metadata.get("obstacle", {}).get("type") != "box":
        raise ValueError(f"Expected box geometry in {metadata_file}")
    return {"path": field, "metadata": metadata, "data": read_field(field)}


def run_label(run):
    if "label" in run:
        return run["label"]
    model = run["metadata"].get("wall_model", run["path"].parent.name)
    if model == "cll":
        accommodation = run["metadata"].get("cll_accommodation")
        if accommodation is not None:
            return (f"CLL (an={accommodation['normal']:g}, "
                    f"at={accommodation['tangential']:g})")
        return "CLL"
    return model.capitalize()


def load_sparta(path, wall_model="diffuse"):
    field = resolve_field(path)
    return {
        "path": field, "metadata": {}, "data": read_field(field),
        "label": f"SPARTA ({'CLL' if wall_model == 'cll' else wall_model})", "reference": True,
    }


def check_settings(first, second):
    for key in ("obstacle", "boundaries", "angle_of_attack_degrees", "freestream", "grid",
                "sampling", "collision_model", "wall_temperature", "rotation", "vibration"):
        a = first["metadata"].get(key)
        b = second["metadata"].get(key)
        if a != b:
            raise ValueError(f"Runs have different {key} settings; use matching cases for comparison")


def extract_profile(run, axis, target):
    data = run["data"]
    varying_column, fixed_column = (0, 1) if axis == "x" else (1, 0)
    positions = np.unique(data[:, fixed_column])
    actual = positions[np.argmin(np.abs(positions - target))]
    if run.get("reference"):
        if len(np.unique(data[:, varying_column])) < 2:
            raise ValueError(f"SPARTA file has no profile along {axis}; choose the axis exported in {run['path']}")
        if len(positions) == 1 and not np.isclose(actual, target, rtol=0, atol=1e-10):
            raise ValueError(f"SPARTA profile is at {actual:g} m, not {target:g} m; update PROFILE_POSITION")
    line = data[data[:, fixed_column] == actual]
    line = line[np.argsort(line[:, varying_column])]

    obstacle = run["metadata"].get("obstacle")
    solid = np.zeros(len(line), dtype=bool)
    if obstacle is not None:
        cx, cy = obstacle["center"]
        solid = ((np.abs(line[:, 0] - cx) <= obstacle["width"] / 2)
                 & (np.abs(line[:, 1] - cy) <= obstacle["height"] / 2))
    valid = np.isfinite(line[:, :8]).all(axis=1) & (line[:, 2] > 0) & ~solid
    if not valid.any():
        raise ValueError(f"No sampled gas cells on the requested line in {run['path']}")
    values = {
        "density": line[:, 2].copy(),
        "temperature": line[:, 7].copy(),
        "pressure": line[:, 2] * 1.380662e-23 * line[:, 7],
        "speed": np.hypot(line[:, 3], line[:, 4]),
    }
    # Retain gaps so plotted lines never connect through the solid obstacle.
    for value in values.values():
        value[~valid] = np.nan
    return line[:, varying_column], values, actual


def profile_metrics(dsmc, reference):
    """Compare finite paired samples without rescaling either profile."""
    valid = np.isfinite(dsmc) & np.isfinite(reference)
    if not valid.any():
        raise ValueError("No matching finite samples for comparison")
    difference = dsmc[valid] - reference[valid]
    norm = np.linalg.norm(reference[valid])
    mean = np.mean(reference[valid])
    if norm == 0 or mean == 0:
        raise ValueError("Cannot normalize error against a zero reference profile")
    return {
        "samples": int(valid.sum()),
        "relative_l2_percent": float(100 * np.linalg.norm(difference) / norm),
        "mean_bias_percent": float(100 * np.mean(difference) / mean),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dsmc", type=Path, default=RESULTS_DIRECTORY / "diffuse")
    parser.add_argument("--sparta", type=Path, default=SPARTA_DIRECTORY / "sparta_y_x_-5_diffuse.plt")
    parser.add_argument("--axis", choices=("x", "y"), default="y")
    parser.add_argument("--position", type=float, default=-5.0, help="Fixed coordinate in metres")
    parser.add_argument("--output-dir", type=Path, default=RESULTS_DIRECTORY / "plots/comparison")
    args = parser.parse_args()
    if not np.isfinite(args.position):
        parser.error("--position must be finite")

    try:
        dsmc = load_run(args.dsmc)
        model = dsmc["metadata"].get("wall_model", "diffuse")
        reference = load_sparta(args.sparta, model)
        coordinates, dsmc_values, actual = extract_profile(dsmc, args.axis, args.position)
        reference_coordinates, reference_values, reference_actual = extract_profile(
            reference, args.axis, args.position)
        if not np.isclose(actual, reference_actual, rtol=0, atol=1e-10):
            raise ValueError("DSMC and SPARTA select different grid lines")
        if coordinates.shape != reference_coordinates.shape or not np.allclose(
                coordinates, reference_coordinates, rtol=0, atol=1e-10):
            raise ValueError("DSMC and SPARTA profile sample coordinates do not match")
        metrics = {name: profile_metrics(dsmc_values[name], reference_values[name])
                   for name in dsmc_values}
    except (ValueError, OSError, KeyError) as error:
        raise SystemExit(str(error)) from error

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    args.output_dir.mkdir(parents=True, exist_ok=True)
    fixed_axis = "y" if args.axis == "x" else "x"
    quantities = {
        "density": ("Number density", "m⁻³"),
        "temperature": ("Translational temperature", "K"),
        "pressure": ("Pressure", "Pa"),
        "speed": ("In-plane speed", "m/s"),
    }
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for ax, (name, (title, unit)) in zip(axes.flat, quantities.items()):
        ax.plot(coordinates, dsmc_values[name], label=f"DSMC ({run_label(dsmc)})", color="tab:blue")
        ax.plot(coordinates, reference_values[name], label=run_label(reference),
                color="tab:orange", linestyle="--")
        ax.set(xlabel=f"{args.axis} [m]", ylabel=f"{title} [{unit}]",
               title=f"{title} · relative L2 error {metrics[name]['relative_l2_percent']:.2f}%")
        ax.grid(alpha=0.25)
        ax.legend()
    temperature = dsmc["metadata"].get("freestream", {}).get("temperature")
    fig.suptitle(f"{model.capitalize()} wall · DSMC versus SPARTA at {fixed_axis} = {actual:g} m"
                 + (f" · freestream {temperature:g} K" if temperature is not None else ""))
    stem = f"{model}_vs_sparta_{fixed_axis}_{actual:.3f}"
    save_figure(fig, args.output_dir, stem)

    summary = {
        "dsmc": str(dsmc["path"]), "sparta": str(reference["path"]),
        "profile_axis": args.axis, "fixed_coordinate": actual,
        "metrics": metrics,
        "reference_settings": "SPARTA export has no setup metadata; archived DSMC settings were restored.",
    }
    (args.output_dir / f"{stem}_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    columns = [coordinates]
    names = [args.axis]
    for name in quantities:
        columns.extend((dsmc_values[name], reference_values[name]))
        names.extend((f"dsmc_{name}", f"sparta_{name}"))
    np.savetxt(args.output_dir / f"{stem}_profiles.csv", np.column_stack(columns),
               delimiter=",", header=",".join(names), comments="")
    print(f"Matched {len(coordinates)} samples at {fixed_axis} = {actual:g} m")
    for name, values in metrics.items():
        print(f"{name}: relative L2 = {values['relative_l2_percent']:.2f}%, "
              f"mean bias = {values['mean_bias_percent']:+.2f}%")


if __name__ == "__main__":
    main()
