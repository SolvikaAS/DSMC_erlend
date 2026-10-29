"""Compare DSMC CLL and SPARTA profiles at 200 K and 3000 K."""

import json
from pathlib import Path

import numpy as np

from plot_cli import save_figure


# Change these settings here; no command-line options are needed.
PROFILE_AXIS = "y"       # "x": along x at fixed y; "y": along y at fixed x.
PROFILE_POSITION = -5   # Fixed coordinate in metres.
RESULTS_DIRECTORY = Path(__file__).resolve().parents[1] / "results"
OUTPUT_DIRECTORY = RESULTS_DIRECTORY / "plots" / "comparison"
SPARTA_DIRECTORY = RESULTS_DIRECTORY.parent / "sparta_results"
COMPARISON_CASES = {
    200: ([RESULTS_DIRECTORY / "cll_200K"], SPARTA_DIRECTORY / "sparta_y_x_-5_larsen.plt"),
    3000: ([RESULTS_DIRECTORY / "cll_3000K_vibration_on",
            RESULTS_DIRECTORY / "cll_3000K_vibration_off"],
           SPARTA_DIRECTORY / "sparta_y_x_-5_3000k.plt"),
}


def resolve_field(path):
    path = Path(path)
    if path.is_dir():
        path = path / "DSMC2D_Field.plt"
    if not path.is_file():
        raise ValueError(f"Field file does not exist: {path}")
    return path


def read_field(field):
    data = np.loadtxt(field, skiprows=2, ndmin=2)
    if data.shape[1] != 8 or not np.isfinite(data[:, :2]).all():
        raise ValueError(f"Invalid field coordinates or columns in {field}")
    return data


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
    for key in ("obstacle", "angle_of_attack_degrees", "freestream", "grid",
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
    valid = np.isfinite(line).all(axis=1) & (line[:, 2] > 0) & ~solid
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


def main():
    axis = PROFILE_AXIS
    target = PROFILE_POSITION
    if axis not in ("x", "y") or not np.isfinite(target):
        raise SystemExit("Set PROFILE_AXIS to x or y and PROFILE_POSITION to a finite coordinate.")
    try:
        runs = []
        for temperature, (dsmc_paths, sparta_path) in COMPARISON_CASES.items():
            case_runs = []
            for path in dsmc_paths:
                dsmc = load_run(path)
                vibration = dsmc["metadata"].get("vibration", {}).get("enabled", False)
                mode = "on" if vibration else "off"
                model = dsmc["metadata"]["wall_model"].upper()
                dsmc["label"] = f"DSMC {model} (vibration {mode})"
                case_runs.append(dsmc)
            sparta = load_sparta(sparta_path, "larsen")
            case_runs.append(sparta)
            for run in case_runs:
                run["case_temperature"] = temperature
                runs.append(run)
        profiles = [extract_profile(run, axis, target) for run in runs]
        if not all(np.isclose(profiles[0][2], profile[2], rtol=0, atol=1e-10)
                   for profile in profiles[1:]):
            raise ValueError("The runs select different grid lines; choose runs with matching grids")
    except (ValueError, OSError, KeyError) as error:
        raise SystemExit(str(error)) from error

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUTPUT_DIRECTORY.mkdir(parents=True, exist_ok=True)
    fixed_axis = "y" if axis == "x" else "x"
    actual = profiles[0][2]
    print(f"Requested {fixed_axis} = {target:g} m; using {fixed_axis} = {actual:g} m")
    for run in runs:
        label = run_label(run)
        print(f"{run['case_temperature']} K — {label}: {run['path']}")
    quantities = {
        "temperature": ("Temperature", "K"),
        "pressure": ("Pressure", "Pa"),
        "density": ("Number density", "m⁻³"),
        "speed": ("In-plane speed", "m/s"),
    }
    for quantity, (title, unit) in quantities.items():
        fig, axes = plt.subplots(1, len(COMPARISON_CASES), figsize=(14, 5),
                                 sharex=True, squeeze=False)
        for ax, temperature in zip(axes[0], COMPARISON_CASES):
            for run, (coordinates, values, _) in zip(runs, profiles):
                if run["case_temperature"] != temperature:
                    continue
                reference = run.get("reference", False)
                vibration = run["metadata"].get("vibration", {}).get("enabled", False)
                color = "tab:blue" if vibration else "tab:green"
                style = "-" if vibration else "-."
                if reference:
                    color, style = "tab:orange", "--"
                ax.plot(coordinates, values[quantity], label=run_label(run),
                        color=color, linestyle=style)
            ax.set_xlabel(f"{axis} [m]")
            ax.set_ylabel(f"{title} [{unit}]")
            ax.set_title(f"Freestream temperature: {temperature} K")
            ax.grid(alpha=0.3)
            ax.legend()
        fig.suptitle(f"{title} comparison at {fixed_axis} = {actual:.3f} m")
        fig.tight_layout()
        save_figure(fig, OUTPUT_DIRECTORY, f"compare_{quantity}_along_{axis}_{fixed_axis}_{actual:.3f}")


if __name__ == "__main__":
    main()
