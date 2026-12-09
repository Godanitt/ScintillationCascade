"""Comparations of the cascade predictions.

* experimental: measured secondary yields (data/experimental/<mixture>.toml) vs predictions for
  the Garfield files at the experimental conditions (data/<mixture>/secondary/comparations/).
* kinetic: same Garfield files through the kinetic model of ScintillationKinetic, read from its
  prediction ROOT files (same layout as ours), vs the cascade.
"""

from pathlib import Path
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import figures, rootio
from .model import load_model
from .paths import COMPARATIONS, EXPERIMENTAL, KINETIC
from .pipeline import SERIES_RE, mixture_dir
from .prediction import predict

KINETIC_WINDOWS = ["UV_200-400nm", "VIS_400-800nm", "IR_lines"]


def _mixture(model):
    return mixture_dir(model).name


def experimental_points(config, root=EXPERIMENTAL):
    rows = []
    for channel, spec in config["channels"].items():
        for dataset in spec["datasets"]:
            scale = config["scales"][dataset["scale"]] if "scale" in dataset else 1.0
            condition = config["conditions"][dataset["condition"]]
            for point in pd.read_csv(root / dataset["file"]).itertuples(index=False):
                rows.append({"channel": channel, "window": spec["window"], "condition_key": dataset["condition"],
                             "condition": condition["label"], "source": dataset["label"], "file": dataset["file"],
                             "x": float(point.x), "raw_yield": float(point.y), "raw_sigma": float(point.yerr),
                             "scale": scale, "yield": float(point.y) * scale, "sigma": float(point.yerr) * scale})
    return pd.DataFrame(rows)


def experimental(model, output=None):
    """Measured vs predicted yields per channel (visible, UV, IR lines)."""
    model = load_model(model)
    config_path = EXPERIMENTAL / f"{_mixture(model)}.toml"
    config = tomllib.loads(config_path.read_text())
    files = sorted((mixture_dir(model) / "secondary" / "comparations").glob("*.root"))
    if not files:
        raise FileNotFoundError(f"No Garfield files in {mixture_dir(model) / 'secondary' / 'comparations'}")
    rows = []
    for path in files:
        prediction = predict(path, model)
        summary = prediction.summary()
        windows = prediction.windows().set_index("name")["yield"]
        rows.append({key: summary[key] for key in ("file", "additive_pct", "pressure_bar", "gap_mm",
                                                   "n_primaries", "n_electrons")} | windows.to_dict())
    simulations = pd.DataFrame(rows).rename(columns={"additive_pct": "x"})
    points = experimental_points(config)
    folder = Path(output) if output else COMPARATIONS / "experimental" / model.name
    folder.mkdir(parents=True, exist_ok=True)
    simulations.to_csv(folder / "predictions.csv", index=False)
    points.to_csv(folder / "experimental_points.csv", index=False)
    for channel, spec in config["channels"].items():
        fig, ax = plt.subplots(figsize=(8.2, 5.2), layout="constrained")
        for key, condition in config["conditions"].items():
            sim = simulations[np.isclose(simulations.gap_mm, condition["gap_mm"])
                              & np.isclose(simulations.pressure_bar, condition["pressure_bar"])].sort_values("x")
            sim = sim[sim[spec["window"]] > 0]
            exp = points[(points.channel == channel) & (points.condition_key == key)].sort_values("x")
            if not sim.empty:
                ax.plot(sim.x, sim[spec["window"]], ls="none", marker=condition["marker"], ms=7, mfc="white",
                        mew=1.7, color=condition["color"], label=f"{model.name} — {condition['label']}")
            if not exp.empty:
                scale = exp.scale.iloc[0]
                ax.errorbar(exp.x, exp["yield"], yerr=exp.sigma, ls="none", marker=condition["marker"], ms=6,
                            mfc=condition["color"], mec="white", mew=0.8, ecolor=condition["color"], capsize=3,
                            label=exp.source.iloc[0] + (f" (×{scale:.3g})" if scale != 1 else ""))
        ax.set(xscale="log", yscale="log", xlim=(3, 120), xlabel=r"CF$_4$ concentration (%)", ylabel=spec["ylabel"],
               title=f"{spec['title']} — {model.name}")
        ax.grid(True, which="both", color=figures.GRID, linewidth=0.6)
        ax.legend(fontsize=8, ncol=2)
        fig.savefig(folder / f"{channel}.pdf")
        plt.close(fig)
    return folder, simulations, points


def kinetic_files(model, kinetic_dir=KINETIC, kinetic_model=None):
    """Prediction ROOTs of ScintillationKinetic: <kinetic_dir>/<kinetic model>/secondary/<series>/*.root."""
    kinetic_model = kinetic_model or f"{_mixture(model)}/v1"
    root = Path(kinetic_dir) / kinetic_model / "secondary"
    if not root.exists():
        raise FileNotFoundError(
            f"No kinetic predictions in {root}. Generate them in ScintillationKinetic "
            f"(python run.py predict --model {kinetic_model}) or pass --kinetic DIR / --kinetic-model NAME.")
    return sorted(root.glob("*/*.root"))


def kinetic(model, output=None, kinetic_dir=KINETIC, kinetic_model=None):
    """Cascade vs kinetic model, for every Garfield file both have predicted."""
    model = load_model(model)
    rows, spectra = [], {}
    for path in kinetic_files(model, kinetic_dir, kinetic_model):
        series = path.parent.name
        match = SERIES_RE.match(series)
        source = mixture_dir(model) / "secondary" / series / path.name
        if not match or not source.exists():
            continue
        other = rootio.read(path)
        cascade = predict(source, model)
        windows = cascade.windows().set_index("name")["yield"]
        theirs = other["windows"].set_index("name")["yield"]
        row = {"detector": match["detector"], "series": match["pressure"], "file": path.name,
               "x": cascade.additive_pct, "pressure_bar": cascade.conditions["pressure_bar"]}
        for name in KINETIC_WINDOWS:
            row[f"cascade_{name}"] = windows.get(name, np.nan)
            row[f"kinetic_{name}"] = theirs.get(name, np.nan)
        rows.append(row)
        spectra[(match["detector"], match["pressure"], round(cascade.additive_pct, 6))] = (cascade, other["spectrum"])
    if not rows:
        raise FileNotFoundError("No kinetic prediction matches a cascade input file")
    table = pd.DataFrame(rows).sort_values(["detector", "pressure_bar", "x"])
    folder = Path(output) if output else COMPARATIONS / "kinetic" / model.name
    folder.mkdir(parents=True, exist_ok=True)
    table.to_csv(folder / "yields.csv", index=False)
    for detector, data in table.groupby("detector"):
        _plot_kinetic_yields(data, model, folder / f"yields_{detector}.pdf", detector)

        def spectrum_at(label, x, grid):
            key = (detector, label, round(x, 6))
            if key not in spectra:
                return None
            cascade, (values, edges) = spectra[key]
            centres = 0.5 * (edges[1:] + edges[:-1])
            return cascade.density(grid), True, np.interp(grid, centres, values / np.diff(edges))

        figures.plot_spectra(data, spectrum_at, folder / f"spectra_{detector}.pdf",
                             title=f"{detector.upper()}, cascade {model.name} vs kinetic model",
                             notes="solid: cascade\ndotted: kinetic model (fitted)", gas=r"CF$_4$",
                             interpolated_label="", others_label="kinetic model", wavelength_range=(200, 800),
                             per="avalanche electron", per_unit=r"e$^{-1}$", source_label=f"cascade {model.name}")
    return folder, table


def _plot_kinetic_yields(data, model, path, detector):
    titles = {"UV_200-400nm": "UV 200–400 nm", "VIS_400-800nm": "Visible 400–800 nm",
              "IR_lines": "Ar IR lines 696/727/750/763/772 nm"}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), layout="constrained", sharex=True)
    for color, label in zip(figures.COLORS, figures.series_of(data)):
        rows = data[data.series == label].sort_values("x")
        for ax, name in zip(axes, KINETIC_WINDOWS):
            ax.plot(rows.x, rows[f"cascade_{name}"], "o-", color=color, ms=4.5, mec="white",
                    label=f"{figures.pressure_text(label)}")
            ax.plot(rows.x, rows[f"kinetic_{name}"], "s--", color=color, ms=4.5, mfc="white", lw=1.4)
    for ax, name in zip(axes, KINETIC_WINDOWS):
        ax.set(xscale="log", xlabel=r"CF$_4$ concentration (%)", title=titles[name])
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel("Photons per avalanche electron")
    handles, labels = axes[0].get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=figures.MUTED, marker="o", ms=4.5),
                plt.Line2D([], [], color=figures.MUTED, marker="s", mfc="white", ls="--", ms=4.5)]
    labels += [f"cascade {model.name}", "kinetic model (fitted)"]
    axes[0].legend(handles, labels, title="Pressure", fontsize=8)
    fig.suptitle(f"{detector.upper()} — secondary yields, cascade vs kinetic model", color=figures.INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)
