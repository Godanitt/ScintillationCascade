"""Batch predictions (ROOT + summary.csv) and the standard figures of a model.

Inputs of a mixture live in ``data/<mixture>/``:
  secondary/<detector>_<pressure>/*.root   Garfield series (figures vs concentration)
  secondary/comparations/*.root            Garfield files at the experimental conditions
  primary/*.txt                            Degrad files
Outputs mirror them in ``output/predictions/<model>/`` (inputs elsewhere go to ``custom/``).
"""

from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd

from . import figures, rootio
from .model import load_model
from .paths import DATA, PREDICTIONS
from .prediction import interpolate, predict
from .readers import READERS

SERIES_RE = re.compile(r"^(?P<detector>[a-z]+)_(?P<pressure>\d+(?:\.\d+)?(?:mbar|bar))$")
IR_MIN_NM = 600.0                  # Ar atomic lines above this are IR
PRIMARY_LOW_PCT = 0.001            # near-pure end of the primary curves (below the lowest Degrad file)
PRIMARY_MOSAIC_PCT = [0.001, 0.1, 0.2, 0.5, 1, 2, 5, 10, 15, 20, 50, 80, 100]
SECONDARY_SPECTRA_NM = [(100, 1000), (200, 1000)]
PRIMARY_SPECTRA_NM = (200, 1200)


def mixture_dir(model):
    return DATA / model.mixture.get("data", model.name.split("/")[0])


def output_dir(model, output=None):
    return Path(output) if output else PREDICTIONS / model.name


def output_path(model, source, output=None):
    """``data/<mixture>/<sub>/<name>.<ext>`` -> ``<output>/<sub>/<name>.root``; else ``custom/``."""
    source = Path(source).resolve()
    base = mixture_dir(model).resolve()
    relative = source.relative_to(base) if source.is_relative_to(base) else Path("custom") / source.name
    return output_dir(model, output) / relative.with_suffix(".root")


def collect(inputs):
    """Files to predict: explicit files, every input inside directories (recursive)."""
    paths = []
    for item in map(Path, inputs):
        if item.is_dir():
            paths += sorted(p for p in item.rglob("*") if p.suffix.lower() in READERS)
        elif item.exists():
            paths.append(item)
        else:
            raise FileNotFoundError(item)
    return paths


def default_inputs(model):
    folder = mixture_dir(model)
    return [folder / "secondary", folder / "primary"]


def predict_files(paths, model, output=None, verbose=True):
    """Predict every file, write one ROOT each and a summary.csv per output directory."""
    model = load_model(model)
    rows, predictions = {}, []
    for path in paths:
        try:
            prediction = predict(path, model)
        except Exception as error:  # one bad file must not stop a batch
            warnings.warn(f"Skipping {path}: {error}", stacklevel=2)
            continue
        target = output_path(model, path, output)
        rootio.write(prediction, target)
        rows.setdefault(target.parent, []).append(prediction.summary())
        predictions.append(prediction)
        if verbose:
            windows = prediction.windows().set_index("name")["yield"]
            shown = "  ".join(f"{name} {value:.4g}" for name, value in windows.items())
            print(f"{Path(path).name}: {prediction.summary()['total']:.4g} photons/{prediction.unit}  [{shown}]")
            print(f"  -> {target}")
    for folder, table in rows.items():
        pd.DataFrame(table).sort_values(["additive_pct", "file"]).to_csv(folder / "summary.csv", index=False)
    return predictions


# ------------------------------------------------------------------ figures
def figure_row(prediction):
    """Window total, additive channel inside the window (+ its directly excited part), base gas."""
    model, lines = prediction.model, prediction.lines
    settings = model.figures
    window = model.window_mask(settings["window"])
    additive = window & lines.channel.eq(settings["additive_channel"])
    total = lines.loc[window, "yield"].sum()
    direct = f"yield_{settings['direct_origin']}"
    return {"x": prediction.additive_pct, "total": total, "additive": lines.loc[additive, "yield"].sum(),
            "additive_direct": lines.loc[additive, direct].sum(), "base": total - lines.loc[additive, "yield"].sum()}


def ir_row(prediction):
    """All base-gas IR lines, those inside 600-800 nm and those above 800 nm."""
    lines = prediction.lines
    ir = lines[lines.band.eq("atomic_line") & lines.centre_nm.gt(IR_MIN_NM)]
    window = ir.centre_nm.le(800.0)
    return {"IR": ir["yield"].sum(), "IR_window": ir.loc[window, "yield"].sum(),
            "IR_beyond": ir.loc[~window, "yield"].sum()}


def _labels(model):
    settings = model.figures
    window = model.windows[settings["window"]]
    return {"gas": model.mixture["additive"].replace("4", "$_4$").replace("2", "$_2$"),
            "window": window.get("label", f"Total {window['min_nm']:g}–{window['max_nm']:g} nm"),
            "additive": settings.get("additive_label", settings["additive_channel"]),
            "direct": settings.get("direct_label", settings["direct_origin"]),
            "base": settings.get("base_label", model.mixture["base"])}


def _shape_notes(model):
    notes = []
    for band, shape in model.shapes.items():
        sigma = shape.get("sigma_nm", shape.get("fwhm_nm", np.nan) / 2.3548200450309493)
        centre = f"{shape['centre_nm']:g}, " if "centre_nm" in shape else ""
        notes.append(f"{band}: G({centre}σ={sigma:.3g} nm)")
    return "\n".join(notes)


def load_series(model):
    """``{pressure label: [Prediction, ...]}`` per detector, for every secondary series folder."""
    series = {}
    root = mixture_dir(model) / "secondary"
    for folder in sorted(root.iterdir()) if root.exists() else []:
        match = SERIES_RE.match(folder.name)
        if folder.is_dir() and match:
            series.setdefault(match["detector"], {})[match["pressure"]] = [
                predict(path, model) for path in sorted(folder.glob("*.root"))]
    return series


def _grid(series, n_points):
    x = np.log10([p.additive_pct for p in series])
    return np.minimum(10 ** np.linspace(x.min(), x.max(), n_points), 100.0)


def secondary_figures(model, output=None, n_points=200):
    """Per detector: yield vs concentration (3 pressures) and spectra mosaics."""
    model = load_model(model)
    folder = output_dir(model, output) / "figures" / "secondary"
    labels, written = _labels(model), []
    for detector, by_pressure in load_series(model).items():
        points, curves = [], []
        for label, series in by_pressure.items():
            meta = {"series": label, "pressure_bar": series[0].conditions["pressure_bar"]}
            points += [{**meta, "file": p.name, **figure_row(p)} for p in series]
            curves += [{**meta, **figure_row(interpolate(series, x))} for x in _grid(series, n_points)]
        points, curves = pd.DataFrame(points), pd.DataFrame(curves)
        target = folder / detector
        target.mkdir(parents=True, exist_ok=True)
        points.to_csv(target / f"yields_points_{detector}.csv", index=False)
        curves.to_csv(target / f"yields_curves_{detector}.csv", index=False)
        title = f"{detector.upper()} — {model.mixture['base']}/{model.mixture['additive']} secondary scintillation, {model.name}"
        figures.plot_yields(points, curves, target / f"scintillation_{detector}.pdf", title=title, labels=labels,
                            per="avalanche electron", source_label="Garfield file",
                            curve_label="interpolated populations\n+ cascade")

        def spectrum_at(label, x, grid):
            series = by_pressure[label]
            exact = [p for p in series if np.isclose(p.additive_pct, x)]
            if exact:
                return exact[0].density(grid), True
            low, high = min(p.additive_pct for p in series), max(p.additive_pct for p in series)
            return (interpolate(series, x).density(grid), False) if low <= x <= high else None

        for low, high in SECONDARY_SPECTRA_NM:
            figures.plot_spectra(points, spectrum_at, target / f"spectra_{low}-{high}nm_{detector}.pdf",
                                 title=f"{detector.upper()}, {model.name}", notes=_shape_notes(model),
                                 gas=labels["gas"], interpolated_label="interpolated populations\n+ cascade (no file)",
                                 wavelength_range=(low, high), per="avalanche electron (÷ gain·n$_{pe}$)",
                                 per_unit=r"e$^{-1}$", source_label="Garfield file")
        written.append(target)
    return written


def primary_figures(model, output=None, n_points=200):
    """Primary (Degrad) yields per MeV vs concentration, Ar IR yield and spectra mosaic."""
    model = load_model(model)
    paths = sorted((mixture_dir(model) / "primary").glob("*.txt"))
    if not paths:
        return []
    series = sorted((predict(path, model) for path in paths), key=lambda p: p.additive_pct)
    first = series[0]
    label = f"{first.conditions['pressure_bar']:.3g}bar"
    meta = {"series": label, "pressure_bar": first.conditions["pressure_bar"]}
    anchor = series[0].additive_pct
    estimate = interpolate(series, PRIMARY_LOW_PCT, extend_below=True)
    grid = _grid(series, n_points)
    near_pure = np.geomspace(PRIMARY_LOW_PCT, anchor, 80)
    rows = [(p, False) for p in series] + [(estimate, True)]
    points = pd.DataFrame([{**meta, "file": p.name, "estimate": flag, **figure_row(p), **ir_row(p)} for p, flag in rows])
    curve_predictions = [(interpolate(series, x), False) for x in grid]
    curve_predictions += [(interpolate(series, x, extend_below=True), True) for x in near_pure]
    curves = pd.DataFrame([{**meta, "extrapolated": flag, **figure_row(p), **ir_row(p)} for p, flag in curve_predictions])

    folder = output_dir(model, output) / "figures" / "primary"
    folder.mkdir(parents=True, exist_ok=True)
    points.to_csv(folder / "yields_points_primary.csv", index=False)
    curves.to_csv(folder / "yields_curves_primary.csv", index=False)
    labels = _labels(model)
    energy_keV = 1e3 * first.conditions["energy_MeV"]
    title = f"Primary ({energy_keV:g} keV, Degrad), {model.name}"
    extension = f"near-pure estimate (< {anchor:g}% {model.mixture['additive']})"
    common = dict(xlim=(PRIMARY_LOW_PCT, 115), extension_label=extension, estimate_label=f"{PRIMARY_LOW_PCT:g}% endpoint estimate")
    figures.plot_yields(points, curves, folder / "scintillation_primary.pdf", title=title, labels=labels, per="MeV",
                        source_label="Degrad file", curve_label="interpolated populations\n+ cascade", **common)
    ir = pd.concat([p.lines for p in series])
    ir = ir[ir.band.eq("atomic_line") & ir.centre_nm.gt(IR_MIN_NM)].centre_nm
    figures.plot_ir_yield(points, curves, folder / "scintillation_IR_primary.pdf", title=f"Ar IR yield, {title}",
                          ir_range_nm=(ir.min(), ir.max()), labels=labels, **common)

    panels = pd.DataFrame({**meta, "x": PRIMARY_MOSAIC_PCT})

    def spectrum_at(_, x, grid):
        exact = [p for p in series if np.isclose(p.additive_pct, x)]
        if exact:
            return exact[0].density(grid), True
        return interpolate(series, x, extend_below=True).density(grid), False

    notes = (f"Degrad {energy_keV:g} keV primaries, {first.conditions['pressure_bar']:.3g} bar, "
             f"{first.conditions['temperature_K'] - 273.15:g} °C\n" + _shape_notes(model))
    low, high = PRIMARY_SPECTRA_NM
    figures.plot_spectra(panels, spectrum_at, folder / f"spectra_{low}-{high}nm_primary.pdf", title=title, notes=notes,
                         gas=labels["gas"], wavelength_range=PRIMARY_SPECTRA_NM, per="MeV", per_unit=r"MeV$^{-1}$",
                         source_label="Degrad file",
                         interpolated_label=f"interpolated; below {anchor:g}% Ar populations fixed\nat the {anchor:g}% Degrad point")
    return [folder]
