"""Figures with a fixed layout, so models and versions are directly comparable.

Yield tables (``points`` = one row per file, ``curves`` = interpolated) need: series, pressure_bar,
x (additive %), total (window yield), additive (additive channel inside the window),
additive_direct (its part started by electron impact on the additive) and base (rest of window).
Optional booleans: ``estimate`` (points drawn as triangles), ``extrapolated`` (dashed curves).
"""

import logging

import matplotlib

matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)  # font timestamps warnings when embedding in PDF
import matplotlib.pyplot as plt
import numpy as np

# Validated categorical slots 1-3 (all-pairs safe); fixed per pressure rank.
COLORS = ["#2a78d6", "#eb6834", "#1baf7a"]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
MARKER = dict(ms=4.5, mec="white", mew=0.8, ls="none")

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.linewidth": 2, "pdf.fonttype": 42,
})


def pressure_text(label):
    return label.replace("mbar", " mbar").replace("bar", " bar").replace("m bar", "mbar")


def series_of(table):
    """Pressure labels ordered by pressure."""
    return list(table.drop_duplicates("series").sort_values("pressure_bar").series)


def _split(table, column):
    flag = table[column].astype(bool) if column in table else np.zeros(len(table), bool)
    return table[~flag], table[flag]


def _extra_legend(handles, labels, extension_label, estimate_label):
    if extension_label:
        handles.append(plt.Line2D([], [], color=MUTED, ls="--"))
        labels.append(extension_label)
    if estimate_label:
        handles.append(plt.Line2D([], [], color=MUTED, marker="^", ls="none", ms=5))
        labels.append(estimate_label)


def plot_yields(points, curves, path, *, title, labels, per, source_label, curve_label, xlim=(0.08, 115),
                extension_label=None, estimate_label=None):
    """Three panels vs additive %: window total, additive channel (dashed: e- impact part), base gas."""
    fig, (total, additive, base) = plt.subplots(1, 3, figsize=(14, 4.2), layout="constrained", sharex=True)
    for color, label in zip(COLORS, series_of(points)):
        rows, estimate = _split(points[points.series == label].sort_values("x"), "estimate")
        curve, extension = _split(curves[curves.series == label].sort_values("x"), "extrapolated")
        total.plot(curve.x, curve.total, "-", color=color, label=pressure_text(label))
        additive.plot(curve.x, curve.additive, "-", color=color)
        additive.plot(curve.x, curve.additive_direct, "--", color=color, lw=1.4)
        base.plot(curve.x, curve.base, "-", color=color)
        for ax, column in ((total, "total"), (additive, "additive"), (base, "base")):
            ax.plot(rows.x, rows[column], "o", color=color, **MARKER)
            if not extension.empty:
                ax.plot(extension.x, extension[column], "--", color=color)
            if not estimate.empty:
                ax.plot(estimate.x, estimate[column], "^", color=color, **MARKER)
    total.set(title=labels["window"], ylabel=f"Photons per {per}")
    additive.set(title=labels["additive"])
    base.set(title=labels["base"])
    for ax in (total, additive, base):
        ax.set(xscale="log", xlabel=f"{labels['gas']} concentration (%)", xlim=xlim)
        ax.set_ylim(bottom=0)
    handles, names = total.get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=MUTED, marker="o", ls="none", ms=4.5), plt.Line2D([], [], color=MUTED)]
    names += [source_label, curve_label]
    _extra_legend(handles, names, extension_label, estimate_label)
    total.legend(handles, names, title="Pressure", fontsize=8)
    additive.legend([plt.Line2D([], [], color=MUTED), plt.Line2D([], [], color=MUTED, ls="--", lw=1.4)],
                    ["all", labels["direct"]], fontsize=7.5)
    fig.suptitle(title, color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)


def plot_ir_yield(points, curves, path, *, title, ir_range_nm, labels, per="MeV", source_label="Degrad file",
                  curve_label="interpolated populations\n+ cascade", xlim=(0.08, 115),
                  extension_label=None, estimate_label=None):
    """Base-gas IR yield vs additive %, split at the 800 nm edge of the visible window.

    ``points``/``curves`` need x, IR, IR_window (600-800 nm) and IR_beyond (> 800 nm).
    """
    fig, ax = plt.subplots(figsize=(7.5, 4.6), layout="constrained")
    rows, estimates = _split(points, "estimate")
    curve, extension = _split(curves, "extrapolated")
    low, high = ir_range_nm
    series = [("IR", f"all Ar IR lines ({low:.0f}–{high:.0f} nm)"),
              ("IR_window", "Ar IR lines 600–800 nm\n(part of the 400–800 nm total)"),
              ("IR_beyond", "Ar IR lines > 800 nm")]
    for color, (column, label) in zip(COLORS, series):
        lw = 2 if column == "IR" else 1.5
        ax.plot(curve.x, curve[column], "-", color=color, lw=lw, label=label)
        ax.plot(rows.x, rows[column], "o", color=color, **MARKER)
        if not extension.empty:
            ax.plot(extension.x, extension[column], "--", color=color, lw=lw)
        if not estimates.empty:
            ax.plot(estimates.x, estimates[column], "^", color=color, **MARKER)
    ax.set(xscale="log", xlabel=f"{labels['gas']} concentration (%)", ylabel=f"Photons per {per}", xlim=xlim)
    ax.set_ylim(bottom=0)
    handles, names = ax.get_legend_handles_labels()
    handles += [plt.Line2D([], [], color=MUTED, marker="o", ls="none", ms=4.5), plt.Line2D([], [], color=MUTED)]
    names += [source_label, curve_label]
    _extra_legend(handles, names, extension_label, estimate_label)
    ax.legend(handles, names, fontsize=8)
    fig.suptitle(title, color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)


def plot_spectra(panels, spectrum_at, path, *, title, notes, gas, interpolated_label, wavelength_range,
                 per, per_unit, source_label, others_label=None):
    """Mosaic: one subplot per concentration, one curve per series (pressure).

    ``panels``: rows with series, pressure_bar and x. ``spectrum_at(series, x, grid)`` returns
    ``(curve, simulated)`` or ``(curve, simulated, other)``; non-simulated curves are dashed and an
    optional ``other`` curve (e.g. another model) is drawn dotted.
    """
    series = series_of(panels)
    concentrations = sorted(panels.x.unique())
    ncols = 4
    nrows = int(np.ceil((len(concentrations) + 1) / ncols))
    low, high = wavelength_range
    grid = np.linspace(low, high, 5 * (high - low) + 1)  # 0.2 nm step
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 2.9 * nrows), layout="constrained")
    axes = axes.ravel()
    for ax, x in zip(axes, concentrations):
        for color, label in zip(COLORS, series):
            result = spectrum_at(label, x, grid)
            if result is None:
                continue
            curve, simulated, *other = result
            ax.fill_between(grid, curve, color=color, alpha=0.12 if simulated else 0.05, lw=0)
            ax.plot(grid, curve, color=color, lw=1.2, ls="-" if simulated else "--", label=pressure_text(label))
            if other and other[0] is not None:
                ax.plot(grid, other[0], color=color, lw=1.1, ls=":")
        name = f"pure {gas}" if np.isclose(x, 100) else f"{100 - x:g}/{x:g} % {gas}"
        ax.set_title(name, fontsize=9, color=INK)
        ax.set_ylim(bottom=0)
        ax.set_xlim(low, high)
    for ax in axes[len(concentrations):]:
        ax.axis("off")
    legend_ax = axes[len(concentrations)]
    handles = [plt.Line2D([], [], color=color, lw=1.6) for color in COLORS[:len(series)]]
    labels = [pressure_text(label) for label in series]
    handles.append(plt.Line2D([], [], color=MUTED, lw=1.2))
    labels.append(source_label)
    if interpolated_label:
        handles.append(plt.Line2D([], [], color=MUTED, lw=1.2, ls="--"))
        labels.append(interpolated_label)
    if others_label:
        handles.append(plt.Line2D([], [], color=MUTED, lw=1.1, ls=":"))
        labels.append(others_label)
    legend_ax.legend(handles, labels, title="Pressure", loc="upper left", fontsize=8)
    legend_ax.text(0, 0.30, notes, transform=legend_ax.transAxes, va="top", color=MUTED, fontsize=8)
    for ax in axes[::ncols]:
        ax.set_ylabel(rf"$dN_\gamma/d\lambda$ (ph nm$^{{-1}}$ {per_unit})")
    for ax in axes[max(0, len(concentrations) - ncols):len(concentrations)]:
        ax.set_xlabel("Wavelength (nm)")
    fig.suptitle(f"{title} — emission spectra {low:g}–{high:g} nm per {per}", color=INK, fontsize=11)
    fig.savefig(path)
    plt.close(fig)
