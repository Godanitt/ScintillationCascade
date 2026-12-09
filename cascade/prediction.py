"""Input file -> initial populations -> exact cascade expectation -> photons per electron / per MeV.

``predict(path)`` is the whole pipeline for one file:

* Garfield ``.root`` (``hLevels``): secondary (avalanche) scintillation, photons per avalanche
  electron (= / gain x primaries).
* Degrad ``.txt``: primary scintillation, photons per MeV deposited (and per primary event).

Yields are the exact expectation of the branching cascade, without Monte Carlo noise.
"""

from dataclasses import dataclass, field, replace
import math
from pathlib import Path

import numpy as np
import pandas as pd

from .levels import as_frame
from .model import DEFAULT, Model, load_model
from .readers import read_input

UNITS = {"secondary": "electron", "primary": "MeV"}
_erf = np.frompyfunc(math.erf, 1, 1)


@dataclass
class Prediction:
    model: Model
    source: str
    kind: str                 # "secondary" or "primary"
    conditions: dict          # gases, pressure_bar, temperature_K, gap_mm, n_electrons / energy_MeV, ...
    populations: dict         # {origin: {state: count}} in input units (raw counts)
    photons: pd.DataFrame     # expected photons per emission (index: reaction id), one column per origin
    norm: float               # divisor of the yields: n_electrons (secondary) or energy_MeV (primary)
    interpolated: bool = False
    audit: pd.DataFrame = field(default=None, repr=False)

    @property
    def unit(self):
        return UNITS[self.kind]

    @property
    def name(self):
        return Path(self.source).name

    @property
    def additive_pct(self):
        return 100 * self.conditions["gases"].get(self.model.mixture.get("additive"), 0.0)

    @property
    def lines(self):
        """One row per emission: channel, wavelength, ``yield`` and ``yield_<origin>`` per unit."""
        table = self.model.emissions.copy()
        table["yield"] = self.photons.sum(axis=1) / self.norm
        for origin in self.photons:
            table[f"yield_{origin}"] = self.photons[origin] / self.norm
        return table

    def _grouped(self, groups):
        lines = self.lines
        columns = ["yield", *(f"yield_{origin}" for origin in self.photons)]
        rows = []
        for name, label, mask, extra in groups:
            rows.append({"name": name, "label": label, **extra, **lines.loc[mask, columns].sum().to_dict()})
        return pd.DataFrame(rows)

    def channels(self):
        lines = self.model.emissions
        return self._grouped([(name, spec.get("label", name), lines.channel.eq(name), {})
                              for name, spec in self.model.channels.items()])

    def windows(self):
        groups = []
        for name, spec in self.model.windows.items():
            limits = {"min_nm": spec.get("min_nm", np.nan), "max_nm": spec.get("max_nm", np.nan)}
            groups.append((name, spec.get("label", name), self.model.window_mask(name), limits))
        return self._grouped(groups)

    def spectrum(self, edges):
        """Yield per bin (photons per unit per bin): every emission spread as a unit-area Gaussian.

        Shapes only redistribute photons in wavelength. Emissions without a centre (lumped Ar hl)
        or shape are not drawn; photons falling outside ``edges`` are not counted.
        """
        lines = self.lines.dropna(subset=["centre_nm", "sigma_nm"])
        edges = np.asarray(edges, dtype=float)
        z = (edges[None, :] - lines.centre_nm.to_numpy()[:, None]) / (np.sqrt(2) * lines.sigma_nm.to_numpy()[:, None])
        cdf = 0.5 * (1 + _erf(z).astype(float))
        return (lines["yield"].to_numpy()[:, None] * np.diff(cdf, axis=1)).sum(axis=0)

    def density(self, grid):
        """dN/dlambda at the points of ``grid`` (photons nm^-1 per unit), for plots."""
        lines = self.lines.dropna(subset=["centre_nm", "sigma_nm"])
        centre, sigma = lines.centre_nm.to_numpy()[:, None], lines.sigma_nm.to_numpy()[:, None]
        profile = np.exp(-0.5 * ((np.asarray(grid)[None, :] - centre) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))
        return (lines["yield"].to_numpy()[:, None] * profile).sum(axis=0)

    def summary(self):
        """One flat row: conditions + yields of every channel and window."""
        c = self.conditions
        row = {"file": self.name, "model": self.model.name, "kind": self.kind, "unit": f"photons/{self.unit}",
               "additive_pct": self.additive_pct, "pressure_bar": c["pressure_bar"],
               "temperature_K": c["temperature_K"], "gap_mm": c["gap_mm"]}
        for key in ("n_primaries", "n_electrons", "energy_MeV"):
            if key in c:
                row[key] = c[key]
        if "n_electrons" in c and "n_primaries" in c:
            row["gain"] = c["n_electrons"] / c["n_primaries"]
        for table in (self.channels(), self.windows()):
            row.update(zip(table.name, table["yield"]))
        row["total"] = self.photons.to_numpy().sum() / self.norm
        return row


def predict(path, model=DEFAULT):
    """Prediction for one Garfield (.root, secondary) or Degrad (.txt, primary) file."""
    model = load_model(model)
    kind, levels, conditions = read_input(path)
    conditions = {**model.defaults, **conditions}
    populations, audit = model.populations(levels)
    norm = conditions["n_electrons"] if kind == "secondary" else conditions["energy_MeV"]
    return Prediction(model, str(path), kind, conditions, populations,
                      model.expected_photons(populations, conditions), norm, audit=audit)


def populations_frame(prediction):
    frame = as_frame(prediction.populations)
    frame["per_unit"] = frame["count"] / prediction.norm
    return frame


def pchip(x, y, x_new):
    """Monotone piecewise-cubic Hermite interpolation (Fritsch-Carlson), no extrapolation."""
    x, y, x_new = (np.asarray(a, dtype=float) for a in (x, y, x_new))
    if len(x) < 2 or (np.diff(x) <= 0).any():
        raise ValueError("pchip needs >= 2 strictly increasing nodes")
    if x_new.min() < x[0] - 1e-12 or x_new.max() > x[-1] + 1e-12:
        raise ValueError("pchip does not extrapolate")
    h, delta = np.diff(x), np.diff(y) / np.diff(x)
    d = np.zeros_like(y)
    if len(x) == 2:
        d[:] = delta[0]
    else:
        for k in range(1, len(x) - 1):
            if delta[k - 1] * delta[k] > 0:
                w1, w2 = 2 * h[k] + h[k - 1], h[k] + 2 * h[k - 1]
                d[k] = (w1 + w2) / (w1 / delta[k - 1] + w2 / delta[k])
        for k, (a, b, ha, hb) in ((0, (delta[0], delta[1], h[0], h[1])),
                                  (-1, (delta[-1], delta[-2], h[-1], h[-2]))):
            end = ((2 * ha + hb) * a - ha * b) / (ha + hb)
            if np.sign(end) != np.sign(a):
                end = 0.0
            elif np.sign(a) != np.sign(b) and abs(end) > abs(3 * a):
                end = 3 * a
            d[k] = end
    i = np.clip(np.searchsorted(x, x_new, side="right") - 1, 0, len(x) - 2)
    t = (x_new - x[i]) / h[i]
    h00, h10 = (1 + 2 * t) * (1 - t) ** 2, t * (1 - t) ** 2
    h01, h11 = t ** 2 * (3 - 2 * t), t ** 2 * (t - 1)
    return h00 * y[i] + h10 * h[i] * d[i] + h01 * y[i + 1] + h11 * h[i] * d[i + 1]


def interpolate(series, additive_pct, extend_below=False):
    """Prediction at a concentration between the files of one series (same detector/pressure).

    Initial populations per unit (per avalanche electron or per MeV) are PCHIP-interpolated in
    log10(additive %) for every (origin, state); the cascade is then evaluated at the exact
    composition, so quenching is never interpolated. In pure additive there is no base gas.
    With ``extend_below``, below the lowest file the base-gas populations are held at that file
    and the additive-gas populations scale linearly with the concentration.
    """
    series = sorted(series, key=lambda p: p.additive_pct)
    first = series[0]
    model = first.model
    base, additive = model.mixture["base"], model.mixture["additive"]
    x = np.log10([p.additive_pct for p in series])
    keys = sorted({(o, s) for p in series for o, states in p.populations.items() for s in states})
    per_unit = np.array([[p.populations.get(o, {}).get(s, 0.0) / p.norm for o, s in keys] for p in series])
    pct = float(additive_pct)
    if pct < 10 ** x[0] * (1 - 1e-12):
        if not extend_below:
            raise ValueError(f"{pct}% is below the lowest file of the series ({10 ** x[0]:g}%)")
        scale = [pct / 10 ** x[0] if model.rule(o).gas == additive else 1.0 for o, _ in keys]
        values = per_unit[0] * np.array(scale)
    else:
        values = np.array([np.clip(pchip(x, per_unit[:, j], [np.log10(pct)])[0], 0, None) for j in range(len(keys))])
    pure = np.isclose(pct, 100.0)
    populations = {origin: {} for origin in model.origins}
    for (origin, state), value in zip(keys, values):
        if not (pure and model.rule(origin).gas == base):
            populations[origin][state] = float(value)
    fraction = min(pct / 100, 1.0)
    gases = {additive: 1.0} if pure else {base: 1 - fraction, additive: fraction}
    conditions = {key: first.conditions[key] for key in ("pressure_bar", "temperature_K", "gap_mm")}
    conditions["gases"] = gases
    return replace(first, source=f"interpolated_{pct:g}pct", conditions=conditions, populations=populations,
                   photons=model.expected_photons(populations, conditions), norm=1.0, interpolated=True,
                   audit=None)
