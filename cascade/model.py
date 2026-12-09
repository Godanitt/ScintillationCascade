"""A cascade model = one folder ``models/<mixture>/<version>/`` with a ``model.toml``.

model.toml declares the reaction tables, how input levels become initial states
(``[[populations]]``), the photon ``[channels]`` and ``[windows]`` reported in the outputs, and
the display ``[shapes]`` of the spectrum. See models/README.md.
"""

from fnmatch import fnmatch
from functools import lru_cache
from pathlib import Path
import tomllib

import numpy as np
import pandas as pd

from .levels import PopulationRule, assign
from .network import CascadeModel
from .paths import MODELS
from .reactions import ReactionDatabase

DEFAULT = "ArCF4/v1"
FWHM_TO_SIGMA = 1 / (2 * np.sqrt(2 * np.log(2)))
CHANNEL_KEYS = {"label", "bands", "sources", "min_nm", "max_nm"}
WINDOW_KEYS = {"label", "bands", "min_nm", "max_nm", "lines_nm", "tolerance_nm"}


def available_models():
    return sorted(path.parent.relative_to(MODELS).as_posix() for path in MODELS.glob("*/*/model.toml"))


@lru_cache(maxsize=None)
def load_model(name=DEFAULT):
    return name if isinstance(name, Model) else Model(name)


def _check_keys(kind, name, spec, allowed):
    unknown = set(spec) - allowed
    if unknown:
        raise ValueError(f"{kind} {name!r}: unknown keys {sorted(unknown)} (allowed: {sorted(allowed)})")


def _match_any(value, patterns):
    return any(fnmatch(str(value), pattern) for pattern in patterns)


class Model:
    def __init__(self, name=DEFAULT):
        folder = Path(name) if Path(name).is_dir() else MODELS / name
        if not (folder / "model.toml").exists():
            raise FileNotFoundError(f"No model.toml in {folder}; available models: {available_models()}")
        self.folder = folder.resolve()
        self.config = tomllib.loads((folder / "model.toml").read_text())
        default_name = self.folder.relative_to(MODELS).as_posix() if self.folder.is_relative_to(MODELS) else folder.name
        self.name = self.config.get("name", default_name)
        self.description = self.config.get("description", "").strip()
        self.database = ReactionDatabase([folder / path for path in self.config["reactions"]],
                                         folder / self.config["spectroscopy"])
        self.rules = [PopulationRule(**rule) for rule in self.config["populations"]]
        self.defaults = self.config.get("defaults", {})
        self.mixture = self.config.get("mixture", {})
        self.channels = self.config.get("channels", {})
        self.windows = self.config.get("windows", {})
        self.shapes = self.config.get("shapes", {})
        self.figures = self.config.get("figures", {})
        for name, spec in self.channels.items():
            _check_keys("Channel", name, spec, CHANNEL_KEYS)
        for name, spec in self.windows.items():
            _check_keys("Window", name, spec, WINDOW_KEYS)
        self.emissions = self._emissions()
        self._networks = {}

    def __repr__(self):
        return f"Model({self.name!r})"

    @property
    def origins(self):
        return [rule.name for rule in self.rules]

    def rule(self, origin):
        return next(rule for rule in self.rules if rule.name == origin)

    def _emissions(self):
        """Emitting reactions with their channel, display centre and width."""
        rows = self.database.reactions[self.database.reactions.photon.eq(1)]
        table = rows[["source", "final", "process", "band", "wavelength_nm"]].copy()
        channels = []
        for reaction_id, row in table.iterrows():
            matches = [name for name, spec in self.channels.items() if self._selects(spec, row)]
            if len(matches) != 1:
                raise ValueError(
                    f"Model {self.name}: emitting reaction {reaction_id} ({row.source} -> {row.final}, band "
                    f"{row.band!r}) is in channels {matches}; every emission must be in exactly one channel")
            channels.append(matches[0])
        table["channel"] = channels
        shapes = table.band.map(lambda band: self.shapes.get(band, {}))
        centre = shapes.map(lambda shape: shape.get("centre_nm", np.nan))
        table["centre_nm"] = table.wavelength_nm.fillna(centre).astype(float)
        table["sigma_nm"] = shapes.map(
            lambda shape: shape.get("sigma_nm", shape.get("fwhm_nm", np.nan) * FWHM_TO_SIGMA)).astype(float)
        return table

    @staticmethod
    def _selects(spec, row):
        wavelength = row.wavelength_nm
        if "bands" in spec and not _match_any(row.band, spec["bands"]):
            return False
        if "sources" in spec and not _match_any(row.source, spec["sources"]):
            return False
        if "min_nm" in spec and not wavelength >= spec["min_nm"]:
            return False
        if "max_nm" in spec and not wavelength <= spec["max_nm"]:
            return False
        return True

    def window_mask(self, name):
        """Emissions inside window ``name``, by their (centre) wavelength; inclusive limits."""
        spec, lines = self.windows[name], self.emissions
        mask = pd.Series(True, index=lines.index)
        if "bands" in spec:
            mask &= lines.band.map(lambda band: _match_any(band, spec["bands"]))
        if "lines_nm" in spec:
            centres = np.asarray(spec["lines_nm"], dtype=float)
            distance = np.abs(lines.centre_nm.to_numpy()[:, None] - centres[None, :])
            mask &= (distance <= spec.get("tolerance_nm", 0.0)).any(axis=1)
        if "min_nm" in spec:
            mask &= lines.centre_nm.ge(spec["min_nm"])
        if "max_nm" in spec:
            mask &= lines.centre_nm.le(spec["max_nm"])
        return mask

    def network(self, gases, pressure_bar, temperature_K, gap_mm):
        key = (tuple(sorted(gases.items())), float(pressure_bar), float(temperature_K), float(gap_mm))
        if key not in self._networks:
            if len(self._networks) > 2048:
                self._networks.clear()
            self._networks[key] = CascadeModel(self.database, gases, pressure_bar, temperature_K, gap_mm * 1e-3)
        return self._networks[key]

    def populations(self, levels):
        """``({origin: {state: count}}, audit)`` from an input level table."""
        return assign(levels, self.rules)

    def expected_photons(self, populations, conditions):
        """Expected photons of every emission, one column per origin (exact branching expectation)."""
        network = self.network(conditions["gases"], conditions["pressure_bar"],
                               conditions["temperature_K"], conditions["gap_mm"])
        per_state = network.reaction_expectations()[self.emissions.index]
        out = pd.DataFrame(index=self.emissions.index)
        for origin in self.origins:
            photons = np.zeros(len(out))
            for state, count in populations.get(origin, {}).items():
                if state not in per_state.index:
                    raise ValueError(f"Model {self.name}: initial state {state!r} has no reactions")
                photons += count * per_state.loc[state].to_numpy()
            out[origin] = photons
        return out
