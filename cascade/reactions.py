"""Reaction tables of a cascade model; coefficients are never inferred from reference rates."""

from pathlib import Path
import re

import numpy as np
import pandas as pd

HC_EV_NM = 1239.8419843320026
REQUIRED = {"initial", "final", "coefficient", "unit", "rate_law", "process", "photon", "reference"}
EXCIMERS = {"Ar_S_high", "Ar_T_high", "Ar_S_v0", "Ar_T_v0"}


def state_name(label):
    """Bare labels (``1s5``, ``S_high``) are Ar states; other species carry a prefix (``CF3_hi``)."""
    label = str(label).strip()
    return label if "_" in label and not label.startswith(("S_", "T_")) else "Ar_" + label


def products(final):
    # Spaces around '+' distinguish product separation from ionic charge; '2*x' is a multiplicity.
    result = []
    for term in re.split(r"\s+\+\s+", str(final).strip()):
        match = re.fullmatch(r"(?:(\d+)\*)?(.+)", term)
        result.extend([state_name(match[2])] * int(match[1] or 1))
    return tuple(result)


class ReactionDatabase:
    """One or several reaction CSVs plus a table of level energies (vacuum wavenumbers).

    Optional columns ``wavelength_nm`` (vacuum) and ``band`` label emissions explicitly; otherwise
    atomic lines get their Ritz wavelength from the spectroscopy table and the rest a band name.
    """

    def __init__(self, paths, spectroscopy):
        paths = [paths] if isinstance(paths, (str, Path)) else list(paths)
        self.reactions = pd.concat([pd.read_csv(path) for path in paths], ignore_index=True).set_index("id")
        if not self.reactions.index.is_unique:
            raise ValueError("Reaction identifiers must be unique")
        if not REQUIRED.issubset(self.reactions):
            raise ValueError(f"Missing reaction columns: {REQUIRED - set(self.reactions)}")
        coefficients = self.reactions.coefficient.to_numpy(float)
        if not np.isfinite(coefficients).all() or (coefficients < 0).any():
            raise ValueError("Coefficients must be finite and nonnegative")
        if not self.reactions.photon.isin([0, 1]).all():
            raise ValueError("photon must be 0 or 1 per reaction")
        self.reactions["source"] = self.reactions.initial.map(state_name)
        self.reactions["products"] = self.reactions.final.map(products)
        self.states = list(dict.fromkeys(self.reactions.source))
        self.wavenumbers = pd.read_csv(spectroscopy).set_index("state")["wavenumber_cm-1"].to_dict()
        if "wavelength_nm" not in self.reactions:
            self.reactions["wavelength_nm"] = np.nan
        if "band" not in self.reactions:
            self.reactions["band"] = ""
        self.reactions["band"] = self.reactions["band"].fillna("").astype(object)
        for reaction_id, row in self.reactions[self.reactions.photon.eq(1)].iterrows():
            if pd.notna(row.wavelength_nm):
                if not np.isfinite(row.wavelength_nm) or row.wavelength_nm <= 0:
                    raise ValueError(f"Invalid wavelength for reaction {reaction_id}")
                wavelength, band = row.wavelength_nm, row.band or "atomic_line"
            elif row.band:
                wavelength, band = np.nan, row.band
            else:
                wavelength, band = self.emission(row)
            self.reactions.loc[reaction_id, ["wavelength_nm", "band"]] = [wavelength, band]

    def emission(self, reaction):
        if reaction.source in EXCIMERS:
            continuum = "first" if reaction.source.endswith("high") else "second"
            spin = "singlet" if "_S_" in reaction.source else "triplet"
            return np.nan, f"{spin}_{continuum}_continuum"
        if len(reaction.products) == 1:
            upper = self.wavenumbers.get(reaction.source)
            lower = self.wavenumbers.get(reaction.products[0])
            if upper is not None and lower is not None and upper > lower:
                return 1e7 / (upper - lower), "atomic_line"
        # A lumped level has no unique spectroscopic wavelength.
        return np.nan, "unresolved_" + reaction.source
