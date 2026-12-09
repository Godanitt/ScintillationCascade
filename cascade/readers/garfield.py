"""Garfield++ ROOT files: ``hLevels`` histogram (any gas mixture) and run conditions.

Only per-gas catalogues are needed: ``<levels_dir>/<Gas>_level_data.csv``.

Association rule (bin -> real level):
  * Bin i (edges [i, i+1)) is global level i of the Magboltz medium.
  * The mixture catalogue is the concatenation of the per-gas catalogues in
    SetComposition order; components with fraction 0 do not exist in the medium.
  * global_level = offset(g_k) + local_level, offset(g_k) = sum_{j<k} n_levels(g_j).
  * The number of bins must equal the total catalogue size, otherwise the
    catalogue comes from a different Garfield/Magboltz version, the gas order
    was misread, or an alias is wrong. No hand-made offsets are applied.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import uproot

from ..paths import LEVELS as LEVELS_DIR

# Label in ROOT metadata / file name  ->  canonical name (= catalogue prefix)
GAS_ALIASES = {
    "ar": "Ar", "argon": "Ar",
    "he": "He", "helium": "He",
    "ne": "Ne", "neon": "Ne",
    "xe": "Xe", "xenon": "Xe",
    "kr": "Kr", "krypton": "Kr",
    "cf4": "CF4",
    "n2": "N2", "nitrogen": "N2",
    "co2": "CO2",
    "ch4": "CH4", "methane": "CH4",
    "ic4h10": "iC4H10", "iso": "iC4H10", "isobutane": "iC4H10",
}

# (tree name, fraction branch pattern); first one found wins.
GAS_TREES = (("gasData", "composition{}_pct"), ("dataOfGas", "composition{}"))


def canonical_gas(name: str) -> str:
    key = str(name).strip().lower()
    if key not in GAS_ALIASES:
        raise KeyError(f"Unknown gas {name!r}: add it to GAS_ALIASES")
    return GAS_ALIASES[key]


def _scalar(value):
    if isinstance(value, bytes):
        return value.decode()
    return value.item() if isinstance(value, np.generic) else value


def _composition_from_filename(path: Path) -> list[tuple[str, float]]:
    """Fallback: gas1_frac1_gas2_frac2[_gas3_frac3]_<E>kVcm_..."""
    tokens = path.stem.split("_")
    pairs, i = [], 0
    while i < len(tokens) - 1:
        if tokens[i].lower() in GAS_ALIASES:
            try:
                pairs.append((tokens[i], float(tokens[i + 1])))
                i += 2
                continue
            except ValueError:
                pass
        i += 1
    return pairs


def read_gas_metadata(root_file) -> tuple[str | None, dict]:
    """Scalar branches of the single-entry gas tree (gasData or dataOfGas)."""
    for tree_name, _ in GAS_TREES:
        if tree_name in root_file:
            tree = root_file[tree_name]
            if tree.num_entries != 1:
                raise ValueError(f"Expected one {tree_name} entry, found {tree.num_entries}")
            arrays = tree.arrays(library="np")
            return tree_name, {key: _scalar(arrays[key][0]) for key in arrays}
    return None, {}


def read_composition(root_file, path: Path) -> list[tuple[str, float]]:
    """Components with fraction > 0, IN SetComposition ORDER, as (canonical gas, %)."""
    tree_name, metadata = read_gas_metadata(root_file)
    pairs: list[tuple[str, float]] = []
    if tree_name is not None:
        frac_fmt = dict(GAS_TREES)[tree_name]
        i = 1
        while f"gas{i}" in metadata and frac_fmt.format(i) in metadata:
            pairs.append((str(metadata[f"gas{i}"]), float(metadata[frac_fmt.format(i)])))
            i += 1
    if not pairs:
        pairs = _composition_from_filename(Path(path))
    active = [(canonical_gas(gas), fraction) for gas, fraction in pairs
              if str(gas).strip() and fraction > 0]
    if not active:
        raise ValueError(f"Could not determine the gas composition of {path}")
    gases = [gas for gas, _ in active]
    if len(set(gases)) != len(gases):
        raise ValueError(f"{Path(path).name}: repeated gas in composition {active}")
    return active


def load_gas_catalogue(levels_dir: str | Path, gas: str) -> pd.DataFrame:
    path = Path(levels_dir) / f"{gas}_level_data.csv"
    if not path.exists():
        raise FileNotFoundError(f"Missing level catalogue {path}; generate it with obtain_levels.cxx "
                                "using the same Garfield/Magboltz version as the simulations")
    cat = pd.read_csv(path).sort_values("level").reset_index(drop=True)
    if not np.array_equal(cat["level"].to_numpy(), np.arange(len(cat))):
        raise ValueError(f"Catalogue {gas}: levels are not contiguous from 0")
    for col in ("gas", "state_name", "type"):
        cat[col] = cat[col].astype(str).str.strip()
    if not cat["gas"].eq(gas).all():
        raise ValueError(f"Catalogue {path.name} contains rows for another gas")
    return cat.rename(columns={"level": "local_level"})


def build_mixture_catalogue(levels_dir: str | Path,
                            components: list[tuple[str, float]]) -> pd.DataFrame:
    """Mixture catalogue = concatenation of per-gas catalogues with offsets."""
    blocks, offset = [], 0
    for gas_index, (gas, fraction) in enumerate(components):
        cat = load_gas_catalogue(levels_dir, gas)
        cat.insert(0, "level", cat["local_level"] + offset)
        cat["gas_index"] = gas_index
        cat["fraction_pct"] = fraction
        blocks.append(cat)
        offset += len(cat)
    return pd.concat(blocks, ignore_index=True)


def read_hlevels(path: str | Path, levels_dir: str | Path = LEVELS_DIR,
                 hist_name: str = "hLevels") -> pd.DataFrame:
    """One row per global level with its catalogue entry and ``n_events`` from hLevels.

    Columns: level, local_level, gas, state_name, type, energy_eV, n_collisions,
    gas_index, fraction_pct, n_events. ``attrs["metadata"]`` holds the gas tree
    scalars plus source, histogram and components.
    """
    path = Path(path)
    with uproot.open(path) as f:
        if hist_name not in f:
            raise KeyError(f"{path.name}: no {hist_name} histogram")
        hist = f[hist_name]
        counts = np.asarray(hist.values(flow=False), dtype=float)
        flow = np.asarray(hist.values(flow=True), dtype=float)
        edges = hist.axis().edges()
        components = read_composition(f, path)
        tree_name, metadata = read_gas_metadata(f)
    if len(flow) == len(counts) + 2 and (flow[0] != 0 or flow[-1] != 0):
        raise ValueError(f"{path.name}: nonzero underflow/overflow; those levels cannot be identified")
    if not np.array_equal(edges, np.arange(len(counts) + 1)):
        raise ValueError(f"{path.name}: unexpected binning (bin i must be [i, i+1))")
    if not np.isfinite(counts).all() or (counts < 0).any():
        raise ValueError(f"{path.name}: {hist_name} must contain finite nonnegative counts")
    cat = build_mixture_catalogue(levels_dir, components)
    if len(cat) != len(counts):
        raise ValueError(
            f"{path.name}: {len(counts)} bins but catalogue {components} has {len(cat)} levels "
            "(different Garfield/Magboltz version, gas order, or a gas with fraction 0?)")
    cat["n_events"] = counts
    cat.attrs["metadata"] = {
        **metadata,
        "gas_tree": tree_name,
        "components": [[gas, fraction] for gas, fraction in components],
        "histogram": hist_name,
        "source": str(path.resolve()),
        "index_convention": "zero-based GetLevel indices, gas blocks in SetComposition order",
    }
    return cat


def _meta(meta, *keys):
    """First present key: the Garfield writers name the same quantity differently."""
    for key in keys:
        if key in meta:
            return float(meta[key])
    raise KeyError(f"None of {keys} in the ROOT gas metadata")


def read_garfield(path, levels_dir=LEVELS_DIR):
    """Levels (gas, state_name, type, energy_eV, count, ...) and conditions of one Garfield file.

    Conditions: gases (mole fractions), pressure_bar, temperature_K, gap_mm, n_primaries and
    n_electrons (avalanche electrons = gain x primaries: ``neTotal`` or the sum of ``nElectrons``).
    """
    levels = read_hlevels(path, levels_dir)
    meta = levels.attrs["metadata"]
    if "pressureBar" in meta or "pressure_bar" in meta:
        pressure_bar = _meta(meta, "pressureBar", "pressure_bar")
    else:  # Garfield stores ``pressure`` in Torr
        pressure_bar = _meta(meta, "pressure") * 1.01325 / 760.0
    with uproot.open(path) as root:
        tree = root["dataPerPrimaryElectron"]
        branch = "nElectrons" if "nElectrons" in tree.keys() else "ne"
        electrons = tree[branch].array(library="np")
    n_electrons = float(meta["neTotal"]) if "neTotal" in meta else float(electrons.sum())
    if n_electrons <= 0:
        raise ValueError(f"{Path(path).name}: nonpositive avalanche-electron count")
    conditions = {
        "gases": {gas: fraction / 100 for gas, fraction in meta["components"]},
        "pressure_bar": pressure_bar,
        "temperature_K": _meta(meta, "temp", "temperature_K"),
        "gap_mm": _meta(meta, "gap_mm"),
        "n_primaries": float(meta["npe"]) if "npe" in meta else float(len(electrons)),
        "n_electrons": n_electrons,
    }
    levels = levels.rename(columns={"n_events": "count"})
    return levels, conditions
