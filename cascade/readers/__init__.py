"""Input readers. Every reader returns ``(levels, conditions)``:

* ``levels``: one row per excitation/ionisation level with gas, state_name, energy_eV, count.
* ``conditions``: gases (mole fractions), pressure_bar, temperature_K and the normalisation
  (n_electrons for avalanches, energy_MeV for primaries), plus anything else the file provides.
"""

from pathlib import Path

from .degrad import read_degrad
from .garfield import read_garfield

READERS = {".root": ("secondary", read_garfield), ".txt": ("primary", read_degrad)}


def read_input(path):
    """``(kind, levels, conditions)``: Garfield .root -> secondary, Degrad .txt -> primary."""
    suffix = Path(path).suffix.lower()
    if suffix not in READERS:
        raise ValueError(f"{path}: unknown input type (expected {', '.join(READERS)})")
    kind, reader = READERS[suffix]
    levels, conditions = reader(path)
    return kind, levels, conditions
