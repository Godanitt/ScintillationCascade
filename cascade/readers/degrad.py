"""Degrad (.txt) outputs: per-level collision table and run conditions (primary scintillation).

Only the block that starts with ``NUMBER OF COLLISIONS PER EVENT FOR EACH GAS`` is used.
``Eventos`` is the mean number of collisions of that kind per primary event, i.e. the level's
population per primary. The model's population rules map levels to cascade states, exactly as
for Garfield files (same ``ar_state`` Paschen mapping).
"""

from pathlib import Path
import re

import numpy as np
import pandas as pd


TITLE = "NUMBER OF COLLISIONS PER EVENT FOR EACH GAS"

HEADER_RE = re.compile(
    r"^\s*(?P<gas>[A-Z0-9]+)(?:\s+\d{4})?\s+ANISOTROPIC[^\n]*\n[-]{8,}\s*",
    flags=re.M,
)

LINE_RE = re.compile(
    r"^\s*(?P<proc>.+?)"
    r"(?:\s+E(?:LEVEL|LOSS)=\s*(?P<energy>-?\d*\.?\d+(?:D[+-]?\d+)?))?"
    r"\s+(?P<value>-?\d*\.?\d+|\*+)\s*\+-\s*(?P<err>-?\d*\.?\d+)\s*%",
    flags=re.M,
)

# Composition table in the header: "      ARGON ANISOTROPIC    2014       98.0000"
COMPOSITION_RE = re.compile(r"^\s*(?P<gas>[A-Z0-9]+)\s+ANISOTROPIC\s+\d{4}\s+(?P<pct>\d+\.\d+)\s*$", flags=re.M)
GAS_NAMES = {"ARGON": "Ar", "CF4": "CF4", "NITROGEN": "N2", "XENON": "Xe"}


def read_degrad_levels(path) -> pd.DataFrame:
    """One row per line of the collision block: Gas | Proceso | Energia | Eventos | Error%."""
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    idx = text.find(TITLE)
    if idx == -1:
        raise ValueError(f"No hay bloque de colisiones en {path}")
    block = text[idx:]

    headers = list(HEADER_RE.finditer(block))
    rows = []
    for i, h in enumerate(headers):
        gas = h.group("gas")
        end = headers[i + 1].start() if i + 1 < len(headers) else len(block)
        for m in LINE_RE.finditer(block[h.end():end]):
            e, v = m.group("energy"), m.group("value")
            rows.append({
                "Gas": gas,
                "Proceso": re.sub(r"\s{2,}", " ", m.group("proc").strip()),
                "Energia": float(e.replace("D", "E")) if e else np.nan,
                "Eventos": np.nan if v.startswith("*") else float(v),
                "Error%": float(m.group("err")),
            })
    return pd.DataFrame(rows)


def read_degrad_metadata(path) -> dict:
    """Composition (fractions), pressure (bar), temperature (K) and primary energy (MeV)."""
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    head = text[:text.find(TITLE)]

    def number(pattern):
        match = re.search(pattern, head)
        if not match:
            raise ValueError(f"{pattern!r} not found in {path}")
        return float(match[1])

    gases = {GAS_NAMES[m["gas"]]: float(m["pct"]) / 100 for m in COMPOSITION_RE.finditer(head)}
    if not gases or not np.isclose(sum(gases.values()), 1.0):
        raise ValueError(f"Bad gas composition in {path}: {gases}")
    return {
        "gases": gases,
        "pressure_bar": number(r"GAS PRESSURE =\s*([\d.]+) TORR") * 1.01325 / 760,
        "temperature_K": number(r"GAS TEMPERATURE =\s*(-?[\d.]+) DEGREES CENTIGRADE") + 273.15,
        "energy_MeV": number(r"INITIAL ELECTRON OR X-RAY ENERGY =\s*([\d.]+) EV") * 1e-6,
    }


def read_degrad(path):
    """Levels (gas, state_name, energy_eV, count per primary event) and conditions of one file.

    Conditions: gases (mole fractions), pressure_bar, temperature_K, energy_MeV of the primary.
    """
    table = read_degrad_levels(path)
    levels = pd.DataFrame({
        "gas": table.Gas.map(lambda gas: GAS_NAMES.get(gas, gas)),
        "state_name": table.Proceso,
        "energy_eV": table.Energia,
        "count": table.Eventos,
    })
    return levels, read_degrad_metadata(path)
