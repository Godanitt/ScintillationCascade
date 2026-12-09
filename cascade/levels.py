"""Input excitation levels (Garfield/Degrad) -> initial cascade states, through a model's rules.

A rule (one ``[[populations]]`` entry of model.toml) selects levels of one ``gas`` and gives them
a cascade ``state``:

* ``rule = "argon"``: built-in Paschen mapping (``ar_state``).
* ``contains = "TEXT"`` (+ optional ``min_eV``/``max_eV``, half-open ``[min, max)``): every
  matching level goes to ``state``.

The rule ``name`` labels where photons come from (``yield_<name>`` columns of the outputs).
"""

import re

import numpy as np
import pandas as pd

HL_THRESHOLD_EV = 13.4801  # above Ar 2p1
# J=1 levels above 2p1 taken out of Stankov's lumped hl (Garfield/Degrad Paschen token -> state).
# Racah: 3d[1/2]1, 5s[3/2]1, 3d[3/2]1, 5s'[1/2]1, 3d'[3/2]1 (Ballou, Lin & Fajen, PRA 8, 1797, Table V).
RESOLVED_HL = {"3D5": "3d5", "2S4": "2s4", "3D2": "3d2", "2S2": "2s2", "3S1!": "3s1'"}
# "3S1!" must not match 3S1!!, 3S1!!! or 3S1!!!! (Degrad prints "3S1!!!!J=2" without a space).
AR_LEVEL_RE = re.compile(r"\bEXC\s+(1S[2-5]|2P(?:10|[1-9])|3D5|2S4|3D2|2S2|3S1!)(?![!\w])")
EXCITATION_RE = re.compile(r"\s*EXC\s")


def ar_state(name, energy_eV):
    """Cascade state of one Garfield/Degrad Ar excitation level, or None.

    1s2-1s5, 2p1-2p10 and the RESOLVED_HL levels keep their own state; any other EXC level
    above 2p1 goes to Stankov's lumped Ar_hl; anything else is not a cascade state.
    """
    name = str(name)
    if not EXCITATION_RE.match(name):
        return None
    match = AR_LEVEL_RE.search(name)
    if match:
        return "Ar_" + RESOLVED_HL.get(match[1], match[1].lower())
    return "Ar_hl" if energy_eV > HL_THRESHOLD_EV else None


BUILTIN = {"argon": ar_state}


def _collapse(text):
    return re.sub(r"\s+", " ", str(text)).strip().lower()


class PopulationRule:
    def __init__(self, name, gas, rule=None, state=None, contains=None, min_eV=-np.inf, max_eV=np.inf):
        if (rule is None) == (contains is None) or (contains is not None and state is None):
            raise ValueError(f"Population rule {name!r}: give either 'rule' or 'contains' + 'state'")
        if rule is not None and rule not in BUILTIN:
            raise ValueError(f"Population rule {name!r}: unknown built-in rule {rule!r} ({sorted(BUILTIN)})")
        self.name, self.gas, self.rule, self.state = name, gas, rule, state
        self.contains, self.min_eV, self.max_eV = contains, float(min_eV), float(max_eV)

    def __call__(self, gas, name, energy_eV):
        if gas != self.gas:
            return None
        if self.rule is not None:
            return BUILTIN[self.rule](name, energy_eV)
        inside = self.min_eV <= energy_eV < self.max_eV
        return self.state if _collapse(self.contains) in _collapse(name) and inside else None


def assign(levels, rules):
    """Populations per rule: ``{rule name: {state: count}}``, plus the per-level audit.

    ``levels`` needs columns gas, state_name, energy_eV, count. The first matching rule wins.
    A populated excitation of a gas with a built-in rule that maps to no state is an error.
    """
    audit = levels.copy()
    audit["state"], audit["origin"] = "", ""
    for index, row in audit.iterrows():
        for rule in rules:
            state = rule(row.gas, row.state_name, row.energy_eV)
            if state:
                audit.loc[index, ["state", "origin"]] = [state, rule.name]
                break
    builtin_gases = {rule.gas for rule in rules if rule.rule}
    unknown = audit[audit.gas.isin(builtin_gases) & audit.state.eq("") & audit["count"].gt(0)
                    & audit.state_name.map(lambda name: bool(EXCITATION_RE.match(str(name))))]
    if len(unknown):
        raise ValueError(f"Unidentified populated excitation levels:\n{unknown.to_string(index=False)}")
    populations = {rule.name: {} for rule in rules}
    selected = audit[audit.state.ne("")]
    if not np.isfinite(selected["count"].to_numpy(float)).all():
        raise ValueError(f"Nonfinite population in levels:\n{selected[~np.isfinite(selected['count'])]}")
    for (origin, state), count in selected.groupby(["origin", "state"], sort=False)["count"].sum().items():
        populations[origin][state] = float(count)
    return populations, audit


def total(populations):
    """``{origin: {state: n}}`` -> ``{state: n}``."""
    out = {}
    for states in populations.values():
        for state, count in states.items():
            out[state] = out.get(state, 0.0) + count
    return out


def as_frame(populations):
    rows = [(origin, state, count) for origin, states in populations.items() for state, count in states.items()]
    return pd.DataFrame(rows, columns=["origin", "state", "count"])
