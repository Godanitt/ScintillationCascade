"""Linear cascades in a fixed ideal-gas bath (SI units)."""

import re

import numpy as np
import pandas as pd

from .reactions import state_name

BOLTZMANN = 1.380649e-23
UNITS = {"m3/s": (1, 1.0), "m6/s": (2, 1.0), "cm3/s": (1, 1e-6), "cm6/s": (2, 1e-12)}


class CascadeModel:
    """Rates, branching ratios and exact expected outcomes of a reaction network in one gas bath.

    ``gases`` are mole fractions; densities follow the ideal gas law. Rate laws: ``A`` (s^-1),
    ``C/sqrt(d_m)`` (effective escape, sqrt(m)/s, with ``gap_m``) and ``k*n_X[*n_Y...]`` (m3/s, m6/s,
    cm3/s, cm6/s). Only arithmetic of these forms is accepted, never arbitrary expressions.
    """

    def __init__(self, database, gases=None, pressure_bar=1.0, temperature_K=300.0, gap_m=1e-3):
        gases = {"Ar": 1.0} if gases is None else dict(gases)
        values = [pressure_bar, temperature_K, gap_m, *gases.values()]
        if not np.isfinite(values).all() or min(pressure_bar, temperature_K, gap_m) <= 0:
            raise ValueError("Pressure, temperature and gap must be finite and positive")
        if not gases or min(gases.values()) < 0 or not np.isclose(sum(gases.values()), 1, rtol=0, atol=1e-12):
            raise ValueError("Gas mole fractions must be nonnegative and sum to one")
        self.database = database
        bath_gases = set(re.findall(r"n_([A-Za-z0-9]+)", " ".join(database.reactions.rate_law)))
        bath_gases.update(state.split("_", 1)[0] for state in database.states)
        unsupported = {gas for gas, fraction in gases.items() if fraction > 0 and gas not in bath_gases}
        if unsupported:
            raise ValueError(f"No bath reaction data for gases: {sorted(unsupported)}")
        self.gases = gases
        self.pressure_bar, self.temperature_K, self.gap_m = pressure_bar, temperature_K, gap_m
        density = pressure_bar * 1e5 / (BOLTZMANN * temperature_K)
        self.densities = {gas: fraction * density for gas, fraction in gases.items()}
        self.reactions = database.reactions.copy()
        self.reactions["rate_s-1"] = [self.reaction_rate(row) for row in self.reactions.itertuples()]
        if not np.isfinite(self.reactions["rate_s-1"]).all():
            raise ValueError("Nonfinite reaction rate")
        self.states = database.states
        self.channels, self.total_rates = {}, {}
        self.reactions["probability"] = 0.0
        for state, rows in self.reactions.groupby("source", sort=False):
            total = rows["rate_s-1"].sum()
            self.total_rates[state] = total
            if total > 0:
                probability = rows["rate_s-1"].to_numpy() / total
                self.reactions.loc[rows.index, "probability"] = probability
                cumulative = probability.cumsum()
                cumulative[-1] = 1.0
                self.channels[state] = (rows.index.to_numpy(), cumulative)
        self.offspring = self.product_matrix("probability", excited_only=True)
        # Also rejects nonterminating/supercritical branching data before any calculation.
        if max(abs(np.linalg.eigvals(self.offspring))) >= 1 - 1e-12:
            raise ValueError("Reaction network does not have a finite terminating cascade")

    def reaction_rate(self, reaction):
        law, unit, coefficient = reaction.rate_law, reaction.unit, float(reaction.coefficient)
        if law == "A" and unit == "s^-1":
            return coefficient
        if law == "C/sqrt(d_m)" and unit == "sqrt(m)/s":
            return coefficient / np.sqrt(self.gap_m)
        factors = law.replace("**", "^").split("*")
        if factors[0] != "k":
            raise ValueError(f"Unsupported rate law/unit: {law}, {unit}")
        density_product, order = 1.0, 0
        for factor in factors[1:]:
            match = re.fullmatch(r"n_([A-Za-z0-9]+)(?:\^(\d+))?", factor)
            if not match:
                raise ValueError(f"Unsupported density factor: {factor}")
            gas, power = match[1], int(match[2] or 1)
            density_product *= self.densities.get(gas, 0.0) ** power
            order += power
        if unit not in UNITS or UNITS[unit][0] != order:
            raise ValueError(f"Inconsistent rate law/unit: {law}, {unit}")
        return coefficient * UNITS[unit][1] * density_product

    def product_matrix(self, column, excited_only=False):
        """Rows: source states; columns: products; values: sum of ``column`` over reactions."""
        targets = self.states if excited_only else list(dict.fromkeys(
            self.states + [p for row in self.reactions.products for p in row]))
        index = {state: i for i, state in enumerate(targets)}
        matrix = np.zeros((len(self.states), len(targets)))
        rows = [self.states.index(source) for source in self.reactions.source]
        for row, value, items in zip(rows, self.reactions[column].to_numpy(float), self.reactions.products):
            for product in items:
                if product in index:
                    matrix[row, index[product]] += value
        return pd.DataFrame(matrix, index=self.states, columns=targets)

    def rate_matrix(self):
        """Rows are sources; dN/dt = Q.T @ N. Includes stable products."""
        matrix = self.product_matrix("rate_s-1")
        matrix = matrix.reindex(index=matrix.columns, fill_value=0.0)
        for state, total in self.total_rates.items():
            matrix.loc[state, state] -= total
        return matrix

    def reaction_expectations(self):
        """Expected number of occurrences of each reaction per initial state: H = R + B H."""
        immediate = np.zeros((len(self.states), len(self.reactions)))
        rows = [self.states.index(source) for source in self.reactions.source]
        immediate[rows, np.arange(len(self.reactions))] = self.reactions.probability.to_numpy()
        expected = np.linalg.solve(np.eye(len(self.states)) - self.offspring.to_numpy(), immediate)
        return pd.DataFrame(expected, index=self.states, columns=self.reactions.index)

    def expected_photons(self):
        return self.reaction_expectations() @ self.reactions.photon

    def populations(self, populations):
        result = {}
        for label, count in populations.items():
            state = state_name(label)
            if state not in self.states:
                raise ValueError(f"Unknown initial state: {label}")
            if not np.isfinite(count) or count < 0 or int(count) != count:
                raise ValueError(f"Population must be a nonnegative integer: {label}={count}")
            result[state] = result.get(state, 0) + int(count)
        return result
