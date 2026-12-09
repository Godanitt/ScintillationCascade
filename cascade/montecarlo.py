"""Event-by-event cascades (emission times); each excited product continues at its birth time.

Yields and spectra use the exact expectations of ``CascadeModel``; this simulator is the
independent check of those expectations and the source of photon emission times.
"""

from collections import Counter

import numpy as np
import pandas as pd

from .reactions import HC_EV_NM


class ScintillationSimulator:
    def __init__(self, model):
        self.model = model

    def simulate(self, populations, seed=0, max_events=100000):
        populations = self.model.populations(populations)
        rng = np.random.default_rng(seed)
        photons, reaction_counts, terminals = [], Counter(), Counter()
        rows = self.model.reactions.to_dict("index")
        cascade_id = 0
        for initial, count in populations.items():
            for _ in range(count):
                pending, events = [(initial, 0.0)], 0
                while pending:
                    state, time = pending.pop()
                    if state not in self.model.channels:
                        terminals[state] += 1
                        continue
                    events += 1
                    if events > max_events:
                        raise RuntimeError("Cascade event limit exceeded; no truncated result was returned")
                    ids, cumulative = self.model.channels[state]
                    reaction_id = int(ids[np.searchsorted(cumulative, rng.random(), side="right")])
                    row = rows[reaction_id]
                    time += rng.exponential(1.0 / self.model.total_rates[state])
                    reaction_counts[reaction_id] += 1
                    if row["photon"]:
                        wavelength = row["wavelength_nm"]
                        photons.append((cascade_id, initial, state, row["final"], reaction_id,
                                        row["process"], time, wavelength,
                                        HC_EV_NM / wavelength, row["band"]))
                    pending.extend((product, time) for product in row["products"])
                cascade_id += 1
        columns = ["cascade_id", "initial_state", "source", "final", "reaction_id", "process",
                   "time_s", "wavelength_nm", "energy_eV", "band"]
        photons = pd.DataFrame(photons, columns=columns)
        reactions = self.model.reaction_expectations()
        expected = sum(count * reactions.loc[state] for state, count in populations.items())
        if not populations:
            expected = pd.Series(0.0, index=self.model.reactions.index)
        counts = self.model.reactions[["source", "final", "process", "photon", "band"]].copy()
        counts["count"] = pd.Series(reaction_counts).reindex(counts.index, fill_value=0)
        counts["matrix_expected_count"] = expected
        n_initial = sum(populations.values())
        matrix_photons = float(expected @ self.model.reactions.photon)
        return {
            "photons": photons,
            "reactions": counts,
            "terminals": dict(terminals),
            "summary": {
                "seed": seed, "populations": populations, "initial_excitations": n_initial,
                "photons": len(photons), "matrix_expected_photons": matrix_photons,
                "photons_with_wavelength": int(photons.wavelength_nm.notna().sum()),
            },
        }
