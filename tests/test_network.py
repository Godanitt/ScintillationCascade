from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
import uproot

from cascade import load_model
from cascade.levels import RESOLVED_HL, ar_state
from cascade.montecarlo import ScintillationSimulator
from cascade.network import BOLTZMANN, CascadeModel
from cascade.paths import DATA, MODELS
from cascade.reactions import ReactionDatabase
from cascade.readers.garfield import read_garfield, read_hlevels

AR = MODELS / "Ar" / "stankov2022"
WORKBOOK = AR / "argon_cascade_1bar_300K_1mm.xlsx"
GEM_1BAR = DATA / "ArCF4/secondary/gem_1bar/ar_99.9_cf4_0.1_55.6kVcm_1.000bar_0.0500mm_100npe.root"


def uniform_populations(per_level=1000):
    return {f"Ar_{state}": per_level for state in
            [*(f"1s{i}" for i in range(2, 6)), *(f"2p{i}" for i in range(1, 11))]}


class CascadeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.database = load_model("Ar/stankov2022").database
        cls.model = CascadeModel(cls.database)

    def test_units_rates_and_probabilities(self):
        model = self.model
        self.assertEqual(len(model.reactions), 121 + 25)  # Stankov 289-409 + resolved hl levels 410-434
        self.assertAlmostEqual(model.densities["Ar"] / (1e5 / (BOLTZMANN * 300)), 1)
        rows = model.reactions
        np.testing.assert_allclose(rows["rate_s-1"], rows["rate_1bar_300K_1mm_s-1"], rtol=1e-13)
        np.testing.assert_allclose(rows.groupby("source").probability.sum(), 1, atol=1e-15)
        double = CascadeModel(self.database, pressure_bar=2, gap_m=4e-3).reactions
        for reaction, ratio in [(290, 2), (353, 4), (359, .5), (361, 1)]:
            self.assertAlmostEqual(double.loc[reaction, "rate_s-1"] / rows.loc[reaction, "rate_s-1"], ratio)
        cm = rows.loc[290].copy()
        cm["unit"], cm["coefficient"] = "cm3/s", cm.coefficient * 1e6
        self.assertAlmostEqual(model.reaction_rate(cm) / rows.loc[290, "rate_s-1"], 1)
        cm = rows.loc[353].copy()
        cm["unit"], cm["coefficient"] = "cm6/s", cm.coefficient * 1e12
        self.assertAlmostEqual(model.reaction_rate(cm) / rows.loc[353, "rate_s-1"], 1)
        with self.assertRaises(ValueError):
            CascadeModel(self.database, gases={"Ar": .99, "CF4": .01})

    def test_workbook_matrices(self):
        path = WORKBOOK
        for sheet, actual in [("Q_generator_s-1", self.model.rate_matrix()),
                              ("R_rates_s-1", self.model.product_matrix("rate_s-1")),
                              ("P_next_event", self.model.product_matrix("probability"))]:
            reference = pd.read_excel(path, sheet_name=sheet, index_col=0)
            reference.index = ["Ar_" + x for x in reference.index]
            reference.columns = ["Ar_" + x for x in reference.columns]
            # Excel completes the jump chain with P(ground, ground)=1.
            # There is no physical event or outgoing rate in the stable state.
            actual = actual.reindex(index=reference.index, columns=reference.columns, fill_value=0.0)
            if sheet == "P_next_event":
                actual.loc["Ar_ground", "Ar_ground"] = 1.0
            np.testing.assert_allclose(actual, reference, rtol=2e-13, atol=1e-12)

    def test_workbook_yields_and_final_probabilities(self):
        path = WORKBOOK
        expected = self.model.reaction_expectations()
        outcomes = pd.read_excel(path, sheet_name="Final outcomes", index_col=0)
        # Excel's terminal channels, including nonradiative quenching.
        ids = [360, 359, 391, 355, 406, 407, 408, 409]
        for state, row in outcomes.iterrows():
            np.testing.assert_allclose(expected.loc["Ar_" + state, ids], row, rtol=2e-13, atol=1e-14)
        upper = pd.read_excel(path, sheet_name="Expected photons", index_col=0)
        mask = self.model.reactions.photon.eq(1) & ~self.model.reactions.products.map(lambda x: x == ("Ar_ground",))
        for state, row in upper.iterrows():
            self.assertAlmostEqual(expected.loc["Ar_" + state, mask].sum(), row.iloc[0], places=12)
        # Every state, including the resolved hl levels, ends through Stankov's terminal channels.
        np.testing.assert_allclose(expected[ids].sum(axis=1), 1, atol=1e-14)

    def test_spectroscopy_and_unresolved_bands(self):
        rows = self.database.reactions
        # Vacuum Ritz wavelengths, not rounded Garfield threshold energies.
        self.assertAlmostEqual(rows.loc[360, "wavelength_nm"], 104.82199, places=4)
        self.assertAlmostEqual(rows.loc[365, "wavelength_nm"], 811.754, places=2)
        self.assertTrue(rows.loc[391:405, "wavelength_nm"].isna().all())
        self.assertEqual(list(rows.loc[406:409, "band"]), [
            "singlet_first_continuum", "triplet_first_continuum",
            "singlet_second_continuum", "triplet_second_continuum"])
        self.assertTrue(rows.loc[406:409, "wavelength_nm"].isna().all())

    def test_resolved_hl_levels(self):
        rows = self.database.reactions
        resolved = rows.loc[410:]
        self.assertEqual(set(resolved.source), {f"Ar_{s}" for s in RESOLVED_HL.values()})
        # Only the radiative channels of the table: no collisions, no escape, no other gas.
        self.assertTrue(resolved.process.eq("radiative").all())
        self.assertTrue(resolved.band.eq("atomic_line").all())
        # Vacuum Ritz wavelengths (NIST ASD) of the strongest line of each level.
        ritz = {410: 1296.0202, 415: 1245.9522, 420: 1240.6221, 427: 1301.1822, 434: 1505.0615}
        for reaction, wavelength in ritz.items():
            self.assertAlmostEqual(rows.loc[reaction, "wavelength_nm"], wavelength, delta=2e-3)
        # Branching = Ballou, Lin & Fajen, PRA 8, 1797 (1973), Table V (F_ij >= 0.01), renormalised.
        ballou = {
            "3d5": {"2p5": .03, "2p6": .07, "2p8": .03, "2p10": .85},
            "3d2": {"2p1": .021, "2p2": .02, "2p4": .03, "2p5": .36, "2p7": .50, "2p8": .07},
            "3s1'": {"2p1": .35, "2p2": .34, "2p4": .19, "2p6": .04, "2p7": .01},
            "2s4": {"2p5": .08, "2p6": .12, "2p7": .20, "2p8": .44, "2p10": .12},
            "2s2": {"2p1": .10, "2p2": .15, "2p3": .46, "2p4": .10, "2p6": .08},
        }
        probability = self.model.reactions.probability
        for state, table in ballou.items():
            lines = resolved.index[resolved.source.eq(f"Ar_{state}")]
            branching = probability[lines].groupby(resolved.loc[lines, "final"]).sum()
            reference = pd.Series(table) / sum(table.values())
            with self.subTest(state=state):
                self.assertEqual(set(branching.index), set(reference.index))
                np.testing.assert_allclose(branching[reference.index], reference, rtol=1e-3)

    def test_ar_state_mapping(self):
        cases = {
            " EXC 1S5    J=2 METASTABLE         ELEVEL= 11.548 ": "Ar_1s5",
            " EXC 2P10   J=1                    ELEVEL= 12.907 ": "Ar_2p10",
            " EXC 2P1    J=0                    ELEVEL= 13.480 ": "Ar_2p1",
            " EXC 3D5    J=1 RESONANT           ELEVEL= 13.864 ": "Ar_3d5",
            " EXC 2S4    J=1 RESONANT           ELEVEL= 14.090 ": "Ar_2s4",
            " EXC 3D2    J=1 RESONANT           ELEVEL= 14.153 ": "Ar_3d2",
            " EXC 2S2    J=1 RESONANT           ELEVEL= 14.255 ": "Ar_2s2",
            " EXC 3S1!   J=1 RESONANT           ELEVEL= 14.304 ": "Ar_3s1'",
            " EXC 3S1!!  J=2                    ELEVEL= 14.234 ": "Ar_hl",
            " EXC 3S1!!! J=3                    ELEVEL= 14.236 ": "Ar_hl",
            "EXC 3S1!!!!J=2": "Ar_hl",  # Degrad, no space
            "EXC 3D5 J=1 RESONANT": "Ar_3d5",  # Degrad after whitespace collapse
            " EXC 2S5    J=2                    ELEVEL= 14.068 ": "Ar_hl",
            " EXC HIGH   J=1 RESONANT           ELEVEL= 15.660 ": "Ar_hl",
            " IONISATION CHARGE STATE =1      ELOSS=   15.75961": None,
        }
        for name, state in cases.items():
            energy = float(name.split("=")[-1]) if "ELEVEL" in name else 14.2
            with self.subTest(name=name):
                self.assertEqual(ar_state(name, energy), state)

    def test_mc_against_matrix_and_reproducibility(self):
        populations = uniform_populations(1000)
        simulator = ScintillationSimulator(self.model)
        result = simulator.simulate(populations, seed=2022)
        for _, row in result["reactions"].iterrows():
            self.assertLessEqual(abs(row["count"] - row.matrix_expected_count),
                                 6 * np.sqrt(row.matrix_expected_count) + 4)
        summary = result["summary"]
        self.assertLess(abs(summary["photons"] - summary["matrix_expected_photons"]), 6 * np.sqrt(14000))
        a = simulator.simulate({"Ar_2p1": 100}, seed=9)
        b = simulator.simulate({"Ar_2p1": 100}, seed=9)
        pd.testing.assert_frame_equal(a["photons"], b["photons"])
        self.assertEqual(a["summary"], b["summary"])
        self.assertTrue((result["photons"].time_s >= 0).all())
        self.assertEqual(result["terminals"], {"Ar_ground": 14000})

    def synthetic_database(self, directory, rows):
        path = Path(directory) / "reactions.csv"
        pd.DataFrame(rows, columns=["id", "initial", "final", "process", "coefficient", "unit", "rate_law", "photon", "reference"]).to_csv(path, index=False)
        return ReactionDatabase(path, AR / "spectroscopy.csv")

    def test_radiative_continuation_and_multiple_products(self):
        with tempfile.TemporaryDirectory() as directory:
            database = self.synthetic_database(directory, [
                [1, "parent", "child + child", "radiative", 2e7, "s^-1", "A", 1, "test"],
                [2, "child", "ground", "radiative", 3e7, "s^-1", "A", 1, "test"],
            ])
            model = CascadeModel(database)
            result = ScintillationSimulator(model).simulate({"parent": 100}, seed=3)
            self.assertEqual(len(result["photons"]), 300)
            self.assertEqual(result["terminals"], {"Ar_ground": 200})
            self.assertAlmostEqual(model.expected_photons()["Ar_parent"], 3)
            for _, photons in result["photons"].groupby("cascade_id"):
                parent_time = photons.loc[photons.reaction_id.eq(1), "time_s"].iloc[0]
                self.assertTrue((photons.loc[photons.reaction_id.eq(2), "time_s"] > parent_time).all())
            with self.assertRaises(RuntimeError):
                ScintillationSimulator(model).simulate({"parent": 1}, max_events=1)

    def test_closed_cycles_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            database = self.synthetic_database(directory, [
                [1, "1s5", "1s5", "Ar_collision", 1e-20, "m3/s", "k*n_Ar", 0, "test"]])
            with self.assertRaises(ValueError):
                CascadeModel(database)

    def test_input_validation_and_empty_population(self):
        simulator = ScintillationSimulator(self.model)
        for population in [{"Ar_1s5": -1}, {"Ar_1s5": .5}, {"missing": 1}, {"Ar_1s5": np.nan}]:
            with self.assertRaises(ValueError):
                simulator.simulate(population)
        result = simulator.simulate({})
        self.assertEqual(len(result["photons"]), 0)
        self.assertEqual(result["summary"]["matrix_expected_photons"], 0)

    def test_actual_histogram_mapping(self):
        levels, conditions = read_garfield(GEM_1BAR)
        populations, audit = load_model("ArCF4/v1").populations(levels)
        argon = populations["Ar"]
        self.assertEqual(audit.loc[8, "state"], "Ar_1s5")
        self.assertEqual(audit.loc[21, "state"], "Ar_2p1")
        self.assertEqual(argon["Ar_1s5"], 2664)
        self.assertEqual(argon["Ar_1s2"], 4648)
        resolved = {23: "Ar_3d5", 29: "Ar_2s4", 31: "Ar_3d2", 36: "Ar_2s2", 37: "Ar_3s1'"}
        for level, state in resolved.items():
            self.assertEqual(audit.loc[level, "state"], state)
            self.assertEqual(argon[state], audit.loc[level, "count"])
        hl = [level for level in range(22, 52) if level not in resolved]
        self.assertEqual(argon["Ar_hl"], audit.loc[hl, "count"].sum())
        self.assertEqual(audit.loc[52, "gas"], "CF4")
        self.assertEqual(sum(argon.values()),
                         audit.loc[audit.gas.eq("Ar") & audit.type.eq("excitation"), "count"].sum())
        self.assertAlmostEqual(conditions["gases"]["CF4"], 0.001)
        self.assertEqual(conditions["n_primaries"], 100)

    def test_histogram_axis_and_catalogue_checks(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "levels.root"
            for n_bins, shift in [(52, 0), (51, 0), (52, .5)]:
                with uproot.recreate(path) as root:
                    values = np.zeros(n_bins)
                    values[8] = 7
                    root["hLevels"] = (values, np.arange(n_bins + 1) + shift)
                    root.mktree("dataOfGas", {"gas1": "string", "gas2": "string",
                                              **{key: "float64" for key in ["composition1", "composition2", "pressureBar", "temp", "gap_mm"]}})
                    root["dataOfGas"].extend({"gas1": ["ar"], "gas2": ["cf4"], "composition1": [100.],
                                              "composition2": [0.], "pressureBar": [1.], "temp": [300.], "gap_mm": [1.]})
                if n_bins == 52 and shift == 0:
                    levels = read_hlevels(path).rename(columns={"n_events": "count"})
                    populations, _ = load_model("ArCF4/v1").populations(levels)
                    self.assertEqual(populations["Ar"]["Ar_1s5"], 7)
                else:
                    with self.assertRaises(ValueError):
                        read_hlevels(path)


if __name__ == "__main__":
    unittest.main()
