from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
import uproot

from cascade.paths import DATA
from cascade.readers.garfield import (LEVELS_DIR, build_mixture_catalogue, read_composition, read_garfield,
                                      read_hlevels)

N = {gas: len(pd.read_csv(LEVELS_DIR / f"{gas}_level_data.csv"))
     for gas in ["Ar", "CF4", "N2", "He", "iC4H10"]}


def write_root(path, n_bins, components, tree="gasData"):
    """Synthetic Garfield-like file; components = [(gas, fraction), ...]."""
    values = np.arange(n_bins, dtype=float)
    frac = "composition{}_pct" if tree == "gasData" else "composition{}"
    branches, data = {}, {}
    for i, (gas, fraction) in enumerate(components, start=1):
        branches[f"gas{i}"], data[f"gas{i}"] = "string", [gas]
        branches[frac.format(i)], data[frac.format(i)] = "float64", [fraction]
    with uproot.recreate(path) as root:
        root["hLevels"] = (values, np.arange(n_bins + 1, dtype=float))
        root.mktree(tree, branches)
        root[tree].extend(data)
    return values


class HLevelsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_one_two_three_gases(self):
        for components in [[("ar", 100.)], [("ar", 95.), ("cf4", 5.)],
                           [("ar", 90.), ("ic4h10", 5.), ("cf4", 5.)]]:
            n = sum(N[{"ar": "Ar", "cf4": "CF4", "ic4h10": "iC4H10"}[g]] for g, _ in components)
            path = self.dir / f"mix{len(components)}.root"
            values = write_root(path, n, components)
            levels = read_hlevels(path)
            self.assertEqual(len(levels), n)
            np.testing.assert_array_equal(levels["level"], np.arange(n))
            np.testing.assert_array_equal(levels["n_events"], values)
        # last block: CF4 local levels after Ar + iC4H10
        offset = N["Ar"] + N["iC4H10"]
        self.assertEqual(levels.loc[offset, "gas"], "CF4")
        self.assertEqual(levels.loc[offset, "local_level"], 0)
        self.assertEqual(levels.loc[offset, "gas_index"], 2)

    def test_zero_fraction_dropped(self):
        path = self.dir / "pure.root"
        write_root(path, N["Ar"], [("ar", 100.), ("n2", 0.)], tree="dataOfGas")
        levels = read_hlevels(path)
        self.assertEqual(set(levels["gas"]), {"Ar"})
        self.assertEqual(levels.attrs["metadata"]["components"], [["Ar", 100.0]])

    def test_order_matters(self):
        ar_cf4 = build_mixture_catalogue(LEVELS_DIR, [("Ar", 50.), ("CF4", 50.)])
        cf4_ar = build_mixture_catalogue(LEVELS_DIR, [("CF4", 50.), ("Ar", 50.)])
        self.assertEqual(ar_cf4.loc[0, "gas"], "Ar")
        self.assertEqual(cf4_ar.loc[0, "gas"], "CF4")
        self.assertEqual(cf4_ar.loc[N["CF4"], "gas"], "Ar")

    def test_bin_mismatch_raises(self):
        path = self.dir / "bad.root"
        write_root(path, N["Ar"] + N["CF4"] - 1, [("ar", 95.), ("cf4", 5.)])
        with self.assertRaises(ValueError):
            read_hlevels(path)

    def test_filename_fallback(self):
        path = self.dir / "he_90.0_cf4_10.0_19.4kVcm_1.000bar_0.5700mm_100npe.root"
        with uproot.recreate(path) as root:
            root["hLevels"] = (np.zeros(N["He"] + N["CF4"]), np.arange(N["He"] + N["CF4"] + 1.))
        with uproot.open(path) as f:
            self.assertEqual(read_composition(f, path), [("He", 90.0), ("CF4", 10.0)])
        self.assertEqual(len(read_hlevels(path)), N["He"] + N["CF4"])

    def test_all_repository_inputs(self):
        paths = sorted((DATA / "ArCF4" / "secondary").rglob("*.root"))
        self.assertGreater(len(paths), 70)
        for path in paths:
            with self.subTest(file=path.name):
                levels, conditions = read_garfield(path)
                self.assertGreater(conditions["n_electrons"], 0)
                self.assertAlmostEqual(sum(conditions["gases"].values()), 1.0)

    def test_pressure_in_torr(self):
        # Files without pressureBar store Garfield's pressure in Torr.
        path = next((DATA / "ArCF4/secondary/comparations").glob("ar_80.0_cf4_20.0_10.0kVcm_0.050bar*.root"))
        _, conditions = read_garfield(path)
        self.assertAlmostEqual(conditions["pressure_bar"], 0.05, places=6)


if __name__ == "__main__":
    unittest.main()
