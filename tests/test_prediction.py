import unittest

import numpy as np
import pandas as pd

from cascade import interpolate, load_model, predict
from cascade.levels import RESOLVED_HL
from cascade.paths import DATA, MODELS
from cascade.prediction import pchip

SECONDARY = DATA / "ArCF4" / "secondary"


def series(name):
    return [predict(path) for path in sorted((SECONDARY / name).glob("*.root"))]


class PredictionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = load_model("ArCF4/v1")
        cls.db = cls.model.database

    def network(self, cf4):
        return self.model.network({"Ar": 1 - cf4, "CF4": cf4}, 1.0, 293.15, 0.05)

    def test_cf3_branching(self):
        expected = self.network(0.05).reaction_expectations()
        lines = self.db.reactions
        uv, vis = lines.index[lines.band.eq("CF3_260nm")][0], lines.index[lines.band.eq("CF3_630nm")][0]
        # CF3*(2A2'') always radiates: 85 % at 630 nm, 15 % at 260 nm
        self.assertAlmostEqual(expected.loc["CF3_2A2pp", vis], 0.85)
        self.assertAlmostEqual(expected.loc["CF3_2A2pp", uv], 0.15)
        # CF3** yields 9 % of an emitting CF3*(2A2'')
        self.assertAlmostEqual(expected.loc["CF3_hi", vis] + expected.loc["CF3_hi", uv], 0.09)
        # 1s states are not quenched by CF4: no CF3 photons
        self.assertEqual(expected.loc["Ar_1s5", vis], 0)

    def test_no_cf4_no_cf3(self):
        lines = self.db.reactions
        e = self.network(0.0).reaction_expectations()
        argon = [state for state in e.index if state.startswith("Ar_")]
        self.assertTrue((e.loc[argon, lines.band.str.startswith("CF3")] == 0).all().all())

    def test_all_2p_direct_and_hl_to_2p1(self):
        r = self.db.reactions[self.db.reactions.process.eq("CF4_quenching")]
        direct = set(r.loc[r.final.str.contains("CF3_2A2pp"), "source"])
        self.assertEqual(direct, {f"Ar_2p{i}" for i in range(1, 11)})
        self.assertTrue(r.loc[r.source.eq("Ar_hl"), "final"].str.contains("CF3_hi").all())
        # The lumped higher levels decay collisionally (Ar) to 2p1 only.
        hl = self.db.reactions[self.db.reactions.source.eq("Ar_hl") & self.db.reactions.process.eq("Ar_collision")]
        self.assertEqual(list(hl.final), ["2p1"])
        # Resolved hl levels keep only their Ballou Table V radiative channels, also in the mixture.
        resolved = self.db.reactions.source.isin([f"Ar_{s}" for s in RESOLVED_HL.values()])
        self.assertEqual(resolved.sum(), 25)
        self.assertTrue(self.db.reactions.loc[resolved, "process"].eq("radiative").all())

    def test_reactions_keep_ar_base_rows(self):
        ar = pd.read_csv(MODELS / "Ar/stankov2022/reactions.csv")
        arcf4 = pd.read_csv(MODELS / "ArCF4/v1/reactions.csv")
        pd.testing.assert_frame_equal(ar, arcf4.iloc[:len(ar)][ar.columns])

    def test_real_file(self):
        prediction = predict(next((SECONDARY / "gem_1bar").glob("ar_95.0_cf4_5.0_*.root")))
        self.assertAlmostEqual(prediction.additive_pct, 5.0)
        channels = prediction.channels().set_index("name")["yield"]
        self.assertAlmostEqual(channels["CF3_630nm"] / channels["CF3_260nm"], 85 / 15)
        self.assertTrue(np.isfinite(prediction.lines["yield"]).all())
        # Channels partition every photon; origins partition every channel.
        self.assertAlmostEqual(channels.sum(), prediction.summary()["total"], places=12)
        table = prediction.channels()
        np.testing.assert_allclose(table["yield"], table.yield_Ar + table.yield_CF4_dissociation)

    def test_direct_cf3_in_pure_cf4(self):
        prediction = predict(next((SECONDARY / "thgem_1bar").glob("cf4_100.0_*.root")))
        self.assertEqual(prediction.populations["Ar"], {})
        cf3_hi = prediction.populations["CF4_dissociation"]["CF3_hi"]
        self.assertGreater(cf3_hi, 0)
        # pure CF4: every CF3 photon comes from the e- impact CF3** pool, 9 % x BR
        lines = prediction.lines
        vis = lines.loc[lines.band.eq("CF3_630nm"), "yield"].sum() * prediction.norm
        self.assertAlmostEqual(vis, cf3_hi * 0.09 * 0.85)
        self.assertAlmostEqual(lines["yield"].sum(), lines.yield_CF4_dissociation.sum())

    def test_primary_per_mev(self):
        prediction = predict(DATA / "ArCF4/primary/output_95Ar_5CF4.txt")
        self.assertEqual(prediction.unit, "MeV")
        self.assertAlmostEqual(prediction.norm, 0.015)
        self.assertAlmostEqual(prediction.conditions["gap_mm"], 1.0)  # model default: Degrad has no gap
        per_event = prediction.photons.to_numpy().sum()
        self.assertAlmostEqual(prediction.summary()["total"], per_event / 0.015)

    def test_pchip_nodes_and_monotone(self):
        x = np.array([0., 1., 2., 3., 5.])
        y = np.array([0., 1., 1., 4., 2.])
        np.testing.assert_allclose(pchip(x, y, x), y)
        fine = np.linspace(0, 5, 501)
        values = pchip(x, y, fine)
        for a, b in zip(range(len(x) - 1), range(1, len(x))):
            seg = values[(fine >= x[a]) & (fine <= x[b])]
            self.assertGreaterEqual(seg.min(), min(y[a], y[b]) - 1e-12)  # no overshoot
            self.assertLessEqual(seg.max(), max(y[a], y[b]) + 1e-12)
        with self.assertRaises(ValueError):
            pchip(x, y, [6.0])

    def test_interpolation_hits_files(self):
        files = series("gem_1bar")
        for prediction in files:
            got = interpolate(files, prediction.additive_pct)
            with self.subTest(file=prediction.name):
                np.testing.assert_allclose(got.lines["yield"], prediction.lines["yield"], rtol=1e-9, atol=1e-15)
        pure = files[-1]
        self.assertAlmostEqual(pure.additive_pct, 100)
        self.assertGreater(pure.summary()["total"], 0)  # electron-impact CF3** emits even without Ar
        gap = interpolate(series("gem_10bar"), 10.0)  # no gem_10bar file at 10 %
        self.assertTrue(np.isfinite(gap.lines["yield"]).all())
        self.assertGreater(gap.lines["yield"].sum(), 0)
        with self.assertRaises(ValueError):
            interpolate(files, 0.01)

    def test_extension_below_lowest_file(self):
        files = [predict(path) for path in sorted((DATA / "ArCF4/primary").glob("*.txt"))]
        anchor = min(files, key=lambda p: p.additive_pct)
        low = interpolate(files, anchor.additive_pct / 10, extend_below=True)
        argon = {s: v / anchor.norm for s, v in anchor.populations["Ar"].items()}
        self.assertEqual(low.populations["Ar"], argon)
        self.assertAlmostEqual(low.populations["CF4_dissociation"]["CF3_hi"],
                               anchor.populations["CF4_dissociation"]["CF3_hi"] / anchor.norm / 10)


if __name__ == "__main__":
    unittest.main()
