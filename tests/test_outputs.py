import math
from pathlib import Path
import shutil
import tempfile
import unittest

import numpy as np

from cascade import Model, predict, rootio
from cascade.paths import DATA, MODELS
from cascade.pipeline import output_path
from cascade.rootio import SPECTRUM_EDGES

GEM = DATA / "ArCF4/secondary/gem_1bar/ar_95.0_cf4_5.0_56.8kVcm_1.000bar_0.0500mm_100npe.root"


class ModelConfigTests(unittest.TestCase):
    def copy_model(self, directory, edit):
        folder = Path(directory) / "Mix" / "test"
        shutil.copytree(MODELS / "ArCF4/v1", folder)
        toml = folder / "model.toml"
        toml.write_text(edit(toml.read_text()))
        return folder

    def test_every_emission_needs_one_channel(self):
        with tempfile.TemporaryDirectory() as directory:
            missing = self.copy_model(directory, lambda text: text.replace(
                '[channels.Ar_hl]\nlabel = "Ar hl (lumped higher levels) emissions, no single wavelength"\nsources = ["Ar_hl"]\n', ""))
            with self.assertRaisesRegex(ValueError, "exactly one channel"):
                Model(missing)
        with tempfile.TemporaryDirectory() as directory:
            twice = self.copy_model(directory, lambda text: text + '\n[channels.all]\nbands = ["*"]\n')
            with self.assertRaisesRegex(ValueError, "exactly one channel"):
                Model(twice)

    def test_unknown_keys_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = self.copy_model(directory, lambda text: text.replace('bands = ["CF3_630nm"]', 'band = ["CF3_630nm"]'))
            with self.assertRaisesRegex(ValueError, "unknown keys"):
                Model(folder)

    def test_model_folder_outside_models(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = self.copy_model(directory, lambda text: text.replace('name = "ArCF4/v1"', 'name = "Mix/test"'))
            prediction = predict(GEM, Model(folder))
            reference = predict(GEM)
            self.assertEqual(prediction.model.name, "Mix/test")
            np.testing.assert_allclose(prediction.lines["yield"], reference.lines["yield"])


class OutputTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.prediction = predict(GEM)

    def test_spectrum_conserves_drawn_yield(self):
        lines = self.prediction.lines.dropna(subset=["sigma_nm"])
        cdf = lambda x: 0.5 * (1 + np.vectorize(math.erf)((x - lines.centre_nm) / (np.sqrt(2) * lines.sigma_nm)))
        inside = (lines["yield"] * (cdf(SPECTRUM_EDGES[-1]) - cdf(SPECTRUM_EDGES[0]))).sum()
        spectrum = self.prediction.spectrum(SPECTRUM_EDGES)
        self.assertAlmostEqual(spectrum.sum(), inside, places=12)
        self.assertLess(inside, lines["yield"].sum())  # the resonance lines straddle 100 nm
        grid = 0.5 * (SPECTRUM_EDGES[1:] + SPECTRUM_EDGES[:-1])
        broad = (grid > 550) & (grid < 700)  # CF3 band, no narrow lines nearby
        np.testing.assert_allclose(spectrum[broad], self.prediction.density(grid)[broad], rtol=1e-3, atol=1e-7)

    def test_root_round_trip(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "out.root"
            rootio.write(self.prediction, path)
            data = rootio.read(path)
        np.testing.assert_allclose(data["channels"]["yield"], self.prediction.channels()["yield"])
        np.testing.assert_allclose(data["windows"]["yield"], self.prediction.windows()["yield"])
        self.assertEqual(list(data["channels"].name), list(self.prediction.model.channels))
        self.assertEqual(data["meta"]["model"], "ArCF4/v1")
        self.assertEqual(data["meta"]["unit"], "photons/electron")
        self.assertAlmostEqual(data["meta"]["n_electrons"], self.prediction.norm)
        values, edges = data["spectrum"]
        np.testing.assert_allclose(edges, SPECTRUM_EDGES)
        np.testing.assert_allclose(values, self.prediction.spectrum(SPECTRUM_EDGES))
        self.assertEqual(len(data["lines"]), len(self.prediction.model.emissions))

    def test_output_paths_mirror_data(self):
        model = self.prediction.model
        self.assertEqual(output_path(model, GEM, "/out"), Path("/out/secondary/gem_1bar") / GEM.with_suffix(".root").name)
        primary = DATA / "ArCF4/primary/output_95Ar_5CF4.txt"
        self.assertEqual(output_path(model, primary, "/out"), Path("/out/primary/output_95Ar_5CF4.root"))
        self.assertEqual(output_path(model, "/elsewhere/new.root", "/out"), Path("/out/custom/new.root"))


if __name__ == "__main__":
    unittest.main()
