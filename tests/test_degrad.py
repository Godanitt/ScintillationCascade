import tempfile
import unittest
from pathlib import Path

import numpy as np

from cascade import load_model
from cascade.levels import RESOLVED_HL
from cascade.paths import DATA
from cascade.readers.degrad import TITLE, read_degrad, read_degrad_levels, read_degrad_metadata

DEGRAD = DATA


def degrad_populations(path):
    populations, _ = load_model("ArCF4/v1").populations(read_degrad(path)[0])
    return {**populations["Ar"], **populations["CF4_dissociation"]}


class DegradTests(unittest.TestCase):
    def test_every_counted_line_is_parsed(self):
        for path in sorted(DEGRAD.rglob("primary/*.txt")):
            text = path.read_text(encoding="utf-8", errors="ignore")
            block = text[text.find(TITLE):]
            expected = sum(1 for line in block.splitlines() if "+-" in line and "%" in line)
            with self.subTest(file=path.name):
                self.assertEqual(len(read_degrad_levels(path)), expected)

    def test_mixture_levels_and_metadata(self):
        path = DEGRAD / "ArCF4" / "primary" / "output_98Ar_2CF4.txt"
        levels = read_degrad_levels(path)
        argon = levels[levels.Gas.eq("ARGON")]
        self.assertEqual(argon.Proceso.iloc[0], "ELASTIC ANISOTROPIC ARGON")
        self.assertEqual(argon.Proceso.iloc[-1], "BREMSSTRAHLUNG FROM ARGON ATOM")
        row = argon[argon.Proceso.str.startswith("EXC 1S5")].iloc[0]
        self.assertAlmostEqual(row.Energia, 11.548)
        self.assertAlmostEqual(row.Eventos, 20.0212)
        self.assertIn("EXC 3S1!!!!J=2", set(argon.Proceso))
        self.assertTrue(levels.loc[levels.Proceso.eq("ATTACHMENT"), "Energia"].isna().all())

        meta = read_degrad_metadata(path)
        self.assertEqual(meta["gases"], {"Ar": 0.98, "CF4": 0.02})
        self.assertAlmostEqual(meta["pressure_bar"], 1.01325)
        self.assertAlmostEqual(meta["temperature_K"], 293.15)
        self.assertAlmostEqual(meta["energy_MeV"], 0.015)

        populations = degrad_populations(path)
        self.assertAlmostEqual(populations["Ar_2p1"], 5.3111)
        self.assertAlmostEqual(populations["Ar_3d2"], 10.2258)
        self.assertAlmostEqual(populations["Ar_3s1'"], 12.3827)
        above = argon[argon.Proceso.str.startswith("EXC ") & argon.Energia.gt(13.4801)].Eventos.sum()
        resolved = sum(populations[f"Ar_{s}"] for s in RESOLVED_HL.values())
        self.assertAlmostEqual(populations["Ar_hl"] + resolved, above)
        self.assertEqual(len([s for s in populations if s.startswith("Ar_")]), 15 + len(RESOLVED_HL))

    def test_fortran_overflow_is_nan(self):
        text = (f"  {TITLE} :\n\n   ARGON ANISOTROPIC    2014\n----------------------------\n\n"
                "    ELASTIC ANISOTROPIC       ARGON                ************ +-   0.00012 %\n"
                "    EXC 1S5    J=2 METASTABLE         ELEVEL= 11.548         14.6029 +-   0.26169 %\n")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "overflow.txt"
            path.write_text(text)
            levels = read_degrad_levels(path)
        self.assertEqual(len(levels), 2)
        self.assertTrue(np.isnan(levels.Eventos.iloc[0]))
        self.assertAlmostEqual(levels.Eventos.iloc[1], 14.6029)

    def test_pure_cf4_has_no_argon(self):
        populations = degrad_populations(DEGRAD / "ArCF4" / "primary" / "output_PureCF4.txt")
        self.assertEqual(list(populations), ["CF3_hi"])
        self.assertGreater(populations["CF3_hi"], 0)


if __name__ == "__main__":
    unittest.main()
