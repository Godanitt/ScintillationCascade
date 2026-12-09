"""Repository locations."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LEVELS = DATA / "levels"
EXPERIMENTAL = DATA / "experimental"
MODELS = ROOT / "models"
OUTPUT = ROOT / "output"
PREDICTIONS = OUTPUT / "predictions"
COMPARATIONS = OUTPUT / "comparations"
# Sibling repository with the kinetic (fitted) model; it writes the same ROOT format.
KINETIC = ROOT.parent / "ScintillationKinetic" / "output" / "predictions"
