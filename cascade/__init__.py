"""Scintillation cascade: input excitations -> exact cascade -> photon yields and spectra."""

from .model import Model, available_models, load_model
from .prediction import Prediction, interpolate, predict
from . import rootio

__all__ = ["Model", "Prediction", "available_models", "interpolate", "load_model", "predict", "rootio"]
