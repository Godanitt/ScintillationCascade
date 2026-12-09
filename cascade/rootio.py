"""Prediction ROOT files (written with uproot; readable from ROOT, uproot or this module).

Same layout in ScintillationCascade and ScintillationKinetic, so outputs are interchangeable:

  hSpectrum    TH1D  photons per unit per 1 nm bin, 100-1200 nm (unit: avalanche electron or MeV)
  hChannels    TH1D  one labelled bin per channel: photons per unit
  channels     TTree name, label, yield, yield_<origin>...
  windows      TTree name, label, min_nm, max_nm, yield, yield_<origin>...  (VIS_400-800nm, ...)
  lines        TTree one entry per emission: reaction_id, source, final, process, band, channel,
                     wavelength_nm, centre_nm, sigma_nm, yield, yield_<origin>...
  populations  TTree origin, state, count (input units), per_unit
  meta         TTree one entry: model, source, kind, unit, conditions, normalisation
  README       TObjString  this description
"""

from pathlib import Path

import numpy as np
import pandas as pd
import uproot
from uproot.writing import identify

from .prediction import populations_frame

SPECTRUM_EDGES = np.arange(100.0, 1201.0, 1.0)
README = __doc__


def _histogram(name, title, values, edges, labels=None, xtitle="", ytitle=""):
    values = np.asarray(values, dtype=float)
    data = np.concatenate([[0.0], values, [0.0]])
    centres = 0.5 * (edges[1:] + edges[:-1])
    kwargs = {}
    if labels is not None:
        strings = []
        for bin_number, label in enumerate(labels, start=1):
            string = identify.to_TObjString(label)
            string._bases[0]._members["@fUniqueID"] = bin_number  # ROOT finds a bin label by its unique ID
            strings.append(string)
        kwargs["fLabels"] = identify.to_THashList(strings)
    xaxis = identify.to_TAxis("xaxis", xtitle, len(values), float(edges[0]), float(edges[-1]),
                              fXbins=np.asarray(edges, dtype=float), **kwargs)
    yaxis = identify.to_TAxis("yaxis", ytitle, 1, 0.0, 1.0)
    return identify.to_TH1x(name, title, data, fEntries=float(len(values)), fTsumw=values.sum(),
                            fTsumw2=(values ** 2).sum(), fTsumwx=(values * centres).sum(),
                            fTsumwx2=(values * centres ** 2).sum(), fSumw2=data ** 2,
                            fXaxis=xaxis, fYaxis=yaxis)


def _put_tree(root, name, frame):
    """Classic TTree (not RNTuple): numeric columns as float64/int64, the rest as strings."""
    data, types = {}, {}
    for column in frame.columns:
        values = frame[column]
        if pd.api.types.is_bool_dtype(values) or pd.api.types.is_integer_dtype(values):
            data[column], types[column] = values.to_numpy(dtype=np.int64), "int64"
        elif pd.api.types.is_numeric_dtype(values):
            data[column], types[column] = values.to_numpy(dtype=np.float64), "float64"
        else:
            data[column], types[column] = values.fillna("").astype(str).to_list(), "string"
    root.mktree(name, types)
    root[name].extend(data)


def write_tables(path, *, spectrum, channels, windows, lines, populations, meta, edges=SPECTRUM_EDGES):
    """Low-level writer shared by every model: plain arrays and DataFrames."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    unit = meta.get("unit", "")
    with uproot.recreate(path) as root:
        root["hSpectrum"] = _histogram("hSpectrum", f"{meta.get('model', '')} spectrum, {meta.get('source', '')}",
                                       spectrum, edges, xtitle="Wavelength (nm)", ytitle=f"{unit} / nm")
        root["hChannels"] = _histogram("hChannels", f"Yield per channel ({unit})", channels["yield"],
                                       np.arange(len(channels) + 1.0), labels=list(channels.name), ytitle=unit)
        _put_tree(root, "channels", channels)
        _put_tree(root, "windows", windows)
        _put_tree(root, "lines", lines)
        _put_tree(root, "populations", populations)
        _put_tree(root, "meta", pd.DataFrame([meta]))
        root["README"] = README


def write(prediction, path, edges=SPECTRUM_EDGES):
    """Write one Prediction (see module docstring for the layout)."""
    c = prediction.conditions
    meta = {"model": prediction.model.name, "source": str(prediction.source), "kind": prediction.kind,
            "unit": f"photons/{prediction.unit}", "norm": float(prediction.norm),
            "additive_pct": prediction.additive_pct,
            "gases": " ".join(f"{gas}:{fraction:g}" for gas, fraction in c["gases"].items()),
            **{key: float(c[key]) for key in ("pressure_bar", "temperature_K", "gap_mm", "n_primaries",
                                              "n_electrons", "energy_MeV") if key in c}}
    lines = prediction.lines.reset_index(names="reaction_id")
    write_tables(path, spectrum=prediction.spectrum(edges), channels=prediction.channels(),
                 windows=prediction.windows(), lines=lines, populations=populations_frame(prediction),
                 meta=meta, edges=edges)


def read(path):
    """``{"spectrum": (values, edges), "meta": dict, "channels"/"windows"/"lines"/"populations": DataFrame}``."""
    with uproot.open(path) as root:
        histogram = root["hSpectrum"]
        out = {"spectrum": (histogram.values(), histogram.axis().edges())}
        for name in ("channels", "windows", "lines", "populations"):
            if name in root:
                out[name] = pd.DataFrame(root[name].arrays(library="np"))
        out["meta"] = pd.DataFrame(root["meta"].arrays(library="np")).iloc[0].to_dict()
    return out
