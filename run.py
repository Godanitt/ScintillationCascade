"""Ar/CF4 (and future mixtures) scintillation from excitation populations, with a cascade model.

  python run.py predict FILE.root            secondary: photons per avalanche electron
  python run.py predict FILE.txt             primary (Degrad): photons per MeV
  python run.py predict DIR [DIR ...]        every .root/.txt inside (default: data/<mixture>/)
  python run.py figures                      yield vs concentration and spectra (secondary, primary)
  python run.py compare experimental         measured yields vs predictions
  python run.py compare kinetic              cascade vs kinetic model (ScintillationKinetic, --kinetic-model)
  python run.py all                          predict + figures + compare
  python run.py models                       available models (models/<mixture>/<version>)

Every input gives one ROOT file (hSpectrum, hChannels, channels, windows, lines, populations,
meta) in output/predictions/<model>/, mirroring data/<mixture>/; others go to custom/.
"""

import argparse
import warnings

from cascade import available_models, load_model
from cascade import compare, pipeline
from cascade.model import DEFAULT
from cascade.paths import KINETIC


def run_predict(args):
    model = load_model(args.model)
    paths = pipeline.collect(args.inputs or pipeline.default_inputs(model))
    predictions = pipeline.predict_files(paths, model, args.output)
    print(f"{len(predictions)}/{len(paths)} files -> {pipeline.output_dir(model, args.output)}")


def run_figures(args):
    model = load_model(args.model)
    for folder in pipeline.secondary_figures(model, args.output, args.points) + \
            pipeline.primary_figures(model, args.output, args.points):
        print(f"figures -> {folder}")


def run_compare(args):
    model = load_model(args.model)
    if args.what in ("experimental", "all"):
        folder, _, _ = compare.experimental(model)
        print(f"experimental comparation -> {folder}")
    if args.what in ("kinetic", "all"):
        try:
            folder, _ = compare.kinetic(model, kinetic_dir=args.kinetic, kinetic_model=args.kinetic_model)
            print(f"kinetic comparation -> {folder}")
        except FileNotFoundError as error:
            if args.what == "kinetic":
                raise
            print(f"kinetic comparation skipped: {error}")


def run_models(args):
    for name in available_models():
        description = " ".join(load_model(name).description.split())
        print(f"{name:18s} {description[:110]}{'...' if len(description) > 110 else ''}")


def run_all(args):
    args.inputs, args.what = [], "all"
    run_predict(args)
    run_figures(args)
    run_compare(args)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--model", default=DEFAULT, help=f"models/<mixture>/<version> (default {DEFAULT})")
    commands = parser.add_subparsers(dest="command", required=True)

    predict = commands.add_parser("predict", parents=[common], help="ROOT prediction per input file")
    predict.add_argument("inputs", nargs="*", help="Garfield .root / Degrad .txt files or directories")
    predict.add_argument("--output", help="output folder (default output/predictions/<model>)")
    predict.set_defaults(func=run_predict)

    figures = commands.add_parser("figures", parents=[common], help="standard figures of the model")
    figures.add_argument("--output", help="output folder (default output/predictions/<model>)")
    figures.add_argument("--points", type=int, default=200, help="concentration grid of the smooth curves")
    figures.set_defaults(func=run_figures)

    comparation = commands.add_parser("compare", parents=[common], help="comparations with experiments / the kinetic model")
    comparation.add_argument("what", choices=["experimental", "kinetic", "all"])
    comparation.add_argument("--kinetic", default=KINETIC, help="ScintillationKinetic output/predictions folder")
    comparation.add_argument("--kinetic-model", help="kinetic model to compare with (default <mixture>/v1)")
    comparation.set_defaults(func=run_compare)

    everything = commands.add_parser("all", parents=[common], help="predict + figures + compare")
    everything.add_argument("--output", default=None)
    everything.add_argument("--points", type=int, default=200)
    everything.add_argument("--kinetic", default=KINETIC)
    everything.add_argument("--kinetic-model")
    everything.set_defaults(func=run_all)

    commands.add_parser("models", help="list models").set_defaults(func=run_models)
    args = parser.parse_args()
    with warnings.catch_warnings():
        warnings.simplefilter("default")
        args.func(args)


if __name__ == "__main__":
    main()
