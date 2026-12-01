"""
    Read the ntuples, build lepton/Z/ZZ four-vectors, compute angular
    variables and write one skim per sample and channel.
    It also compute weights and add them to the skim file.

    python preparing_data.py                       # all samples, all channels
    python preparing_data.py --channels eemm --samples LL
"""
import argparse

from configuration import SAMPLES, TREES, skim_path
from functions import compute_observables, load_events, write_skim, load_metainfo, compute_w


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--channels", nargs="+", choices=sorted(TREES), default=sorted(TREES))
    parser.add_argument("--samples", nargs="+", choices=list(SAMPLES), default=list(SAMPLES))
    args = parser.parse_args()


    for sample in args.samples:
        metainfo = load_metainfo(sample)
        for channel in args.channels:
            events = load_events(sample, channel)
            weights = compute_w(events, metainfo)
            columns = compute_observables(events, channel)
            columns["weights"] = weights
            output = skim_path(sample, channel)
            write_skim(columns, output)
            n = len(columns["ZZ_mass"])
            print(f"{sample:>3}/{channel}: {n:>7} events -> {output}")


if __name__ == "__main__":
    main()
