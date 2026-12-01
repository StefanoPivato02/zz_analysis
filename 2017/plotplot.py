"""
    Plot the variables defined in configuration.PLOTS from the skims,
    overlaying the LL / LT / TT samples.

    python plotplot.py                               # every channel
    python plotplot.py --combined                    # plots the combined distributions (with all channels together)
    python plotplot.py --channels eemm --variables cos_theta_1 Z1_mass
    python plotplot.py --norm                        # normalized distributions
    python plotplot.py --weight                      # weighted distributions (genWeight + L1prefiring)
"""
import argparse

from configuration import CHANNEL_LABELS, PLOT_DIR, PLOTS, SAMPLES, TREES, YEAR
from functions import load_skim
from plotters import plot_distribution


def make_plots(channels, variables, use_weight, norm, tag):
    columns = sorted(set(variables))
    if use_weight:
        columns.append("weights")
    data = {s: load_skim(s, channels, columns) for s in SAMPLES}
    if use_weight:
        weights = {s: data[s]["weights"] for s in SAMPLES}
    else:
        weights = None
    if len(channels) == 1:
        rlabel = f"{CHANNEL_LABELS[channels[0]]} ({YEAR})"
    elif set(channels) == set(TREES):
        rlabel = rf"$4\ell$ ({YEAR})"
    else:
        rlabel = f"{' + '.join(CHANNEL_LABELS[c] for c in channels)} ({YEAR})"

    mode = "weighted" if use_weight else "unweighted"
    if norm:
        mode += "_norm"

    for var in variables:
        plot_distribution(
            {s: data[s][var] for s in SAMPLES},
            PLOTS[var],
            PLOT_DIR / "distributions" / mode / tag / PLOTS[var].get("group", "") / f"{var}_{mode}",
            density=norm,
            weights=weights,
            rlabel=rlabel,
        )



def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--channels", nargs="+", choices=sorted(TREES), default=sorted(TREES))
    parser.add_argument("--variables", nargs="+", choices=sorted(PLOTS), default=list(PLOTS))
    parser.add_argument("--weight", action="store_true", help="apply weights to events")
    parser.add_argument("--norm", action="store_true", help="normalized plot shapes")
    parser.add_argument("--combined", action="store_true", help="make the plots with all channels merged")
    args = parser.parse_args()
    norm = args.norm
    weight = args.weight

    if args.combined and len(args.channels) > 1:
        make_plots(args.channels, args.variables, weight,  norm, "combined")
    else:
        for channel in args.channels:
            make_plots([channel], args.variables, weight, norm, channel)



if __name__ == "__main__":
    main()
