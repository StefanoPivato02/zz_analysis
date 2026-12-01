"""Plotting functions."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from configuration import SAMPLES

hep.style.use(hep.style.CMS)


def hep_format(fig, ax, output, rlabel, headroom=True):
    hep.cms.label("Private work", data=False, rlabel=rlabel, ax=ax, loc=0)
    if headroom:  # leave space for the legend above the histograms
        low, high = ax.get_ylim()
        if ax.get_yscale() == "log":
            ax.set_ylim(low, high * (high / low) ** 0.35)
        else:
            ax.set_ylim(low, high * 1.35)
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(output.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)
    print(f"--- saved {output.with_suffix('.png')}")


def plot_distribution(data, spec, output, density=True, weights=None, rlabel=""):
    """
    Overlay one variable for several samples.
    data: {sample: values}
    spec: entry of configuration.PLOTS
    """
    n_bins, low, high = spec["bins"]
    edges = np.linspace(low, high, n_bins + 1)

    if weights is not None and not density:
        fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 9), sharex=True, gridspec_kw={"height_ratios": [3,1], "hspace":0.1})
    else:
        fig, ax = plt.subplots(figsize=(10,9))
        rax = None
        
    hists = {}
    sumw2s = {}
    
    for sample, values in data.items():
        w = weights[sample] if weights is not None else np.ones_like(values)
        hist, _ = np.histogram(values, bins=edges, weights=w)
        sumw2, _ = np.histogram(values, bins=edges, weights=w**2)
        err = np.sqrt(sumw2)
        hists[sample] = hist
        sumw2s[sample] = sumw2
        if density and hist.sum() > 0:
            scale = (hist.sum() * np.diff(edges))
            hist = hist / scale
            err = err / scale
        style = SAMPLES[sample]
            
        hep.histplot(hist, edges, ax=ax, yerr=err, label=style["label"], color=style["color"],
                     histtype="step", linewidth=2.5)
        hep.histplot(hist, edges, ax=ax, color=style["color"], histtype="fill", alpha=0.05)

    ax.set_xlim(low, high)
    xlabel = f"{spec['xlabel']} [{spec['unit']}]" if spec["unit"] else spec["xlabel"]
    
    if rax is not None:
        num = hists["LL"]
        den = hists["LT"] + hists["TT"]
        sumw2_num = sumw2s["LL"]
        sumw2_den = sumw2s["LT"] + sumw2s["TT"]
        ratio = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
        sumw2_ratio = np.divide(sumw2_num, den**2, out=np.zeros_like(num), where=den > 0) + np.divide(sumw2_den*(num**2), den**4, out=np.zeros_like(num), where=den > 0)
        ratio_err = np.sqrt(sumw2_ratio)
        hep.histplot(ratio, edges, yerr=ratio_err, ax=rax, histtype="errorbar", color="black", markersize=12)
        rax.set_ylabel(r"$Z_L Z_L /ZZ$")
        rax.set_xlabel(xlabel)
    else:
        ax.set_xlabel(xlabel)

    if density:
        ylabel = rf"1/N dN/dx [{spec['unit']}$^{{-1}}$]" if spec['unit'] else "1/N dN/dx"
    else:
        ylabel = "Events"
    ax.set_ylabel(ylabel)
    
    info_text = "weighted" if weights is not None else "unweighted"
    ax.text(0.03, 0.98, info_text, transform=ax.transAxes, ha="left", va="top", fontsize=18)
    if spec.get("logy", False):
        ax.set_yscale("log")
    ax.grid(linestyle=":")
    ax.legend(frameon=True, facecolor="white", edgecolor="black", ncols=1, loc="upper right")
    hep_format(fig, ax, output, rlabel)
