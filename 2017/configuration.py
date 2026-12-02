"""Central configuration: input files, trees, branches, output paths,
plot definitions and colours.

Everything the other scripts need to know about the data lives here, so
adding a sample, a channel or a plotted variable should only
require editing this file.
"""
from pathlib import Path
import math  # noqa: E402


# ---------------------------------------------------------------------------
# General
# ---------------------------------------------------------------------------
YEAR = 2017
Z_MASS = 91.1876  # GeV, used to order the two Z candidates (Z1 = closest)
LUMINOSITY = 42070 # pb^{-1} ok twiki.cern with 0.82% uncertainty (Golden Legacy)

BASE_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = Path("/data_CMS/cms/pivato/zz_analysis")
SKIM_DIR = BASE_DIR / "skim" / str(YEAR)    # output of preparing_data.py
PLOT_DIR = BASE_DIR / "plots" / str(YEAR)   # output of plotplot.py


# ---------------------------------------------------------------------------
# Colours
# ---------------------------------------------------------------------------
COLORS = [
    "#7021dd",
    "#9c9ca1",
    "#964a8b",
    "#e42536",
    "#f89c20",
    "#5790fc",
]


# ---------------------------------------------------------------------------
# Samples
#   file  : input ROOT file
#   label : legend label
#   color : plotting colour
# ---------------------------------------------------------------------------
SAMPLES = {
    "LL": {
        "file": DATA_DIR / f"Z0Z0_{YEAR}.root",
        "label": r"$Z_L Z_L$",
        "color": COLORS[5],
    },
    "LT": {
        "file": DATA_DIR / f"Z0ZT_{YEAR}.root",
        "label": r"$Z_L Z_T$",
        "color": COLORS[4],
    },
    "TT": {
        "file": DATA_DIR / f"ZTZT_{YEAR}.root",
        "label": r"$Z_T Z_T$",
        "color": COLORS[3],
    },
}


# ---------------------------------------------------------------------------
# Channels / trees
# ---------------------------------------------------------------------------
TREES = {
    "eeee": "eeee/ntuple",
    "eemm": "eemm/ntuple",
    "mmmm": "mmmm/ntuple",
}

METAINFO = "metaInfo/metaInfo"

CHANNEL_LABELS = {
    "eeee": r"$4e$",
    "eemm": r"$2e2\mu$",
    "mmmm": r"$4\mu$",
}

# Integer code stored in the skim to remember the channel of each event.
CHANNEL_IDS = {"eeee": 0, "eemm": 1, "mmmm": 2}

# Lepton pairs forming the two Z candidates, as stored in the ntuple.
# The order here is *not* the Z1/Z2 order: Z1/Z2 are re-assigned per event
# by closeness to Z_MASS in functions.order_z_candidates.
LEPTON_PAIRS = {
    "eeee": (("e1", "e2"), ("e3", "e4")),
    "eemm": (("e1", "e2"), ("m1", "m2")),
    "mmmm": (("m1", "m2"), ("m3", "m4")),
}


# ---------------------------------------------------------------------------
# Branches to read
# ---------------------------------------------------------------------------
# Per-lepton branch = f"{lepton}{component}", e.g. "e1Pt".
LEPTON_COMPONENTS = ("Pt", "Eta", "Phi", "Mass", "Charge")

BRANCHES_BY_CHANNEL = {}
for channel, pairs in LEPTON_PAIRS.items():
    BRANCHES_BY_CHANNEL[channel] = {}
    for pair in pairs:
        for lepton in pair:
            BRANCHES_BY_CHANNEL[channel][lepton] = {}
            for comp in LEPTON_COMPONENTS:
                BRANCHES_BY_CHANNEL[channel][lepton][comp] = f"{lepton}{comp}"


# Event-level branches copied unchanged into the skim (same name in all channels). Add anything else you want to carry along here.
EVENT_BRANCHES = ("run", "lumi", "evt", "genWeight", "nJets", "mjj", "L1prefiringWeight", "L1prefiringWeightUp", "L1prefiringWeightDn")
GENERAL_INFO = ("run", "lumi", "nevents", "summedWeights")


# ---------------------------------------------------------------------------
# Skim output
# ---------------------------------------------------------------------------
SKIM_TREE = "events"


def skim_path(sample, channel):
    return SKIM_DIR / sample / f"{channel}.root"



# ---------------------------------------------------------------------------
# Plots: variable name in the skim -> binning / label
#   bins   : (n_bins, min, max)
#   xlabel : axis label
#   logy   : log scale on y (optional, default False)
#   unit   : unit of the related variable
#   group  : sub-folder of the output (one per system)
# ---------------------------------------------------------------------------


# system prefix in the skim -> (LaTeX label, output folder)
SYSTEMS = {
    "ZZ": (r"4\ell", "ZZ"),
    "Z1": (r"Z_1", "Z1"),
    "Z2": (r"Z_2", "Z2"),
    "Z1_lm": (r"\ell^-_{Z_1}", "leptons"),
    "Z1_lp": (r"\ell^+_{Z_1}", "leptons"),
    "Z2_lm": (r"\ell^-_{Z_2}", "leptons"),
    "Z2_lp": (r"\ell^+_{Z_2}", "leptons"),
}

# quantity -> (label pattern, binning per kind of system, unit, logy)
# kind: "ZZ", "Z" or "lep"
_QUANTITIES = {
    "pt": (r"$p_{{\mathrm{{T}}}}({tex})$", {"ZZ": (40, 0, 400), "Z": (50, 0, 500), "lep": (30, 0, 300)}, "GeV", True),
    "eta": (r"$\eta({tex})$", {"ZZ": (40, -8, 8), "Z": (40, -6, 6), "lep": (40, -2.6, 2.6)}, "", False),
    "phi": (r"$\phi({tex})$", {"ZZ": (32, -math.pi, math.pi), "Z": (32, -math.pi, math.pi), "lep": (32, -math.pi, math.pi)}, "rad", False),
    "theta": (r"$\theta({tex})$",  {"ZZ": (40, 0, math.pi), "Z": (40, 0, math.pi), "lep": (40, 0, math.pi)}, "rad", False),
    "mass": (r"$m({tex})$", {"ZZ": (50, 50, 1050), "Z": (58, 4, 120)}, "GeV", None),  # None: log only for ZZ
    "rapidity": (r"$y({tex})$", {"ZZ": (40, -2.5, 2.5), "Z": (40, -2.5, 2.5)}, "", False),
}


def _kind(system):
    return "ZZ" if system == "ZZ" else ("Z" if system in ("Z1", "Z2") else "lep")


PLOTS = {}
for _system, (_tex, _group) in SYSTEMS.items():
    for _q, (_label, _bins, _unit, _logy) in _QUANTITIES.items():
        _k = _kind(_system)
        if _k not in _bins:  # e.g. no mass/rapidity for single leptons
            continue
        PLOTS[f"{_system}_{_q}"] = {
            "bins": _bins[_k],
            "xlabel": _label.format(tex=_tex),
            "unit": _unit,
            "logy": (_k == "ZZ") if _logy is None else _logy,
            "group": _group,
        }

# Per-variable overrides of the generic binning
PLOTS["Z1_mass"]["bins"] = (60, 60, 120)  # Z1 is the pair closest to m_Z

# Angular variables
PLOTS["cos_theta_1"] = {"bins": (20, -1, 1), "xlabel": r"$\cos\theta_1$", "unit": "", "group": "angular"}
PLOTS["cos_theta_3"] = {"bins": (20, -1, 1), "xlabel": r"$\cos\theta_3$", "unit": "", "group": "angular"}
PLOTS["cos_theta_star1"] = {"bins": (20, -1, 1), "xlabel": r"$\cos\theta^{*}(Z_1)$", "unit": "", "group": "angular"}
PLOTS["cos_theta_star2"] = {"bins": (20, -1, 1), "xlabel": r"$\cos\theta^{*}(Z_2)$", "unit": "", "group": "angular"}
PLOTS["delta_yy"] = {"bins": (20, 0, 4), "xlabel": r"$|\Delta y _{ZZ}|$", "unit": "", "group": "angular"}



# ---------------------------------------------------------------------------
# BDT configuration.
# Setting up the columns used for the training -> token from angular_variables
# ---------------------------------------------------------------------------

FEATURES = [
    "cos_theta_1",
    "cos_theta_3",
    "cos_theta_star1",
    "delta_yy",
]
