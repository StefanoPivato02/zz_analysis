"""Helper functions: reading ntuples, building four-vectors, angular
variables, and reading/writing skims."""
import numpy as np
import uproot
import vector

from configuration import (
    BRANCHES_BY_CHANNEL,
    LUMINOSITY,
    CHANNEL_IDS,
    METAINFO,
    EVENT_BRANCHES,
    GENERAL_INFO,
    LEPTON_PAIRS,
    SAMPLES,
    SKIM_TREE,
    TREES,
    Z_MASS,
    FEATURES,
    skim_path,
)


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------
def branches_for_channel(channel):
    """Every branch needed from the ntuple for a given channel."""
    branches = set(EVENT_BRANCHES)
    for components in BRANCHES_BY_CHANNEL[channel].values():
        branches.update(components.values())
    return sorted(branches)


def load_events(sample, channel):
    """Read the needed branches into a dict of numpy arrays."""
    root_path = SAMPLES[sample]["file"]
    tree_path = TREES[channel]
    branches = branches_for_channel(channel)

    with uproot.open(root_path) as root_file:
        tree = root_file[tree_path]
        missing = sorted(set(branches) - set(tree.keys()))
        if missing:
            raise ValueError(
                f"{root_path} [{tree_path}]: missing branches: {', '.join(missing)}"
            )
        return tree.arrays(branches, library="np")


def load_metainfo(sample):
    """Read the branches inside metaInfo tree and save them into a dict of np arrays """
    root_path = SAMPLES[sample]["file"]
    tree_path = METAINFO
    with uproot.open(root_path) as root_file:
        metainfo = root_file[tree_path]
        return metainfo.arrays(GENERAL_INFO,library="np")



# ---------------------------------------------------------------------------
# Computing weights
# ---------------------------------------------------------------------------
def compute_w(events, metainfo):
    """Compute weights and returns an array with a weight for each event"""
    n_ev = metainfo["nevents"].sum()
    weights = events["genWeight"] * events["L1prefiringWeight"] * (LUMINOSITY / n_ev)
    return weights




# ---------------------------------------------------------------------------
# Four-vectors
# ---------------------------------------------------------------------------
def lepton_four_vectors(events, channel):
    """Return {lepton: (p4, charge)} for every lepton of the channel."""
    leptons = {}
    for lepton, br in BRANCHES_BY_CHANNEL[channel].items():
        p4 = vector.array({
            "pt": events[br["Pt"]],
            "eta": events[br["Eta"]],
            "phi": events[br["Phi"]],
            "mass": events[br["Mass"]],
        })
        leptons[lepton] = (p4, events[br["Charge"]])
    return leptons


def where_p4(mask, a, b):
    """Per-event choice between two four-vector arrays: a where mask else b."""
    return vector.array({
        "px": np.where(mask, a.px, b.px),
        "py": np.where(mask, a.py, b.py),
        "pz": np.where(mask, a.pz, b.pz),
        "E": np.where(mask, a.E, b.E),
    })


def build_z(lep_a, lep_b):
    """Build a Z candidate from two leptons, ordering them by charge.

    Returns a dict with the Z four-vector ("p4") and the negative ("lm")
    and positive ("lp") lepton four-vectors.
    """
    (p4_a, q_a), (p4_b, _q_b) = lep_a, lep_b
    a_is_negative = q_a < 0
    return {
        "p4": p4_a + p4_b,
        "lm": where_p4(a_is_negative, p4_a, p4_b),
        "lp": where_p4(a_is_negative, p4_b, p4_a),
    }


def order_z_candidates(z_a, z_b):
    """Return (Z1, Z2) with Z1 the candidate closest to the nominal Z mass."""
    a_is_z1 = np.abs(z_a["p4"].mass - Z_MASS) <= np.abs(z_b["p4"].mass - Z_MASS)
    z1 = {key: where_p4(a_is_z1, z_a[key], z_b[key]) for key in z_a}
    z2 = {key: where_p4(a_is_z1, z_b[key], z_a[key]) for key in z_a}
    return z1, z2


def build_candidates(events, channel):
    """Leptons -> (Z1, Z2, ZZ four-vector)."""
    leptons = lepton_four_vectors(events, channel)
    (a1, a2), (b1, b2) = LEPTON_PAIRS[channel]
    z_a = build_z(leptons[a1], leptons[a2])
    z_b = build_z(leptons[b1], leptons[b2])
    z1, z2 = order_z_candidates(z_a, z_b)
    zz = z1["p4"] + z2["p4"]
    return z1, z2, zz


# ---------------------------------------------------------------------------
# Functions used to compute the angular variables required for the analysis
# ---------------------------------------------------------------------------
def cos_angle(a, b):
    """cos of the angle between the 3-momenta of two vectors."""
    a3, b3 = a.to_3D(), b.to_3D()
    return a3.dot(b3) / (a3.mag * b3.mag)


def cos_theta(lepton, z, zz):
    """
    cos(theta_1/3) of `lepton` from the decay of `z` (AngularVars.cosTheta).
    Angle between
      - the positive lepton in the Z rest frame;
      - the Z boosted in the 4l (ZZ) rest frame.
    """
    lepton_in_z = lepton.boostCM_of_p4(z)
    z_in_zz = z.boostCM_of_p4(zz)
    return cos_angle(lepton_in_z, z_in_zz)


def cos_theta_star(z, zz):
    """
    cos(theta*) for both Z1 and Z2 bosons.
    Angle between 
      - Z direction in the ZZ rest frame;
      - ZZ direction in the lab frame.
    """
    z_in_zz = z.boostCM_of_p4(zz)
    return cos_angle(z_in_zz, zz)


def delta_yy(a, b):
    """
    Compute |Delta y| between the rapidities of two 4-vectors a and b
    """
    a_rapidity = a.rapidity
    b_rapidity = b.rapidity
    return abs(a_rapidity - b_rapidity)


def angular_variables(z1, z2, zz):
    """All angular observables. Add new ones here; each must return one value per event."""
    return {
        "cos_theta_1": cos_theta(z1["lp"], z1["p4"], zz),
        "cos_theta_3": cos_theta(z2["lp"], z2["p4"], zz),
        "cos_theta_star1": cos_theta_star(z1["p4"], zz),
        "cos_theta_star2": cos_theta_star(z2["p4"], zz),
        "delta_yy": delta_yy(z1["p4"], z2["p4"]),
    }


# ---------------------------------------------------------------------------
# Observables written to the skim
# ---------------------------------------------------------------------------
def kinematics(prefix, p4, rapidity=False):
    out = {
        f"{prefix}_pt": p4.pt,
        f"{prefix}_eta": p4.eta,
        f"{prefix}_phi": p4.phi,
        f"{prefix}_theta": p4.theta,
        f"{prefix}_mass": p4.mass,
    }
    if rapidity:
        out[f"{prefix}_rapidity"] = p4.rapidity
    return out


def compute_observables(events, channel):
    """
    Everything stored in the skim for one sample/channel.
    Column names do not depend on the channel, so channels can be merged.
    """
    z1, z2, zz = build_candidates(events, channel)

    out = {name: events[name] for name in sorted(EVENT_BRANCHES)}
    out["channel"] = np.full(len(zz), CHANNEL_IDS[channel], dtype=np.int32)

    out.update(kinematics("ZZ", zz, rapidity=True))
    for name, z in (("Z1", z1), ("Z2", z2)):
        out.update(kinematics(name, z["p4"], rapidity=True))
        out.update(kinematics(f"{name}_lm", z["lm"]))
        out.update(kinematics(f"{name}_lp", z["lp"]))

    out.update(angular_variables(z1, z2, zz))
    return {key: np.asarray(value) for key, value in out.items()}


# ---------------------------------------------------------------------------
# Skim I/O
# ---------------------------------------------------------------------------
def write_skim(columns, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with uproot.recreate(path) as out:
        out[SKIM_TREE] = columns


def load_skim(sample, channels, columns=None):
    """Read the skim of one sample, merging the requested channels."""
    parts = []
    for channel in channels:
        path = skim_path(sample, channel)
        if not path.exists():
            raise FileNotFoundError(f"{path} not found: run preparing_data.py first")
        with uproot.open(path) as f:
            parts.append(f[SKIM_TREE].arrays(columns, library="np"))
    return {key: np.concatenate([p[key] for p in parts]) for key in parts[0]}


# ---------------------------------------------------------------------------
# BDT functions
# ---------------------------------------------------------------------------
def load_dataset(channels):
    """
    Prepare the objects for the BDT.
     - X is a (n_events, n_features) matrix; 
     - y is an array with 1=LL (else 0);
     - w is an array with the physical weights for each event.
    """
    data = {s: load_skim(s, channels, FEATURES + ["weights"]) for s in SAMPLES}
    X_parts, y_parts, w_parts = [], [], []
    for sample in SAMPLES:
        cols = data[sample]
        x_sample = np.column_stack([cols[f] for f in FEATURES])
        X_parts.append(x_sample)
        label = 1 if sample == "LL" else 0
        y_sample = np.full(len(cols["weights"]), label)
        y_parts.append(y_sample)
        w_parts.append(cols["weights"])
    X = np.concatenate(X_parts)
    y = np.concatenate(y_parts)
    w = np.concatenate(w_parts)
    return X, y, w