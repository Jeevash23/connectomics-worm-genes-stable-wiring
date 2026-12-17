"""Data layer of C4: neuron types, the split, the pair universe, features and wiring classes.

Wiring classes of pairs with a test type are only ever built when stage == "test".
"""
import hashlib
import pathlib
import re

import numpy as np
import pandas as pd
import scipy.io as sio

SALT = "C4-2026-11-29|"
SIBLINGS = [("IL2_DV", "IL2_LR"), ("RMD_DV", "RMD_LR"), ("RME_DV", "RME_LR"), ("ASEL", "ASER")]
DATASETS = ["Dataset%d" % i for i in range(1, 9)]
CELL_CLASSES = ["sensory", "inter", "motor", "modulatory"]
CLASS_ORDER = ["S", "D", "V", "P"]
TABLE_CLASS = {
    "stable": "S",
    "developmentally dynamic (strengthened)": "D",
    "developmentally dynamic (weakened)": "D",
    "variable": "V",
    "post-embryonic brain integration": "P",
}
GENE_SETS = {"cams": "cams", "homeobox": "homeobox", "gpcrs": "gpcrs", "nhrs": "nhrs", "innexins": "innexins"}

_SPECIAL = [
    (re.compile(r"^IL2(DL|DR|VL|VR)$"), "IL2_DV"),
    (re.compile(r"^IL2(L|R)$"), "IL2_LR"),
    (re.compile(r"^RMD(DL|DR|VL|VR)$"), "RMD_DV"),
    (re.compile(r"^RMD(L|R)$"), "RMD_LR"),
    (re.compile(r"^RME(D|V)$"), "RME_DV"),
    (re.compile(r"^RME(L|R)$"), "RME_LR"),
    (re.compile(r"^AWC(L|R)$"), "AWC"),
]


def cell_to_type(cell, types):
    """Map one Witvliet cell name to a CeNGEN type name, or None."""
    if cell in types:
        return cell
    for pat, t in _SPECIAL:
        if pat.match(cell):
            return t if t in types else None
    if len(cell) > 2 and cell[-2:] in ("DL", "DR", "VL", "VR") and cell[:-2] in types:
        return cell[:-2]
    if len(cell) > 1 and cell[-1] in ("L", "R") and cell[:-1] in types:
        return cell[:-1]
    return None


def witvliet_class_name(t):
    if t in ("ASEL", "ASER"):
        return "ASE"
    return t.split("_")[0]


class Paths:
    def __init__(self, root):
        root = pathlib.Path(root)
        self.root = root
        self.w = root / "data/raw/witvliet-nature2021"
        self.c = root / "data/raw/cengen-connectivity-analysis"
        self.expr = self.c / "gene_expr_data/070120_Conn_matching_no_over_expression_averaged_neuron.csv"
        self.ring = self.c / "connectome_data/102820_nerve_ring_connectome_row_neurons.csv"
        self.neurons = self.w / "tables/_neurons.csv"
        self.contact8 = self.w / "data/physical_contact/Dataset8_adjacency.csv"
        self.classes = self.w / "tables/connection_classifications.csv"
        self.synapses = self.w / "tables/synapse_list.csv"


def load_types(paths):
    """Type universe, sibling groups and the development/test split. Uses no wiring table."""
    expr_types = pd.read_csv(paths.expr, nrows=0).columns[1:].tolist()
    ring = [x.strip() for x in open(paths.ring).read().split() if x.strip()]
    neurons = pd.read_csv(paths.neurons).set_index("class")
    contact = pd.read_csv(paths.contact8, index_col=0)
    cells = list(contact.index)
    candidates = [t for t in ring if t in expr_types]
    cell_type = {c: cell_to_type(c, set(candidates)) for c in cells}
    rows = []
    for t in candidates:
        wc = witvliet_class_name(t)
        if wc not in neurons.index:
            continue
        info = neurons.loc[wc]
        members = sorted(c for c, tt in cell_type.items() if tt == t)
        if not members or info["integration"] != "embryonic" or info["type"] not in CELL_CLASSES:
            continue
        rows.append({"type": t, "cell_class": info["type"], "n_cells": len(members), "cells": " ".join(members)})
    types = pd.DataFrame(rows).sort_values("type").reset_index(drop=True)
    group = {}
    for a, b in SIBLINGS:
        if a in set(types["type"]) and b in set(types["type"]):
            group[a] = a
            group[b] = a
    types["group"] = [group.get(t, t) for t in types["type"]]
    split = {}
    for cc in CELL_CLASSES:
        groups = sorted(set(types.loc[types["cell_class"] == cc, "group"]),
                        key=lambda g: hashlib.sha256((SALT + g).encode()).hexdigest())
        for k, g in enumerate(groups):
            split[g] = "test" if k % 2 == 0 else "dev"
    types["split"] = [split[g] for g in types["group"]]
    unmapped = sorted(c for c, tt in cell_type.items() if tt is None or tt not in set(types["type"]))
    return types, unmapped


def load_expression(paths, types):
    """Standardised log expression, types x genes, for the universe types."""
    df = pd.read_csv(paths.expr, index_col=0)
    df = df[~df.index.duplicated(keep="first")]
    x = np.log1p(df[types["type"].tolist()].T.astype(float))
    sd = x.std(axis=0, ddof=0)
    x = x.loc[:, sd > 0]
    z = (x - x.mean(axis=0)) / x.std(axis=0, ddof=0)
    var_rank = x.var(axis=0, ddof=0).sort_values(ascending=False)
    return z, var_rank.index.tolist()


def load_gene_set(paths, name):
    m = sio.loadmat(paths.c / "gene_sets" / (GENE_SETS[name] + ".mat"))
    arr = m[GENE_SETS[name]]
    return [str(v[0]) for v in arr.ravel()]


def build_pairs(paths, types):
    """Pair universe and baseline features. Uses the contact matrix and cell classes only."""
    contact = pd.read_csv(paths.contact8, index_col=0).fillna(0)
    names = types["type"].tolist()
    members = {t: c.split() for t, c in zip(types["type"], types["cells"])}
    T = len(names)
    area = np.zeros((T, T))
    npairs = np.zeros((T, T), dtype=int)
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if i == j:
                continue
            sub = contact.loc[members[a], members[b]].values
            area[i, j] = sub.sum()
            npairs[i, j] = int((sub > 0).sum())
    touch = area > 0
    tot_area = area.sum(axis=1)
    n_partners = touch.sum(axis=1)
    cls = types["cell_class"].tolist()
    split = types["split"].tolist()
    rows = []
    for i in range(T):
        for j in range(T):
            if i == j or not touch[i, j]:
                continue
            rows.append({
                "pre": names[i], "post": names[j], "i": i, "j": j,
                "f_log_area": np.log(area[i, j]), "f_n_cellpairs": npairs[i, j],
                "f_log_area_pre": np.log(tot_area[i]), "f_log_area_post": np.log(tot_area[j]),
                "f_partners_pre": n_partners[i], "f_partners_post": n_partners[j],
                "f_cells_pre": len(members[names[i]]), "f_cells_post": len(members[names[j]]),
                "class_pre": cls[i], "class_post": cls[j],
                "confirmatory": (split[i] == "test") or (split[j] == "test"),
            })
    return pd.DataFrame(rows)


def build_labels(paths, types, pairs, stage):
    """Wiring class and per-dataset synapse counts of each pair.

    In stage "dev" only pairs of two development types receive a class. Every row of the wiring
    tables that involves a cell of a test type is dropped before anything is aggregated.
    """
    assert stage in ("dev", "test")
    members = {t: c.split() for t, c in zip(types["type"], types["cells"])}
    cell_type = {c: t for t, cs in members.items() for c in cs}
    split = dict(zip(types["type"], types["split"]))
    allowed = set(types["type"]) if stage == "test" else {t for t, s in split.items() if s == "dev"}

    tab = pd.read_csv(paths.classes)
    tab["tp"] = tab["pre"].map(cell_type)
    tab["tq"] = tab["post"].map(cell_type)
    tab = tab[tab["tp"].isin(allowed) & tab["tq"].isin(allowed) & (tab["tp"] != tab["tq"])]
    tab["k"] = tab["classification"].map(TABLE_CLASS)
    assert tab["k"].notna().all(), "unknown class name in the authors' table"
    best = {}
    for tp, tq, k in zip(tab["tp"], tab["tq"], tab["k"]):
        cur = best.get((tp, tq))
        if cur is None or CLASS_ORDER.index(k) < CLASS_ORDER.index(cur):
            best[(tp, tq)] = k

    syn = pd.read_csv(paths.synapses, usecols=["dataset", "pre", "post"])
    syn["tp"] = syn["pre"].map(cell_type)
    syn["tq"] = syn["post"].map(cell_type)
    syn = syn[syn["tp"].isin(allowed) & syn["tq"].isin(allowed) & (syn["tp"] != syn["tq"])]
    counts = syn.groupby(["tp", "tq", "dataset"]).size().unstack(fill_value=0)
    counts = counts.reindex(columns=DATASETS, fill_value=0)

    out = []
    for pre, post in zip(pairs["pre"], pairs["post"]):
        if pre not in allowed or post not in allowed:
            out.append({"wclass": "", **{d: -1 for d in DATASETS}})
            continue
        c = counts.loc[(pre, post)].values if (pre, post) in counts.index else np.zeros(len(DATASETS), dtype=int)
        k = best.get((pre, post))
        if k is None:
            k = "U" if c.sum() > 0 else "N"
        out.append({"wclass": k, **dict(zip(DATASETS, [int(v) for v in c]))})
    lab = pd.DataFrame(out)
    lab["n_present"] = [int(sum(1 for d in DATASETS if r[d] > 0)) if r["wclass"] else -1 for _, r in lab.iterrows()]
    return lab


def table_class_totals(paths):
    tab = pd.read_csv(paths.classes, usecols=["classification"])
    return tab["classification"].map(TABLE_CLASS).value_counts().to_dict()
