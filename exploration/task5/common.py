"""Shared loading/maths for task 5 figures. Pure Python (no numpy/pandas available).

Reads (read-only): repo results/warmup/feature_selection.csv, results/metadata/main_plate_map_verified.csv,
results/warmup/profiles.csv and the raw per-well CSV. Nothing is written into the repo.
z = (x - mean_DMSO) / sd_DMSO (ddof=1, the 4 DMSO wells), the same definition as analysis/warmup.py.
"""
import csv, math, os, random, re, statistics, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Repo root is two levels up from this file (repo/exploration/task5/common.py).
REPO = HERE.parents[1]
# Raw per-well CSV: give its path in the MAIN_RAW environment variable, or place the
# file at the default location below. Raw data stay out of Git.
RAW = Path(os.environ.get("MAIN_RAW") or REPO / "data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv")

COMPOUNDS = ["Piperine", "Cmpd 1", "Cmpd 2", "Cmpd 3"]
DOSES = ["EC20", "EC50", "EC90"]
CONDITIONS = [("DMSO", "vehicle")] + [(c, d) for c in COMPOUNDS for d in DOSES]
# user-agreed palette consistent with the team figures (see colour-blind check in cvd_check.py)
COLORS = {"DMSO": "#6B6B6B", "Piperine": "#087F8C", "Cmpd 1": "#4263BA", "Cmpd 2": "#C47520", "Cmpd 3": "#8353A4"}


def cname(c, d):
    return f"{c} | {d}"


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def kept_features():
    return [r["feature"] for r in read_csv(REPO / "results/warmup/feature_selection.csv") if r["status"] == "kept"]


def plate_map():
    return {r["well"]: (r["compound"], r["dose"]) for r in read_csv(REPO / "results/metadata/main_plate_map_verified.csv")}


def raw_wells():
    rows = read_csv(RAW)
    out = {}
    for r in rows:
        lab = r["WELL LABEL"].replace(" ", "").replace("-", "")
        out[lab] = r
    return out


def mean(v):
    return sum(v) / len(v)


def sd1(v):
    m = mean(v)
    return math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))


def rms(v):
    return math.sqrt(sum(x * x for x in v) / len(v))


def median(v):
    return statistics.median(v)


def cosine(a, b):
    na = math.sqrt(sum(x * x for x in a)); nb = math.sqrt(sum(x * x for x in b))
    return sum(x * y for x, y in zip(a, b)) / (na * nb)


def pearson(a, b):
    ma, mb = mean(a), mean(b)
    return cosine([x - ma for x in a], [y - mb for y in b])


# ---- feature families -------------------------------------------------------------------------------
SIZE = ["Area", "Form Factor", "Elongation", "Compactness", "Chord Ratio", "Gyration Radius", "Diameter",
        "Nuc/Cell Area", "Org per Cell", "Total Area", "Spacing", "Displacement"]
POS = ["cg X", "cg Y", "Major Axis Angle"]
TEXT = ["Skewness", "Kurtosis", "Energy", "Entropy", "Grey Level", "Run Length", "Run Emphasis"]
FAMILY_ORDER = ["Кількість", "Розмір/форма", "Положення/кут", "Інтенсивність", "Текстура"]


def parse_feature(f):
    obj = f.split()[0]
    ch = re.search(r"(wv\d)$", f).group(1)
    measure = f[len(obj) + 1: -len(ch) - 1]
    if measure == "Nuclei Count":
        fam = "Кількість"
    elif any(measure.startswith(t) or t in measure for t in TEXT):
        fam = "Текстура"
    elif measure in POS:
        fam = "Положення/кут"
    elif measure in SIZE:
        fam = "Розмір/форма"
    else:
        fam = "Інтенсивність"
    return {"feature": f, "object": obj, "channel": ch, "measure": measure, "family": fam, "bckg": "Bckg" in f}


def ordered_features(features):
    """Group: object (Nuclei, Cells, Organelles) -> channel -> measure family -> input order."""
    info = [parse_feature(f) for f in features]
    pos = {f: i for i, f in enumerate(features)}
    oo = {"Nuclei": 0, "Cells": 1, "Organelles": 2}
    info.sort(key=lambda r: (r["family"] != "Кількість", oo[r["object"]], r["channel"],
                             FAMILY_ORDER.index(r["family"]), pos[r["feature"]]))
    return info


def load():
    feats = kept_features()
    pmap = plate_map()
    raw = raw_wells()
    assert len(raw) == 52 and set(raw) == set(pmap), (len(raw), set(pmap) ^ set(raw))
    X = {w: [float(raw[w][f]) for f in feats] for w in pmap}
    ctrl = [w for w, (c, d) in pmap.items() if c == "DMSO"]
    assert len(ctrl) == 4
    mu = [mean([X[w][j] for w in ctrl]) for j in range(len(feats))]
    sd = [sd1([X[w][j] for w in ctrl]) for j in range(len(feats))]
    Z = {w: [(X[w][j] - mu[j]) / sd[j] for j in range(len(feats))] for w in X}
    wells = {cname(*cd): [w for w in pmap if pmap[w] == cd] for cd in CONDITIONS}
    assert all(len(v) == 4 for v in wells.values())
    cells = {w: float(raw[w]["Nuclei Nuclei Count wv1"]) for w in pmap}
    ctrl_cells = mean([cells[w] for w in ctrl])
    prof = {c: [median([Z[w][j] for w in ws]) for j in range(len(feats))] for c, ws in wells.items()}
    return dict(feats=feats, pmap=pmap, X=X, Z=Z, wells=wells, cells=cells, ctrl_cells=ctrl_cells, prof=prof)


def save_text(path, text):
    Path(path).write_text(text, encoding="utf-8")
