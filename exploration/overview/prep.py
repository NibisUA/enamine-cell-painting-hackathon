"""Prepare data.json for the interactive scheme page. Read-only on the repo and the raw CSV.
Pure Python. Usage: python prep.py  (RAW path below, override with MAIN_RAW env)."""
import csv, json, math, os, re, statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]          # exploration/overview/ -> repo root
RAW = Path(os.environ.get("MAIN_RAW")
           or REPO / "data/raw/main-task/CP_4T1summary_by_well_raw_data_main_task.csv")
COMPOUNDS = ["Piperine", "Cmpd 1", "Cmpd 2", "Cmpd 3"]
LEVELS = ["EC20", "EC50", "EC90"]

def rd(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def r4(x): return round(x, 4)

# ---- features (kept 108, input order from profiles.csv) ----
prof_rows = rd(REPO / "results/warmup/profiles.csv")
feats_in = [c for c in prof_rows[0].keys() if c != "condition"]
assert len(feats_in) == 108

def parse(f):
    m = re.match(r"^(Nuclei|Cells|Organelles)\s+(.*)\s+(wv[1-5])$", f)
    return m.group(1), m.group(2), m.group(3)

def family(meas):
    if "Bckg" in meas: return "background"
    if meas == "Nuclei Count": return "count"
    if any(t in meas for t in ["CV", "Skewness", "Kurtosis", "Energy", "Entropy", "Grey Level", "Run Length", "Run Emphasis", "Spreading"]): return "texture"
    if any(t in meas for t in ["Displacement", "cg X", "cg Y", "Major Axis Angle", "Spacing"]): return "position/technical"
    if any(t in meas for t in ["Area", "Form Factor", "Elongation", "Gyration", "Compactness", "Chord", "Diameter", "Org per Cell"]): return "size/shape"
    if "Intensity" in meas or "Light Flux" in meas: return "intensity"
    raise ValueError(meas)

FAM_ORDER = ["size/shape", "position/technical", "intensity", "background", "texture"]
OBJ_ORDER = {"Nuclei": 0, "Cells": 1, "Organelles": 2}
info = {}
for i, f in enumerate(feats_in):
    o, m, c = parse(f)
    info[f] = dict(n=f, o=o, c=c, m=m, fam=family(m), bk=int("Bckg" in m), ra=int("/" in m), cnt=int(m == "Nuclei Count"), i=i)
    info[f]["br"] = int(info[f]["bk"] and info[f]["ra"])
cnt = [f for f in feats_in if info[f]["cnt"]]
rest = [f for f in feats_in if not info[f]["cnt"]]
rest.sort(key=lambda f: (OBJ_ORDER[info[f]["o"]], info[f]["c"], FAM_ORDER.index(info[f]["fam"]), info[f]["i"]))
order = cnt + rest
assert len(order) == 108 and sum(info[f]["bk"] for f in order) == 13

# ---- wells, plate map, z ----
pm = {r["well"]: r for r in rd(REPO / "results/metadata/main_plate_map_verified.csv")}
raw = {}
for r in rd(RAW):
    raw[r["WELL LABEL"].replace(" ", "").replace("-", "")] = r
assert set(raw) == set(pm) and len(raw) == 52
X = {w: [float(raw[w][f]) for f in order] for w in pm}
ctrl = [w for w in pm if pm[w]["compound"] == "DMSO"]
assert len(ctrl) == 4
mu = [st.mean(X[w][j] for w in ctrl) for j in range(108)]
sd = [st.stdev([X[w][j] for w in ctrl]) for j in range(108)]
Z = {w: [(X[w][j] - mu[j]) / sd[j] for j in range(108)] for w in pm}

conds = [("DMSO", "vehicle")] + [(c, l) for c in COMPOUNDS for l in LEVELS]
cond_objs = []
for c, l in conds:
    ws = sorted([w for w in pm if (pm[w]["compound"], pm[w]["dose"]) == (c, l)], key=lambda w: (int(w[1:]), w[0]))
    assert len(ws) == 4
    cond_objs.append(dict(id=f"{c} | {l}", comp=c, lvl=l, wells=ws))
cidx = list(order).index(cnt[0])
cell_ix = order.index("Nuclei Nuclei Count wv1")
nucarea_ix = order.index("Nuclei Area wv1")

# reference profiles (repo profiles.csv) in OUR feature order
ref = {r["condition"]: [float(r[f]) for f in order] for r in prof_rows}
# repo tables for in-page cross-check (all-108 only)
eff = {r["condition"]: dict(rms=float(r["effect_rms_z"]), norm=float(r["euclidean_norm_z"]), med=float(r["median_abs_z"]), s2=float(r["share_abs_z_above_2"])) for r in rd(REPO / "results/main/effect_measures.csv")}
spread = {r["condition"]: float(r["mean_within_distance"]) for r in rd(REPO / "results/main/replicate_spread.csv")}
sep = [[r["condition_1"], r["condition_2"], float(r["between_distance"]), float(r["mean_within_distance"]), float(r["separation_ratio"])] for r in rd(REPO / "results/main/condition_separation.csv")]
drop = {}
for r in rd(REPO / "results/main/replicate_dropout.csv"):
    drop.setdefault(r["condition"], []).append([r["dropped_well"], r["nearest_unchanged"] == "True", round(float(r["rms_change_pct"]), 1), r["nearest_full"]])
# task3 static tables
split_half = [[r["compound"], r["level"], float(r["ALL108"]), float(r["NoBckg95"]), float(r["NoBckg_NoCount94"])] for r in rd(REPO / "exploration/task3/C_split_half_cosine_ceiling.csv")]
tiebreak = [[r["set"], r["level"], r["compound"], r["dimension"], r["top_group_original_order"], int(r["n_orders_same_top"]), int(r["n_orders"]), r["distribution"]] for r in rd(REPO / "exploration/task3/D_tiebreak_summary.csv")]
core = [dict(kind=r["kind"], lvl=r["level"], forc=r["for"], f=r["feature"], z=[float(r["z_" + c]) for c in COMPOUNDS]) for r in rd(REPO / "exploration/task3/C_core_vs_specific.csv")]
loo = [[r["level"], r["set"], r["A"], r["B"], float(r["cosine_full"]), float(r["min_LOO"]), float(r["max_LOO"])] for r in rd(REPO / "exploration/task3/D_loo_pair_cosine_range.csv")]
tnuc = [[r["level"], r["compound"], int(r["n_top2_exactly_NucWv1_CellsWv4"]), int(r["n_both_in_top3"])] for r in rd(REPO / "exploration/task3/D_tiebreak_NucWv1_CellsWv4.csv")]

data = dict(
    feats=[{k: info[f][k] for k in ("n", "o", "c", "m", "fam", "bk", "ra", "br", "cnt")} for f in order],
    conds=cond_objs,
    z={w: [r4(v) for v in Z[w]] for w in pm},
    cells={w: int(X[w][cell_ix]) for w in pm},
    nucarea={w: round(X[w][nucarea_ix], 1) for w in pm},
    ctrl_cells=st.mean(X[w][cell_ix] for w in ctrl),
    ref={k: [r4(v) for v in vs] for k, vs in ref.items()},
    repo_eff=eff, repo_spread=spread, repo_sep=sep, dropout=drop,
    split_half=split_half, tiebreak=tiebreak, core=core, loo=loo, tnuc=tnuc,
)
(HERE / "data.json").write_text(json.dumps(data, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
print("ok", len(json.dumps(data)), "bytes; cell_ix", cell_ix)
