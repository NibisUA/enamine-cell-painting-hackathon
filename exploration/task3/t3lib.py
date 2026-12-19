"""Shared helpers for Task 3 (pure Python). Read-only access to repo and raw CSV."""
import csv, math, re, os, statistics
from collections import OrderedDict, defaultdict

# Repo root is two levels up from this file (repo/exploration/task3/t3lib.py).
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.dirname(os.path.abspath(__file__))
# Raw per-well CSV: give its path in the MAIN_RAW environment variable,
# or place the file at the default location below. Raw data stay out of Git.
RAW = os.environ.get("MAIN_RAW") or os.path.join(
    REPO, "data", "raw", "main-task", "CP_4T1summary_by_well_raw_data_main_task.csv")
PLATE = os.path.join(REPO, "results", "metadata", "main_plate_map_verified.csv")
PROFILES = os.path.join(REPO, "results", "warmup", "profiles.csv")
COUNT = "Nuclei Nuclei Count wv1"
META = ["Row", "Column", "WELL LABEL", "Z", "T", "Plate ID"]
COMPOUNDS = ["Piperine", "Cmpd 1", "Cmpd 2", "Cmpd 3"]
LEVELS = ["EC20", "EC50", "EC90"]

def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        r = csv.reader(f)
        header = next(r)
        rows = [row for row in r]
    return header, rows

def mean(x): return sum(x) / len(x)
def sd1(x):
    m = mean(x); return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))
def median(x): return statistics.median(x)
def dot(a, b): return sum(p * q for p, q in zip(a, b))
def norm(a): return math.sqrt(dot(a, a))
def cosine(a, b):
    na, nb = norm(a), norm(b)
    return float("nan") if na == 0 or nb == 0 else dot(a, b) / (na * nb)
def pearson(a, b):
    ma, mb = mean(a), mean(b)
    return cosine([v - ma for v in a], [v - mb for v in b])
def ranks(x):
    idx = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x); i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[idx[j + 1]] == x[idx[i]]: j += 1
        for k in range(i, j + 1): r[idx[k]] = (i + j) / 2 + 1
        i = j + 1
    return r
def spearman(a, b): return pearson(ranks(a), ranks(b))
def jaccard(a, b):
    a, b = set(a), set(b); return len(a & b) / len(a | b)
def rms(a): return math.sqrt(sum(v * v for v in a) / len(a))

def load_raw():
    header, rows = read_csv(RAW)
    feats = [h for h in header if h not in META]
    wi = header.index("WELL LABEL")
    data = OrderedDict()
    for row in rows:
        well = re.sub(r"[\s-]", "", row[wi])
        data[well] = {h: float(row[header.index(h)]) for h in feats}
    return feats, data

def load_plate():
    header, rows = read_csv(PLATE)
    wells = OrderedDict()
    for row in rows:
        d = dict(zip(header, row)); wells[d["well"]] = (d["compound"], d["dose"])
    return wells

def zscores(feats, data, plate):
    ctrl = [w for w, (c, d) in plate.items() if c == "DMSO"]
    stats = {}
    for f in feats:
        v = [data[w][f] for w in ctrl]; stats[f] = (mean(v), sd1(v))
    z = {w: {f: (data[w][f] - stats[f][0]) / stats[f][1] for f in feats if stats[f][1] > 0} for w in data}
    return z, stats

def cond_wells(plate):
    cw = OrderedDict()
    for w, (c, d) in plate.items(): cw.setdefault((c, d), []).append(w)
    return cw

def profile(z, wells, feats, drop=None):
    use = [w for i, w in enumerate(wells) if i != drop]
    return [median([z[w][f] for w in use]) for f in feats]

# ---------- feature annotation ----------
def parse_feature(f):
    m = re.match(r"^(Nuclei|Cells|Organelles)\s+(.*)\s+(wv[1-5])$", f)
    assert m, f
    return m.group(1), m.group(2), m.group(3)

def family(measure):
    """Define measure families from names (our own definition)."""
    if "Bckg" in measure: return "background"
    if measure == "Nuclei Count": return "count"
    tex = ["CV", "Skewness", "Kurtosis", "Energy", "Entropy", "Grey Level", "Run Length", "Run Emphasis", "Spreading"]
    if any(t in measure for t in tex): return "texture"
    pos = ["Displacement", "cg X", "cg Y", "Major Axis Angle", "Spacing"]
    if any(t in measure for t in pos): return "position/technical"
    shp = ["Area", "Form Factor", "Elongation", "Gyration", "Compactness", "Chord", "Diameter", "Org per Cell"]
    if any(t in measure for t in shp): return "size/shape"
    if "Intensity" in measure or "Light Flux" in measure: return "intensity"
    return "UNCLASSIFIED"

def flags(f):
    o, m, c = parse_feature(f)
    bck = "Bckg" in m
    ratio = "/" in m
    return {"bckg": bck, "ratio": ratio, "bckg_ratio": bck and ratio}

def load_kept():
    header, rows = read_csv(PROFILES)
    return header[1:]
