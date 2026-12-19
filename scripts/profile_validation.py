#!/usr/bin/env python3
"""Validate a replicate-profile effect-size pipeline against random data.

THE PIPELINE UNDER TEST
  1. Standardize every feature against a control group:  z = (x - mean_ctrl) / sd_ctrl
     (sd with ddof=1, estimated from the control group's replicates alone).
  2. Profile of a group = median z per feature across that group's replicates.
  3. Effect size of a group = RMS of its profile.
  4. Separation of two groups = distance between their profiles, divided by the mean
     replicate spread of the two, where spread = mean pairwise distance between a
     group's replicate z-vectors. A ratio above 1 is usually called "separated".

WHY IT NEEDS VALIDATING
  The control SD comes from a handful of replicates, so it is a noisy estimate. Dividing
  by a noisy denominator inflates z: with r control replicates, E[sigma^2/s^2] grows as
  (r-1)/(r-3), which is 3 at r=4. The pipeline can therefore report a sizeable effect
  where no effect exists, and it overstates effects that are real. This script measures
  both, so a reported effect size can be compared against what noise alone produces.

  It also matters that effect size is read off whichever group scores highest. Looking at
  g groups and reporting the largest is not the same test as looking at one group chosen
  in advance, so the threshold below is built from the maximum across groups.

WHAT IT DOES
  NEGATIVE CONTROL  Build data with no group effect at all, run the pipeline, and report
                    what it finds. This yields the threshold an effect must clear.
  POSITIVE CONTROL  Plant an effect of known size (k features shifted by d true SDs) and
                    check whether the pipeline recovers its magnitude and names the right
                    features. This yields the smallest effect the pipeline can detect.
  BLIND CASE        Build a dataset whose structure is hidden in a separate answer key:
                    which groups are active, how strongly, through which features, which
                    groups share a mechanism, which series rises with level and which
                    does not, and which group's effect rests on a single replicate.
                    Analyse it without the key, then score the analysis against it.
                    Unlike the positive control above, the answer is not available to
                    the code doing the analysis, so a method that quietly assumes what
                    it is looking for cannot pass.

RUNNING IT
  Standalone, no input and no services:
      python scripts/profile_validation.py
  It then generates its own matrix locally with the standard library's random module.
  Nothing is fetched and nothing is sent anywhere.

  A blind case, to test the whole workflow rather than one statistic:
      python scripts/profile_validation.py --make-case cases/01 --seed 7
      # move cases/01/key.json out of reach, analyse cases/01/table.csv, then:
      python scripts/profile_validation.py --score cases/01

  Shape and noise structure are arguments, never constants, so the same code covers any
  experiment of this form:
      python scripts/profile_validation.py --groups 20 --replicates 6 --features 200
      python scripts/profile_validation.py --factor-share 0

  The synthetic source shows the mechanism and gives a rough scale, but it will not
  match a real threshold: measured features are more strongly correlated and longer
  tailed than any tidy generator. For a threshold you intend to quote, pass --input
  and let the noise come from your own replicates.

  Against a table of your own (a CSV: one column naming each sample's group, the rest
  numeric features), the noise is resampled from that table's own within-group residuals
  instead of being synthesized:
      python scripts/profile_validation.py --input table.csv --group-column group \
             --control-group control

Stdlib only; no third-party packages. Deterministic given --seed.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import sys
from typing import Sequence

Matrix = list[list[float]]      # one row per sample
Grouped = list[Matrix]          # group 0 is always the control group


# ---------------------------------------------------------------- statistics

def _mean(xs: Sequence[float]) -> float:
    return sum(xs) / len(xs)


def _sd(xs: Sequence[float]) -> float:
    """Sample standard deviation, ddof=1."""
    n = len(xs)
    if n < 2:
        return 0.0
    m = sum(xs) / n
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))


def _median(xs: Sequence[float]) -> float:
    s = sorted(xs)
    n = len(s)
    mid = n // 2
    return s[mid] if n % 2 else (s[mid - 1] + s[mid]) / 2


def _rms(xs: Sequence[float]) -> float:
    return math.sqrt(sum(x * x for x in xs) / len(xs))


def _quantile(xs: Sequence[float], p: float) -> float:
    """Nearest-rank quantile; good enough for the replicate counts used here."""
    s = sorted(xs)
    return s[min(len(s) - 1, max(0, int(round(p * len(s))) - 1))]


# ---------------------------------------------------------------- pipeline

def control_moments(control: Matrix) -> tuple[list[float], list[float]]:
    """Per-feature mean and SD of the control group, as the pipeline estimates them."""
    cols = list(zip(*control))
    mu = [_mean(c) for c in cols]
    sd = [_sd(c) or 1e-12 for c in cols]
    return mu, sd


def run_pipeline(data: Grouped, mu: list[float] | None = None,
                 sd: list[float] | None = None, separation: bool = False) -> dict:
    """Standardize, collapse replicates to profiles, report effect size per group.

    mu/sd override the control estimates; passing the true values instead of the
    estimated ones is how the cost of estimating them is isolated.
    Returns effect sizes (group 0 included), the profiles, and optionally the
    replicate spreads and every pairwise separation ratio.
    """
    est_mu, est_sd = control_moments(data[0])
    mu = est_mu if mu is None else mu
    sd = est_sd if sd is None else sd

    z_by_group, profiles = [], []
    for group in data:
        zs = [[(x - m) / s for x, m, s in zip(row, mu, sd)] for row in group]
        z_by_group.append(zs)
        profiles.append([_median(col) for col in zip(*zs)])

    out = {"effect": [_rms(p) for p in profiles], "profiles": profiles}

    if separation:
        spread = []
        for zs in z_by_group:
            pairs = [math.dist(zs[i], zs[j])
                     for i in range(len(zs)) for j in range(i + 1, len(zs))]
            spread.append(_mean(pairs) if pairs else 0.0)
        ratio = {}
        for a in range(len(data)):
            for b in range(a + 1, len(data)):
                denom = (spread[a] + spread[b]) / 2 or 1e-12
                ratio[(a, b)] = math.dist(profiles[a], profiles[b]) / denom
        out["spread"] = spread
        out["ratio"] = ratio
    return out


# ------------------------------------------------- sources of effect-free data

class SyntheticSource:
    """Generates group-effect-free data locally.

    Features are heterogeneous in level and scale, and correlated with one another
    through a small number of shared latent components. `factor_share` is the fraction
    of each feature's variance that is shared; 0 makes every feature independent.
    Feature correlation matters: it raises the noise floor, because correlated features
    deviate together instead of averaging out across the profile.
    """

    def __init__(self, n_features: int, n_factors: int, factor_share: float,
                 rng: random.Random):
        self.n = n_features
        self.share = factor_share
        self.n_factors = n_factors
        self.rng = rng
        self.offset = [rng.uniform(50.0, 5000.0) for _ in range(n_features)]
        self.scale = [o * rng.uniform(0.02, 0.25) for o in self.offset]
        self.loadings = []
        for _ in range(n_features):
            v = [rng.gauss(0.0, 1.0) for _ in range(n_factors)]
            norm = math.sqrt(sum(x * x for x in v)) or 1.0
            self.loadings.append([x / norm for x in v])

    @property
    def true_sd(self) -> list[float]:
        """The SD the pipeline is trying to estimate. Known exactly here."""
        return list(self.scale)

    def sample(self, sizes: Sequence[int]) -> Grouped:
        """One group per entry of `sizes`, with that many replicates."""
        shared_w = math.sqrt(self.share)
        indep_w = math.sqrt(1.0 - self.share)
        gauss = self.rng.gauss
        data: Grouped = []
        for size in sizes:
            group: Matrix = []
            for _ in range(size):
                factors = [gauss(0.0, 1.0) for _ in range(self.n_factors)]
                row = []
                for i in range(self.n):
                    shared = sum(l * f for l, f in zip(self.loadings[i], factors))
                    noise = shared_w * shared + indep_w * gauss(0.0, 1.0)
                    row.append(self.offset[i] + self.scale[i] * noise)
                group.append(row)
            data.append(group)
        return data


class ResidualSource:
    """Reuses the within-group noise of a table the caller supplies.

    Each sample's residual is its value minus the mean of its own group, which removes
    whatever effect the groups had and keeps the noise, including however the features
    co-vary in practice. Residuals are rescaled by sqrt(r/(r-1)), since subtracting a
    mean of r values removes 1/r of the variance. They are then dealt out at random to
    rebuilt groups, so the result has no group effect by construction.

    Residuals within one group sum to zero, which makes them mildly dependent; the
    optional sign flip per group loosens that without assuming a distribution.
    """

    def __init__(self, grouped: Grouped, rng: random.Random, sign_flip: bool = True):
        self.rng = rng
        self.sign_flip = sign_flip
        self.n = len(grouped[0][0])
        self.offset = [_mean(col) for col in zip(*grouped[0])]
        self.pool: Matrix = []
        for group in grouped:
            r = len(group)
            k = math.sqrt(r / (r - 1)) if r > 1 else 1.0
            means = [_mean(col) for col in zip(*group)]
            for row in group:
                self.pool.append([(x - m) * k for x, m in zip(row, means)])

    @property
    def true_sd(self) -> list[float]:
        """Pooled SD over all residuals: a far better estimate than any one group gives."""
        n_obs = len(self.pool)
        return [math.sqrt(sum(v[i] ** 2 for v in self.pool) / n_obs) or 1e-12
                for i in range(self.n)]

    def sample(self, sizes: Sequence[int]) -> Grouped:
        """One group per entry of `sizes`, filled from the shuffled residual pool."""
        need = sum(sizes)
        idx = list(range(len(self.pool)))
        self.rng.shuffle(idx)
        while len(idx) < need:                       # only if the pool is small
            extra = list(range(len(self.pool)))
            self.rng.shuffle(extra)
            idx += extra
        data: Grouped = []
        start = 0
        for size in sizes:
            flip = -1.0 if (self.sign_flip and self.rng.random() < 0.5) else 1.0
            group = []
            for j in idx[start:start + size]:
                res = self.pool[j]
                group.append([o + flip * v for o, v in zip(self.offset, res)])
            data.append(group)
            start += size
        return data


# ---------------------------------------------------------------- the controls

def negative_control(source, sizes: Sequence[int], reps: int,
                     levels: int, rng: random.Random) -> dict:
    """Run the pipeline on effect-free data `reps` times and collect what it reports."""
    singles, maxima, ratios, max_ratios = [], [], [], []
    monotone = 0
    series_available = levels > 1 and (len(sizes) - 1) >= levels

    for _ in range(reps):
        data = source.sample(sizes)
        out = run_pipeline(data, separation=True)
        treatments = out["effect"][1:]
        singles.extend(treatments)
        maxima.append(max(treatments))
        rs = list(out["ratio"].values())
        ratios.extend(rs)
        max_ratios.append(max(rs))
        if series_available:
            series = treatments[:levels]
            if all(series[i] < series[i + 1] for i in range(levels - 1)):
                monotone += 1

    return {
        "single": singles,
        "max_over_groups": maxima,
        "ratio": ratios,
        "max_ratio": max_ratios,
        "monotone_rate": (monotone / reps) if series_available else None,
        "monotone_by_chance": (1.0 / math.factorial(levels)) if series_available else None,
    }


def positive_control(source, sizes: Sequence[int], reps: int,
                     grid: Sequence[tuple[float, int]], threshold: float,
                     rng: random.Random) -> list[dict]:
    """Plant an effect of known size and see whether the pipeline recovers it.

    The shift is expressed in TRUE control SDs, which is what an effect size means
    outside the pipeline. The pipeline divides by its own estimate instead, so the
    effect it reports is systematically larger than the one planted; the gap between
    `expected` and `recovered` below is exactly that bias.
    """
    n_features = source.n
    true_sd = source.true_sd
    results = []

    for d, k in grid:
        if k > n_features:
            continue
        recovered, recall, cleared = [], [], 0
        for _ in range(reps):
            data = source.sample(sizes)
            hit = rng.sample(range(n_features), k)
            target = [list(row) for row in data[1]]
            for row in target:
                for i in hit:
                    row[i] += d * true_sd[i]
            out = run_pipeline([data[0], target] + data[2:])
            profile = out["profiles"][1]
            value = _rms(profile)
            recovered.append(value)
            if value > threshold:
                cleared += 1
            top = sorted(range(n_features), key=lambda i: -abs(profile[i]))[:k]
            recall.append(len(set(top) & set(hit)) / k)
        results.append({
            "d": d, "k": k,
            "expected": d * math.sqrt(k / n_features),
            "recovered": _median(recovered),
            "recall": _median(recall),
            "recall_by_chance": k / n_features,
            "power": cleared / reps,
        })
    return results


def estimation_cost(source, sizes: Sequence[int], reps: int) -> dict:
    """How much of the noise floor is the control SD estimate alone.

    Runs the same effect-free data four ways: centring and scaling by the control
    group's own estimates (what the pipeline does) versus by the true values.
    """
    true_sd = source.true_sd
    out: dict[str, list[float]] = {k: [] for k in
                                   ("est/est", "est/true", "true/est", "true/true")}
    for _ in range(reps):
        data = source.sample(sizes)
        est_mu, est_sd = control_moments(data[0])
        true_mu = list(source.offset)
        for label, mu, sd in (("est/est", est_mu, est_sd),
                              ("est/true", est_mu, true_sd),
                              ("true/est", true_mu, est_sd),
                              ("true/true", true_mu, true_sd)):
            out[label].append(max(run_pipeline(data, mu=mu, sd=sd)["effect"][1:]))
    return out


# ---------------------------------------------------------------- blind case

ROLE_NOTES = {
    "control": "the control group",
    "series_rising": "part of a series whose strength rises with level",
    "series_peaking": "part of a series whose strength peaks at the middle level",
    "shared_mechanism": "the same features as the rising series, at its own strength",
    "single_replicate": "a strong effect present in one replicate only",
    "inactive": "no effect at all",
}

MIN_CASE_GROUPS = 9          # control + 3 + 3 + 1 + 1, before any inactive groups


def _cosine(a: Sequence[float], b: Sequence[float]) -> float:
    na = math.sqrt(sum(x * x for x in a))
    nb = math.sqrt(sum(x * x for x in b))
    if na == 0 or nb == 0:
        return 0.0
    return sum(x * y for x, y in zip(a, b)) / (na * nb)


def build_case(n_groups: int, n_replicates: int, n_features: int, n_factors: int,
               factor_share: float, k: int, strength: float,
               rng: random.Random) -> tuple[Grouped, dict]:
    """Build a dataset whose structure is recorded in a key, not in the data.

    The structure is deliberately a mix of things that are easy to get wrong:
    a level series that really does rise, another that peaks in the middle, two
    groups that act through the same features at different strengths, a group whose
    large effect comes from one replicate, and groups with nothing at all.
    """
    if n_groups < MIN_CASE_GROUPS:
        raise SystemExit(f"a blind case needs at least {MIN_CASE_GROUPS} groups")
    if k > n_features:
        raise SystemExit("--case-features cannot exceed the number of features")

    source = SyntheticSource(n_features, n_factors, factor_share, rng)
    data = source.sample([n_replicates] * n_groups)
    true_sd = source.true_sd

    programs = {}
    for name in ("mechanism_1", "mechanism_2", "mechanism_3"):
        picked = rng.sample(range(n_features), k)
        programs[name] = [(i, rng.choice((-1.0, 1.0))) for i in picked]

    plan: list[tuple[int, str, float, str, str]] = []
    g = 1
    for mult in (1, 2, 4):
        plan.append((g, "mechanism_1", strength * mult, "uniform", "series_rising"))
        g += 1
    for mult in (1, 4, 2):
        plan.append((g, "mechanism_2", strength * mult, "uniform", "series_peaking"))
        g += 1
    plan.append((g, "mechanism_1", strength * 3, "uniform", "shared_mechanism"))
    g += 1
    plan.append((g, "mechanism_3", strength * 8, "single", "single_replicate"))
    g += 1

    groups_meta = [{"index": 0, "role": "control", "mechanism": None,
                    "strength": 0.0, "expected_effect": 0.0, "replicates_hit": 0}]
    for gi, prog, shift, mode, role in plan:
        rows = data[gi]
        hit_rows = rows if mode == "uniform" else [rows[rng.randrange(len(rows))]]
        for row in hit_rows:
            for i, sign in programs[prog]:
                row[i] += sign * shift * true_sd[i]
        # With the effect in only some replicates the median profile shrinks towards
        # the ones without it, so the size a profile can show is scaled accordingly.
        visible = shift * (1.0 if mode == "uniform" else 0.0)
        groups_meta.append({
            "index": gi, "role": role, "mechanism": prog, "strength": shift,
            "expected_effect": visible * math.sqrt(k / n_features),
            "replicates_hit": len(hit_rows),
        })
    for gi in range(g, n_groups):
        groups_meta.append({"index": gi, "role": "inactive", "mechanism": None,
                            "strength": 0.0, "expected_effect": 0.0,
                            "replicates_hit": 0})
    groups_meta.sort(key=lambda m: m["index"])

    key = {
        "note": "Answer key. Withhold it until the analysis is finished.",
        "shape": {"groups": n_groups, "replicates": n_replicates,
                  "features": n_features},
        "strength_unit": "true control SDs",
        "base_strength": strength,
        "features_per_mechanism": k,
        "groups": groups_meta,
        "mechanisms": {name: {"features": [i for i, _ in feats],
                              "signs": [s for _, s in feats]}
                       for name, feats in programs.items()},
        "role_notes": ROLE_NOTES,
    }
    return data, key


def write_case(directory: str, data: Grouped, key: dict) -> tuple[str, str]:
    os.makedirs(directory, exist_ok=True)
    n_features = len(data[0][0])
    features = [f"feature_{i + 1:03d}" for i in range(n_features)]
    table_path = os.path.join(directory, "table.csv")
    with open(table_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["sample", "group"] + features)
        for gi, group in enumerate(data):
            name = "control" if gi == 0 else f"group_{gi:02d}"
            for ri, row in enumerate(group):
                writer.writerow([f"{name}_r{ri + 1}", name] +
                                [repr(x) for x in row])
    key_path = os.path.join(directory, "key.json")
    with open(key_path, "w", encoding="utf-8") as fh:
        json.dump(key, fh, indent=2)
    return table_path, key_path


def read_case(directory: str) -> tuple[Grouped, dict, list[str]]:
    key_path = os.path.join(directory, "key.json")
    if not os.path.exists(key_path):
        raise SystemExit(f"no key at {key_path}; scoring needs it. If it was moved "
                         f"away for a blind analysis, put it back to score.")
    with open(key_path, encoding="utf-8") as fh:
        key = json.load(fh)
    features, grouped, names = read_table(
        os.path.join(directory, "table.csv"), "group", "control", "sample")
    return grouped, key, names


def score_case(data: Grouped, key: dict, reps: int, rng: random.Random) -> list[str]:
    """Run the pipeline on a blind case and mark its answers against the key.

    The threshold is derived from the case's own residuals, exactly as it would be
    for real measurements, so no part of the key feeds into the analysis.
    """
    L: list[str] = []
    p = L.append
    sizes = [len(g) for g in data]
    n_groups, n_replicates = len(data), len(data[0])
    n_features = len(data[0][0])
    meta = {m["index"]: m for m in key["groups"]}
    k = key["features_per_mechanism"]

    out = run_pipeline(data, separation=True)
    effect, profiles, spread = out["effect"], out["profiles"], out["spread"]

    source = ResidualSource(data, rng)
    neg = negative_control(source, sizes, reps, 0, rng)
    threshold = _quantile(neg["max_over_groups"], 0.95)

    p("BLIND CASE SCORED AGAINST ITS KEY")
    p(f"shape: {n_groups} groups x {'/'.join(str(s) for s in sorted(set(sizes)))} "
      f"replicates x {n_features} features")
    p(f"threshold from the case's own residuals ({reps} draws): {threshold:.2f}")
    p("")

    p("1. WHICH GROUPS ARE ACTIVE")
    p("  'planted' is the effect a median profile can show. A group whose shift sits")
    p("  in one replicate has none: the median is built to discard it, so the right")
    p("  answer there is to stay quiet, not to report it.")
    p(f"  {'group':10s}{'reported':>10s}{'planted':>9s}  {'call':19s}{'truth':18s}")
    hits = misses = false_alarms = quiet = ignored = 0
    for gi in range(1, n_groups):
        m = meta[gi]
        visible = m["expected_effect"] > 0
        planted_anything = m["strength"] > 0
        called = effect[gi] > threshold
        if visible and called:
            mark = "found"
            hits += 1
        elif visible:
            mark = "MISSED"
            misses += 1
        elif called:
            mark = "FALSE ALARM"
            false_alarms += 1
        elif planted_anything:
            mark = "correctly ignored"
            ignored += 1
        else:
            mark = "correctly quiet"
            quiet += 1
        p(f"  {f'group_{gi:02d}':10s}{effect[gi]:10.2f}{m['expected_effect']:9.2f}  "
          f"{mark:19s}{m['role']:18s}")
    p(f"  found {hits}, missed {misses}, false alarms {false_alarms}, "
      f"correctly quiet {quiet}, correctly ignored {ignored}")
    if false_alarms:
        p("  A false alarm is the serious failure: the threshold is too loose here.")
    if misses:
        p("  A miss at a planted size below the threshold is the detection limit")
        p("  showing itself, not a fault; check section 6 for the sizes involved.")
    p("")

    p("2. WHICH FEATURES DRIVE EACH ACTIVE GROUP")
    p(f"  {'group':10s}{'found':>8s}{'by chance':>11s}  mechanism")
    for gi in range(1, n_groups):
        m = meta[gi]
        if not m["mechanism"] or m["strength"] <= 0:
            continue
        planted = set(key["mechanisms"][m["mechanism"]]["features"])
        profile = profiles[gi]
        top = sorted(range(n_features), key=lambda i: -abs(profile[i]))[:k]
        recall = len(set(top) & planted) / k
        p(f"  {f'group_{gi:02d}':10s}{100 * recall:7.0f}%{100 * k / n_features:10.0f}%"
          f"  {m['mechanism']}")
    p(f"  'found' is the share of the mechanism's {k} features among the top {k} by |z|.")
    p("")

    p("3. DO GROUPS SHARING A MECHANISM LOOK ALIKE")
    same, different = [], []
    for a in range(1, n_groups):
        for b in range(a + 1, n_groups):
            ma, mb = meta[a]["mechanism"], meta[b]["mechanism"]
            if not ma or not mb or meta[a]["strength"] <= 0 or meta[b]["strength"] <= 0:
                continue
            c = _cosine(profiles[a], profiles[b])
            (same if ma == mb else different).append(((a, b), c))
    if same and different:
        p(f"  same mechanism:      {len(same):2d} pairs, cosine "
          f"{min(c for _, c in same):+.2f} to {max(c for _, c in same):+.2f}, "
          f"median {_median([c for _, c in same]):+.2f}")
        p(f"  different mechanism: {len(different):2d} pairs, cosine "
          f"{min(c for _, c in different):+.2f} to "
          f"{max(c for _, c in different):+.2f}, "
          f"median {_median([c for _, c in different]):+.2f}")
        worst_same = min(c for _, c in same)
        best_other = max(c for _, c in different)
        if worst_same > best_other:
            p("  VERDICT: every same-mechanism pair is more alike than every other")
            p("  pair, so similarity separates mechanisms cleanly on this case.")
        else:
            overlap = [f"group_{a:02d}/group_{b:02d}" for (a, b), c in different
                       if c >= worst_same]
            p(f"  VERDICT: the ranges overlap. Pairs with different mechanisms that")
            p(f"  look at least as alike as the weakest matching pair: "
              f"{', '.join(overlap)}.")
            p("  Similarity alone would not separate mechanisms here.")
    p("")

    p("4. DOES THE REPORTED SERIES MATCH THE PLANTED ONE")
    by_role: dict[str, list[int]] = {}
    for gi in range(1, n_groups):
        by_role.setdefault(meta[gi]["role"], []).append(gi)
    for role in ("series_rising", "series_peaking"):
        members = sorted(by_role.get(role, []))
        if len(members) < 2:
            continue
        reported = [effect[gi] for gi in members]
        planted = [meta[gi]["strength"] for gi in members]
        order_ok = ([sorted(reported).index(v) for v in reported] ==
                    [sorted(planted).index(v) for v in planted])
        shape = " < ".join(f"{v:.2f}" for v in reported)
        p(f"  {role:16s} planted {' < '.join(f'{v:.1f}' for v in planted)} SDs")
        p(f"  {'':16s} reported {shape}")
        p(f"  {'':16s} order of levels recovered: {'yes' if order_ok else 'NO'}")
        peak_reported = members[reported.index(max(reported))]
        peak_planted = members[planted.index(max(planted))]
        p(f"  {'':16s} strongest level: reported group_{peak_reported:02d}, "
          f"planted group_{peak_planted:02d}"
          f"{'' if peak_reported == peak_planted else '  <-- wrong'}")
    p("  A series that peaks in the middle is the useful case: a method that assumes")
    p("  effects rise with level will force it into the wrong shape.")
    p("")

    p("5. IS THE ONE-REPLICATE GROUP RECOGNISED AS UNSTABLE")
    unstable = by_role.get("single_replicate", [])
    if unstable:
        gi = unstable[0]
        others = [spread[j] for j in range(1, n_groups)
                  if j != gi and meta[j]["strength"] > 0]
        p(f"  group_{gi:02d}: effect {effect[gi]:.2f}, replicate spread "
          f"{spread[gi]:.1f}")
        if others:
            p(f"  other active groups: spread {min(others):.1f} to {max(others):.1f}")
            flagged = spread[gi] > max(others)
            p(f"  VERDICT: its replicates disagree more than any other active group's: "
              f"{'yes' if flagged else 'NO'}")
            if not flagged:
                p("  Spread alone does not expose it here; a per-replicate look would.")
        p("  Its effect sits in one replicate of "
          f"{n_replicates}, so a median profile mostly discards it. If the pipeline")
        p("  reports a large effect for it anyway, that effect is an artefact of one")
        p("  replicate and must not be read as a property of the group.")
    p("")

    p("6. HOW REPORTED SIZE COMPARES WITH PLANTED SIZE")
    pairs = [(meta[gi]["expected_effect"], effect[gi]) for gi in range(1, n_groups)
             if meta[gi]["expected_effect"] > 0]
    if pairs:
        ratios = [r / e for e, r in pairs]
        p(f"  reported / planted over {len(pairs)} groups with a visible effect: "
          f"{min(ratios):.2f} to {max(ratios):.2f}, median {_median(ratios):.2f}")
        p("  Above 1 is the expected bias from estimating the control SD on a few")
        p("  replicates; it is not a sign that the case was built wrongly.")
    return L


# ---------------------------------------------------------------- input table

def read_table(path: str, group_column: str, control_group: str,
               id_column: str | None) -> tuple[list[str], Grouped, list[str]]:
    """Read a wide CSV into groups. Control group first; other groups keep file order."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit("the table is empty")
    if group_column not in rows[0]:
        raise SystemExit(f"no column named {group_column!r}; found: "
                         f"{', '.join(list(rows[0])[:12])}")

    skip = {group_column} | ({id_column} if id_column else set())
    features = [c for c in rows[0] if c not in skip]
    numeric = []
    for c in features:
        try:
            [float(r[c]) for r in rows]
        except (TypeError, ValueError):
            continue
        numeric.append(c)
    if not numeric:
        raise SystemExit("no numeric feature columns found")

    order, by_group = [], {}
    for r in rows:
        g = r[group_column]
        if g not in by_group:
            by_group[g] = []
            order.append(g)
        by_group[g].append([float(r[c]) for c in numeric])

    if control_group not in by_group:
        raise SystemExit(f"no group named {control_group!r}; found: "
                         f"{', '.join(order)}")
    order.remove(control_group)
    names = [control_group] + order
    if len(by_group[control_group]) < 2:
        raise SystemExit("the control group needs at least 2 replicates to give an SD")
    thin = [g for g in names if len(by_group[g]) < 2]
    if thin:
        print(f"note: no replicate spread for {', '.join(thin)}; their separation "
              f"ratios are not meaningful.", file=sys.stderr)
    # Unequal group sizes are allowed: a design often has more control replicates
    # than treatment ones, and the null model mirrors whatever sizes it is given.
    return numeric, [by_group[g] for g in names], names


# ---------------------------------------------------------------- reporting

def report(args, source_label: str, sizes: Sequence[int],
           n_features: int, neg: dict, pos: list[dict], cost: dict | None,
           observed: list[tuple[str, float]]) -> list[str]:
    L: list[str] = []
    p = L.append
    n_groups = len(sizes)
    thr95 = _quantile(neg["max_over_groups"], 0.95)
    thr99 = _quantile(neg["max_over_groups"], 0.99)

    p("PIPELINE VALIDATION AGAINST RANDOM DATA")
    p(f"source: {source_label}")
    if len(set(sizes)) == 1:
        replicates = f"{sizes[0]} replicates"
    else:
        replicates = (f"{sizes[0]} control replicates and "
                      f"{min(sizes[1:])}-{max(sizes[1:])} per treatment")
    p(f"shape: {n_groups} groups ({n_groups - 1} treatment + 1 control) "
      f"x {replicates} x {n_features} features")
    df = sizes[0] - 1
    p(f"the control SD rests on {sizes[0]} replicates, {df} degrees of freedom: "
      f"E[true var / estimated var] = "
      f"{'infinite' if df <= 2 else f'{df / (df - 2):.2f}'}")
    p(f"draws: {args.reps} effect-free datasets, seed {args.seed}")
    p("")

    p("NEGATIVE CONTROL  effect size reported where no effect exists")
    p(f"  {'':24s}{'median':>9s}{'p95':>9s}{'p99':>9s}{'max':>9s}")
    for label, key in (("one group", "single"),
                       (f"largest of {n_groups - 1}", "max_over_groups")):
        v = neg[key]
        p(f"  {label:24s}{_median(v):9.2f}{_quantile(v, .95):9.2f}"
          f"{_quantile(v, .99):9.2f}{max(v):9.2f}")
    p(f"  noise floor: a group with no effect still scores about "
      f"{_median(neg['single']):.2f}")
    p(f"  THRESHOLD for the largest of {n_groups - 1} groups: "
      f"{thr95:.2f} at p<0.05, {thr99:.2f} at p<0.01")
    p("")

    p("  separation ratio between two groups, by chance alone")
    share = sum(1 for r in neg["ratio"] if r > 1) / len(neg["ratio"])
    p(f"    P(ratio > 1) for one pair      {share:.4f}")
    p(f"    one pair, p95 / p99            {_quantile(neg['ratio'], .95):.2f} / "
      f"{_quantile(neg['ratio'], .99):.2f}")
    p(f"    largest of all pairs, p95/p99  {_quantile(neg['max_ratio'], .95):.2f} / "
      f"{_quantile(neg['max_ratio'], .99):.2f}")
    p(f"    expected false 'separated' pairs per dataset: "
      f"{share * len(neg['ratio']) / args.reps:.2f}")
    p("")

    if neg["monotone_rate"] is not None:
        p(f"  a series of {args.levels} groups rises monotonically by chance in "
          f"{100 * neg['monotone_rate']:.1f}% of datasets")
        p(f"    (exchangeable values predict {100 * neg['monotone_by_chance']:.1f}%)")
        p("")

    if cost:
        p("  where the noise floor comes from (largest of groups, p95)")
        p(f"    {'centre / scale by':24s}{'median':>9s}{'p95':>9s}")
        for label in ("est/est", "est/true", "true/est", "true/true"):
            v = cost[label]
            p(f"    {label:24s}{_median(v):9.2f}{_quantile(v, .95):9.2f}")
        p("    est/est is the pipeline as it stands; true/true is the same pipeline")
        p("    with the control moments known exactly. The gap is the price of")
        p("    estimating them from a few replicates.")
        p("")

    p("POSITIVE CONTROL  a planted effect of known size, in true control SDs")
    p(f"  {'shift':>7s}{'features':>10s}{'expected':>10s}{'reported':>10s}"
      f"{'features found':>16s}{'power':>8s}")
    for r in pos:
        p(f"  {r['d']:7.1f}{r['k']:10d}{r['expected']:10.2f}{r['recovered']:10.2f}"
          f"{100 * r['recall']:13.0f}% {100 * r['power']:7.0f}%")
    p(f"  'expected' is d*sqrt(k/{n_features}), the effect size planted.")
    p("  'reported' is what the pipeline says. It is the larger of the two because")
    p("  the control SD is estimated from few replicates, so a reported effect size")
    p("  overstates the real one; do not read it as that many true SDs.")
    p(f"  'power' is the share of draws clearing the p<0.05 threshold ({thr95:.2f}).")
    p(f"  'features found' is the share of planted features among the top {'k'} by |z|;")
    p("  compare it against k/n, the share that random picking would give.")
    p("")

    if observed:
        p("OBSERVED VALUES AGAINST THE THRESHOLD")
        maxima = sorted(neg["max_over_groups"])
        for name, value in sorted(observed, key=lambda t: -t[1]):
            above = sum(1 for m in maxima if m >= value)
            pv = above / len(maxima)
            verdict = ("above p<0.01" if value > thr99 else
                       "above p<0.05" if value > thr95 else
                       "NOT above the threshold")
            p(f"  {name:28s}{value:8.2f}  p {pv:7.4f}  {verdict}")
        p("  p is the share of effect-free datasets whose largest group scored at")
        p("  least this high, so it already accounts for reading off the maximum.")
        p("")

    p("WHAT THIS DOES NOT COVER")
    p("  - Replicate-to-replicate noise only. A group whose replicates disagree far")
    p("    more than the model's do is outside it, and its true p is worse than shown.")
    p("  - The planted effect is uniform across a group's replicates.")
    p("  - Nothing here tests whether groups were laid out or processed in an order")
    p("    that could itself produce a difference; that needs its own test.")
    return L


# ---------------------------------------------------------------- entry point

def parse_grid(values: Sequence[str]) -> list[tuple[float, int]]:
    grid = []
    for item in values:
        try:
            d, k = item.split(":")
            grid.append((float(d), int(k)))
        except ValueError:
            raise SystemExit(f"--plant wants SHIFT:FEATURES, got {item!r}")
    return grid


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Validate a replicate-profile effect-size pipeline against "
                    "random data. Runs standalone with no input.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--groups", type=int, default=10,
                    help="groups including the control (default 10)")
    ap.add_argument("--replicates", type=int, default=4,
                    help="replicates per group (default 4)")
    ap.add_argument("--features", type=int, default=60,
                    help="features, synthetic source only (default 60)")
    ap.add_argument("--factors", type=int, default=6,
                    help="shared latent components, synthetic source (default 6)")
    ap.add_argument("--factor-share", type=float, default=0.5,
                    help="fraction of each feature's variance that is shared, 0..1 "
                         "(default 0.5; 0 makes features independent)")
    ap.add_argument("--reps", type=int, default=2000,
                    help="effect-free datasets to draw (default 2000)")
    ap.add_argument("--positive-reps", type=int, default=400,
                    help="draws per planted effect (default 400)")
    ap.add_argument("--levels", type=int, default=3,
                    help="length of an ordered series to test for monotonicity "
                         "(default 3; 1 disables)")
    ap.add_argument("--plant", action="append", default=None, metavar="SHIFT:FEATURES",
                    help="planted effect, repeatable, e.g. --plant 5:20")
    ap.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    ap.add_argument("--no-estimation-cost", action="store_true",
                    help="skip the breakdown of where the noise floor comes from")
    ap.add_argument("--input", help="CSV to take the noise structure from")
    ap.add_argument("--group-column", default="group",
                    help="column naming each sample's group (default 'group')")
    ap.add_argument("--control-group", default="control",
                    help="value marking the control group (default 'control')")
    ap.add_argument("--id-column", default=None,
                    help="a non-feature identifier column to ignore")
    ap.add_argument("--observed", action="append", default=None, metavar="NAME:VALUE",
                    help="an effect size to place against the threshold, repeatable")
    ap.add_argument("--make-case", metavar="DIR",
                    help="write a blind case: table.csv plus a separate key.json")
    ap.add_argument("--score", metavar="DIR",
                    help="score a blind case in DIR against its key")
    ap.add_argument("--case-features", type=int, default=20,
                    help="features per mechanism in a blind case (default 20)")
    ap.add_argument("--case-strength", type=float, default=2.5,
                    help="base shift of a blind case in true control SDs; levels are "
                         "1x, 2x and 4x of it (default 2.5)")
    ap.add_argument("--out", help="write the report to this file as well")
    args = ap.parse_args(argv)

    if not 0.0 <= args.factor_share <= 1.0:
        raise SystemExit("--factor-share must be between 0 and 1")
    if args.groups < 2 or args.replicates < 2:
        raise SystemExit("need at least 2 groups and 2 replicates")
    if args.replicates < 4:
        print("note: with fewer than 4 replicates the control SD is barely estimable; "
              "the noise floor will be very high.", file=sys.stderr)

    rng = random.Random(args.seed)

    if args.make_case and args.score:
        raise SystemExit("--make-case and --score are separate steps; run one at a time")

    if args.make_case:
        data, key = build_case(args.groups, args.replicates, args.features,
                               args.factors, args.factor_share, args.case_features,
                               args.case_strength, rng)
        table_path, key_path = write_case(args.make_case, data, key)
        print(f"data: {table_path}")
        print(f"key:  {key_path}")
        print("Move the key out of reach before analysing, then score with --score.")
        return 0

    if args.score:
        data, key, _ = read_case(args.score)
        text = "\n".join(score_case(data, key, args.reps, rng))
        print(text)
        if args.out:
            with open(args.out, "w", encoding="utf-8") as fh:
                fh.write(text + "\n")
        return 0

    grid = parse_grid(args.plant) if args.plant else [
        (1, 20), (2, 20), (3, 20), (5, 5), (5, 20), (10, 5)]

    if args.input:
        features, grouped, names = read_table(
            args.input, args.group_column, args.control_group, args.id_column)
        source = ResidualSource(grouped, rng)
        sizes = [len(g) for g in grouped]
        n_features = len(features)
        label = (f"within-group residuals of a supplied table "
                 f"({len(sizes)} groups, control {args.control_group!r})")
        observed = [(names[i], v) for i, v in
                    enumerate(run_pipeline(grouped)["effect"]) if i > 0]
    else:
        source = SyntheticSource(args.features, args.factors, args.factor_share, rng)
        sizes = [args.replicates] * args.groups
        n_features = args.features
        label = (f"generated locally: {args.factors} shared components, "
                 f"{args.factor_share:.2f} of each feature's variance shared")
        observed = []

    if args.observed:
        for item in args.observed:
            name, _, value = item.rpartition(":")
            try:
                observed.append((name or "observed", float(value)))
            except ValueError:
                raise SystemExit(f"--observed wants NAME:VALUE, got {item!r}")

    neg = negative_control(source, sizes, args.reps, args.levels, rng)
    thr95 = _quantile(neg["max_over_groups"], 0.95)
    pos = positive_control(source, sizes, args.positive_reps, grid, thr95, rng)
    cost = (None if args.no_estimation_cost
            else estimation_cost(source, sizes, min(args.reps, 1000)))

    lines = report(args, label, sizes, n_features, neg, pos, cost, observed)
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
