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

RUNNING IT
  Standalone, no input and no services:
      python scripts/profile_validation.py
  It then generates its own matrix locally with the standard library's random module.
  Nothing is fetched and nothing is sent anywhere.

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
import math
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

    def sample(self, n_groups: int, n_replicates: int) -> Grouped:
        shared_w = math.sqrt(self.share)
        indep_w = math.sqrt(1.0 - self.share)
        gauss = self.rng.gauss
        data: Grouped = []
        for _ in range(n_groups):
            group: Matrix = []
            for _ in range(n_replicates):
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

    def sample(self, n_groups: int, n_replicates: int) -> Grouped:
        need = n_groups * n_replicates
        idx = list(range(len(self.pool)))
        self.rng.shuffle(idx)
        while len(idx) < need:                       # only if the pool is small
            extra = list(range(len(self.pool)))
            self.rng.shuffle(extra)
            idx += extra
        data: Grouped = []
        for g in range(n_groups):
            flip = -1.0 if (self.sign_flip and self.rng.random() < 0.5) else 1.0
            group = []
            for j in idx[g * n_replicates:(g + 1) * n_replicates]:
                res = self.pool[j]
                group.append([o + flip * v for o, v in zip(self.offset, res)])
            data.append(group)
        return data


# ---------------------------------------------------------------- the controls

def negative_control(source, n_groups: int, n_replicates: int, reps: int,
                     levels: int, rng: random.Random) -> dict:
    """Run the pipeline on effect-free data `reps` times and collect what it reports."""
    singles, maxima, ratios, max_ratios = [], [], [], []
    monotone = 0
    series_available = levels > 1 and (n_groups - 1) >= levels

    for _ in range(reps):
        data = source.sample(n_groups, n_replicates)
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


def positive_control(source, n_groups: int, n_replicates: int, reps: int,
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
            data = source.sample(n_groups, n_replicates)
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


def estimation_cost(source, n_groups: int, n_replicates: int, reps: int) -> dict:
    """How much of the noise floor is the control SD estimate alone.

    Runs the same effect-free data four ways: centring and scaling by the control
    group's own estimates (what the pipeline does) versus by the true values.
    """
    true_sd = source.true_sd
    out: dict[str, list[float]] = {k: [] for k in
                                   ("est/est", "est/true", "true/est", "true/true")}
    for _ in range(reps):
        data = source.sample(n_groups, n_replicates)
        est_mu, est_sd = control_moments(data[0])
        true_mu = list(source.offset)
        for label, mu, sd in (("est/est", est_mu, est_sd),
                              ("est/true", est_mu, true_sd),
                              ("true/est", true_mu, est_sd),
                              ("true/true", true_mu, true_sd)):
            out[label].append(max(run_pipeline(data, mu=mu, sd=sd)["effect"][1:]))
    return out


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
    sizes = {len(by_group[g]) for g in names}
    if len(sizes) > 1:
        raise SystemExit(f"groups have unequal replicate counts: {sorted(sizes)}")
    return numeric, [by_group[g] for g in names], names


# ---------------------------------------------------------------- reporting

def report(args, source_label: str, n_groups: int, n_replicates: int,
           n_features: int, neg: dict, pos: list[dict], cost: dict | None,
           observed: list[tuple[str, float]]) -> list[str]:
    L: list[str] = []
    p = L.append
    thr95 = _quantile(neg["max_over_groups"], 0.95)
    thr99 = _quantile(neg["max_over_groups"], 0.99)

    p("PIPELINE VALIDATION AGAINST RANDOM DATA")
    p(f"source: {source_label}")
    p(f"shape: {n_groups} groups ({n_groups - 1} treatment + 1 control) "
      f"x {n_replicates} replicates x {n_features} features")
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
    ap.add_argument("--groups", type=int, default=8,
                    help="groups including the control (default 8)")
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
    grid = parse_grid(args.plant) if args.plant else [
        (1, 20), (2, 20), (3, 20), (5, 5), (5, 20), (10, 5)]

    if args.input:
        features, grouped, names = read_table(
            args.input, args.group_column, args.control_group, args.id_column)
        source = ResidualSource(grouped, rng)
        n_groups, n_replicates = len(grouped), len(grouped[0])
        n_features = len(features)
        label = (f"within-group residuals of a supplied table "
                 f"({n_groups} groups, control {args.control_group!r})")
        observed = [(names[i], v) for i, v in
                    enumerate(run_pipeline(grouped)["effect"]) if i > 0]
    else:
        source = SyntheticSource(args.features, args.factors, args.factor_share, rng)
        n_groups, n_replicates = args.groups, args.replicates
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

    neg = negative_control(source, n_groups, n_replicates, args.reps,
                           args.levels, rng)
    thr95 = _quantile(neg["max_over_groups"], 0.95)
    pos = positive_control(source, n_groups, n_replicates, args.positive_reps,
                           grid, thr95, rng)
    cost = (None if args.no_estimation_cost
            else estimation_cost(source, n_groups, n_replicates,
                                 min(args.reps, 1000)))

    lines = report(args, label, n_groups, n_replicates, n_features,
                   neg, pos, cost, observed)
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            fh.write(text + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
