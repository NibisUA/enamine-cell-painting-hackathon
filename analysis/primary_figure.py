"""Головний малюнок: 13 умов x 108 ознак, RMS по лунках і кількість клітин.

Перенесено з `exploration/task5/fig1_primary.py`, де малюнок збирався як SVG і
переганявся в PNG через headless Chrome. Тут те саме подання намальовано
matplotlib, щоб воно збиралося разом з рештою пайплайна і працювало в Colab.

Читає лише закомічені результати (`results/warmup/`, `results/main/`); сирих
даних не торкається. Полотно - ті самі 1920x1080 умовних одиниць, що в
оригіналі, тому координати перенесено один в один.

Групування ознак за типом міри - угода за назвами колонок, а не онтологія
CellProfiler; воно впливає лише на порядок стовпців і підпис смуги.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Polygon, Rectangle

from analysis.warmup import save_csv

COMPOUNDS = ["Piperine", "Cmpd 1", "Cmpd 2", "Cmpd 3"]
DOSES = ["EC20", "EC50", "EC90"]
COUNT_FEATURE = "Nuclei Nuclei Count wv1"

# Палітра Okabe-Ito. Перевірку на дальтонізм див. exploration/task5/cvd_check.py:
# найгірша пара тут 14.1 dE (дейтеранопія) проти 8.8 dE у попередньої палітри.
PALETTE = {"DMSO": "#6B6B6B", "Piperine": "#009E73", "Cmpd 1": "#0072B2",
           "Cmpd 2": "#E69F00", "Cmpd 3": "#CC79A7"}

CLIP = 40.0
DIVERGING = [(-1.0, "#1F4E8C"), (-0.5, "#7FB1D9"), (0.0, "#F7F7F7"),
             (0.5, "#F4A582"), (1.0, "#A50F15")]
FAMILY_COLOR = {"Кількість": "#FFFFFF", "Розмір/форма": "#355C7D",
                "Положення/кут": "#9AA5B1", "Інтенсивність": "#F2C14E",
                "Текстура": "#B07BAC"}
FAMILY_ORDER = ["Кількість", "Розмір/форма", "Положення/кут", "Інтенсивність", "Текстура"]
OBJECT_ORDER = {"Nuclei": 0, "Cells": 1, "Organelles": 2}
OBJECT_LABEL = {"Nuclei": "Nuclei (ядра)", "Cells": "Cells (клітина)", "Organelles": "Organelles"}

_SIZE = ["Area", "Form Factor", "Elongation", "Compactness", "Chord Ratio", "Gyration Radius",
         "Diameter", "Nuc/Cell Area", "Org per Cell", "Total Area", "Spacing", "Displacement"]
_POSITION = ["cg X", "cg Y", "Major Axis Angle"]
_TEXTURE = ["Skewness", "Kurtosis", "Energy", "Entropy", "Grey Level", "Run Length", "Run Emphasis"]

CANVAS_W, CANVAS_H = 1920.0, 1080.0
UNIT_PT = 0.72  # одна одиниця полотна в пунктах: 19.2 дюйма / 1920 одиниць


def parse_feature(feature: str) -> dict[str, object]:
    """Об'єкт, канал, назва міри та тип міри з назви колонки."""
    obj = feature.split()[0]
    if obj not in OBJECT_ORDER:
        raise ValueError(f"невідомий об'єкт у назві ознаки: {feature}")
    channel = feature.rsplit(" ", 1)[1]
    if not (len(channel) == 3 and channel.startswith("wv") and channel[2].isdigit()):
        raise ValueError(f"немає каналу wvN у назві ознаки: {feature}")
    measure = feature[len(obj) + 1: -len(channel) - 1]
    if measure == "Nuclei Count":
        family = "Кількість"
    elif any(t in measure for t in _TEXTURE):
        family = "Текстура"
    elif measure in _POSITION:
        family = "Положення/кут"
    elif measure in _SIZE:
        family = "Розмір/форма"
    else:
        family = "Інтенсивність"
    return {"feature": feature, "object": obj, "channel": channel,
            "measure": measure, "family": family, "bckg": "Bckg" in feature}


def order_features(features: list[str]) -> list[dict[str, object]]:
    """Кількість клітин, далі об'єкт -> канал -> тип міри -> вхідний порядок."""
    info = [parse_feature(f) for f in features]
    pos = {f: i for i, f in enumerate(features)}
    info.sort(key=lambda r: (r["family"] != "Кількість", OBJECT_ORDER[r["object"]], r["channel"],
                             FAMILY_ORDER.index(r["family"]), pos[r["feature"]]))
    return info


def signed_log(z: float, clip: float = CLIP) -> float:
    """Симетрична логарифмічна шкала, обрізана при |z| > clip, у межі [-1, 1]."""
    return math.copysign(math.log10(1 + min(abs(z), clip)) / math.log10(1 + clip), z)


def ramp(t: float, stops=DIVERGING) -> tuple[float, float, float]:
    """Лінійна інтерполяція кольору в sRGB між опорними точками."""
    def rgb(h):
        return tuple(int(h[i:i + 2], 16) / 255 for i in (1, 3, 5))
    if t <= stops[0][0]:
        return rgb(stops[0][1])
    for (p0, c0), (p1, c1) in zip(stops, stops[1:]):
        if t <= p1:
            a, b = rgb(c0), rgb(c1)
            u = (t - p0) / (p1 - p0)
            return tuple(x + (y - x) * u for x, y in zip(a, b))
    return rgb(stops[-1][1])


def load(results: Path) -> dict[str, object]:
    """Профілі, z по лунках і кількість клітин із закомічених результатів."""
    profiles = pd.read_csv(results / "warmup" / "profiles.csv")
    features = [c for c in profiles.columns if c != "condition"]
    prof = profiles.set_index("condition")[features]

    wells = pd.read_csv(results / "warmup" / "normalized_wells.csv")
    diag = pd.read_csv(results / "main" / "well_diagnostics.csv")[["well", "cell_count"]]
    wells = wells.merge(diag, on="well", validate="one_to_one")

    z = wells.set_index("well")[features]
    by_condition: dict[str, list[str]] = {}
    for row in wells.itertuples():
        by_condition.setdefault(f"{row.compound} | {row.dose}", []).append(row.well)
    if any(len(v) != 4 for v in by_condition.values()):
        raise ValueError("очікувалося рівно 4 повтори на умову")

    counts = wells.set_index("well")["cell_count"].astype(float)
    control = by_condition["DMSO | vehicle"]
    return {"features": features, "prof": prof, "z": z, "wells": by_condition,
            "counts": counts, "control_cells": float(counts[control].mean())}


def condition_stats(data: dict[str, object], draws: int = 10000, seed: int = 20261219) -> pd.DataFrame:
    """RMS профілю, RMS кожної лунки, bootstrap-інтервал по лунках і % клітин."""
    features = data["features"]
    keep_nb = [i for i, f in enumerate(features) if "Bckg" not in f]
    rng = np.random.default_rng(seed)
    rows = []
    for cond, ws in data["wells"].items():
        block = data["z"].loc[ws].to_numpy(dtype=float)
        profile = data["prof"].loc[cond].to_numpy(dtype=float)
        picks = rng.integers(0, len(ws), size=(draws, len(ws)))
        boots = np.sqrt((np.median(block[picks], axis=1) ** 2).mean(axis=1))
        lo, hi = np.quantile(boots, [0.05, 0.95])
        rows.append({
            "condition": cond,
            "compound": cond.split(" | ")[0],
            "dose": cond.split(" | ")[1],
            "rms_profile": float(np.sqrt((profile ** 2).mean())),
            "rms_profile_no_bckg": float(np.sqrt((profile[keep_nb] ** 2).mean())),
            "boot90_lo": float(lo), "boot90_hi": float(hi),
            "well_rms": [float(np.sqrt((row ** 2).mean())) for row in block],
            "cells_pct": [100 * float(data["counts"][w]) / data["control_cells"] for w in ws],
            "wells": list(ws),
        })
    return pd.DataFrame(rows)


class Canvas:
    """Полотно 1920x1080 умовних одиниць: координати як в оригінальному SVG."""

    def __init__(self, fig):
        self.ax = fig.add_axes([0, 0, 1, 1])
        self.ax.set_xlim(0, CANVAS_W)
        self.ax.set_ylim(CANVAS_H, 0)
        self.ax.axis("off")
        self.ax.set_facecolor("white")

    def text(self, x, y, s, size, *, ha="left", weight="normal", color="#333333",
             style="normal", rotation=0):
        self.ax.text(x, y, s, fontsize=size * UNIT_PT, ha=ha, va="baseline", color=color,
                     fontweight=weight, fontstyle=style, rotation=rotation,
                     rotation_mode="anchor")

    def rect(self, x, y, w, h, *, fill=None, edge=None, lw=1.0):
        self.ax.add_patch(Rectangle((x, y), w, h, facecolor=fill or "none",
                                    edgecolor=edge or "none", linewidth=lw * UNIT_PT))

    def line(self, x1, y1, x2, y2, color, width, *, alpha=1.0, dash=None, cap="butt"):
        self.ax.add_line(Line2D([x1, x2], [y1, y2], color=color, linewidth=width * UNIT_PT,
                                alpha=alpha, linestyle=dash or "-", solid_capstyle=cap))

    def circle(self, x, y, r, *, fill, edge=None, lw=1.0):
        self.ax.add_patch(Circle((x, y), r, facecolor=fill, edgecolor=edge or "none",
                                 linewidth=lw * UNIT_PT, zorder=3))

    def diamond(self, x, y, r, *, fill, edge, lw):
        self.ax.add_patch(Polygon([(x, y - r), (x + r, y), (x, y + r), (x - r, y)],
                                  closed=True, facecolor=fill, edgecolor=edge,
                                  linewidth=lw * UNIT_PT, zorder=4))


def draw(data: dict[str, object], stats: pd.DataFrame) -> tuple[plt.Figure, int]:
    """Теплова карта, смуга RMS по лунках і смуга кількості клітин в одному кадрі."""
    info = order_features(data["features"])
    prof = data["prof"]
    st = stats.set_index("condition")

    fig = plt.figure(figsize=(CANVAS_W / 100, CANVAS_H / 100), facecolor="white")
    c = Canvas(fig)

    x_lab_c, x_lab_d, x0 = 36.0, 168.0, 232.0
    cw, gap, rh, cgap, y0 = 9.35, 7.0, 47.0, 11.0, 218.0

    blocks: list[list] = []
    for r in info:
        key = "Viab" if r["family"] == "Кількість" else (r["object"], r["channel"])
        if not blocks or blocks[-1][0] != key:
            blocks.append([key, []])
        blocks[-1][1].append(r)
    xs, block_x, x = {}, [], x0
    for key, rs in blocks:
        bx = x
        for r in rs:
            xs[r["feature"]] = x
            x += cw
        block_x.append((key, bx, x))
        x += gap
    x_end = x - gap

    rows, y = [], y0
    for compound in ["DMSO"] + COMPOUNDS:
        for dose in (["vehicle"] if compound == "DMSO" else DOSES):
            rows.append((compound, dose, y))
            y += rh
        y += cgap
    y_end = y - cgap

    c.text(36, 44, "Профіль 13 умов за 108 ознаками Cell Painting (клітини 4T1)", 31,
           weight="bold", color="#111111")
    c.text(36, 76, "Ліворуч: колір комірки = медіана z (відносно DMSO) по 4 лунках; ознаки "
                   "згруповано за об'єктом, каналом і типом міри. Праворуч: ті самі лунки поодинці.",
           19, color="#444444")
    c.text(36, 100, f"Шкала z — симетрична логарифмічна, обрізана при |z| > {CLIP:.0f}; "
                    "біла крапка в комірці = колір обрізано.", 19, color="#444444")

    ytop = y0 - 8
    objs: dict[str, list[float]] = {}
    for key, bx, ex in block_x:
        if key == "Viab":
            continue
        objs.setdefault(key[0], [bx, ex])[1] = ex
    for obj, (a, b) in objs.items():
        c.line(a, ytop - 40, b - 1, ytop - 40, "#333333", 2)
        c.text((a + b) / 2, ytop - 48, OBJECT_LABEL[obj], 19, ha="center", weight="bold",
               color="#222222")
    for key, bx, ex in block_x:
        if key == "Viab":
            c.text(bx + cw / 2 + 5, ytop - 4, "клітин", 14, color="#222222", weight="bold",
                   rotation=90)
            continue
        n = next(b for b in blocks if b[0] == key)[1]
        c.text((bx + ex) / 2, ytop - 20, key[1], 17, ha="center")
        c.text((bx + ex) / 2, ytop - 3, f"n={len(n)}", 12, ha="center", color="#777777")

    clipped = 0
    for compound, dose, yy in rows:
        cond = f"{compound} | {dose}"
        for r in info:
            z = float(prof.loc[cond, r["feature"]])
            c.rect(xs[r["feature"]], yy, cw + 0.35, rh, fill=ramp(signed_log(z)))
            if abs(z) > CLIP and compound != "DMSO":
                clipped += 1
                c.circle(xs[r["feature"]] + cw / 2, yy + rh / 2, 2.3, fill="#FFFFFF")
    for compound, dose, yy in rows:
        if dose not in ("vehicle", "EC20"):
            c.line(x0 - 2, yy, x_end + 2, yy, "#FFFFFF", 1.6)

    for compound in ["DMSO"] + COMPOUNDS:
        rr = [r for r in rows if r[0] == compound]
        ya, yb = rr[0][2], rr[-1][2] + rh
        c.rect(x_lab_c - 12, ya, 5, yb - ya, fill=PALETTE[compound])
        if compound == "DMSO":
            c.text(x_lab_c, (ya + yb) / 2 + 6, "DMSO", 21, weight="bold")
            c.text(x_lab_d, (ya + yb) / 2 + 6, "контроль", 18)
        else:
            c.text(x_lab_c, (ya + yb) / 2 + 7, compound, 22, weight="bold", color="#222222")
            for _, dose, yy in rr:
                c.text(x_lab_d + 10, yy + rh / 2 + 6, dose, 19, color="#222222")

    ys1 = y_end + 12
    for r in info:
        count = r["family"] == "Кількість"
        c.rect(xs[r["feature"]], ys1, cw + 0.35, 11, fill=FAMILY_COLOR[r["family"]],
               edge="#111111" if count else None, lw=1)
    ys2 = ys1 + 15
    for r in info:
        if r["bckg"]:
            c.rect(xs[r["feature"]], ys2, cw + 0.35, 11, fill="#111111")
    c.text(x0 - 8, ys1 + 10, "тип міри", 15, ha="right")
    c.text(x0 - 8, ys2 + 10, "фон (Bckg)", 15, ha="right")

    lx, ly = x0, ys2 + 44
    for fam in FAMILY_ORDER:
        c.rect(lx, ly - 12, 14, 14, fill=FAMILY_COLOR[fam],
               edge="#111111" if fam == "Кількість" else None, lw=1)
        c.text(lx + 20, ly, fam, 16)
        lx += 28 + 9.2 * len(fam)
    c.rect(lx + 10, ly - 12, 14, 14, fill="#111111")
    c.text(lx + 30, ly, "ознака містить «Bckg» (13 із 108)", 16)

    cbx, cby, cbw, cbh, n = x0 + 20, ly + 30, 520, 18, 200
    for i in range(n):
        t = -1 + 2 * i / (n - 1)
        c.rect(cbx + cbw * i / n, cby, cbw / n + 0.5, cbh, fill=ramp(t))
    for zt in [-40, -10, -3, -1, 0, 1, 3, 10, 40]:
        pxv = cbx + cbw * (signed_log(zt) + 1) / 2
        c.line(pxv, cby + cbh, pxv, cby + cbh + 5, "#333333", 1.5)
        label = ("−" if zt < 0 else ("+" if zt > 0 else "")) + str(abs(zt))
        if abs(zt) == 40:
            label = "≤−40" if zt < 0 else "≥+40"
        c.text(pxv, cby + cbh + 23, label, 15, ha="center")
    c.text(cbx - 8, cby + 14, "z:", 17, ha="right", weight="bold")
    # Два рядки, а не один: ширина напису залежить від шрифту, і вони накладалися.
    c.text(cbx + cbw + 16, cby + 7, "− нижче DMSO", 15, color="#1F4E8C", weight="bold")
    c.text(cbx + cbw + 16, cby + 25, "+ вище DMSO", 15, color="#A50F15", weight="bold")
    total = len(COMPOUNDS) * len(DOSES) * len(data["features"])
    c.text(cbx, cby + cbh + 50,
           f"Обрізано {clipped} із {total} значень (12 умов × 108 ознак) "
           f"= {100 * clipped / total:.1f} %", 15, color="#444444")

    sx0, sw1, rmax = x_end + 36, 300.0, 22.0
    px = lambda v: sx0 + sw1 * v / rmax
    c.text(sx0, y0 - 52, "Сила ефекту: RMS z", 20, weight="bold", color="#111111")
    c.text(sx0, y0 - 31, "по 108 ознаках, кожна лунка окремо", 15, color="#444444")
    for gv in [0, 5, 10, 15, 20]:
        c.line(px(gv), y0 - 6, px(gv), y_end, "#DDDDDD", 1)
        c.text(px(gv), y_end + 24, str(gv), 15, ha="center", color="#444444")
    c.text(sx0 + sw1 / 2, y_end + 46, "RMS z (по 108 ознаках)", 15, ha="center", color="#444444")
    for compound, dose, yy in rows:
        r = st.loc[f"{compound} | {dose}"]
        cy, col = yy + rh / 2, PALETTE[compound]
        c.line(px(r["boot90_lo"]), cy, px(r["boot90_hi"]), cy, col, 3, alpha=0.55, cap="round")
        for k, i in enumerate(sorted(range(4), key=lambda i: r["well_rms"][i])):
            c.circle(px(r["well_rms"][i]), cy + (k - 1.5) * 4.6, 5.0, fill=col,
                     edge="#FFFFFF", lw=1)
        c.line(px(r["rms_profile"]), cy - 15, px(r["rms_profile"]), cy + 15, "#111111", 2.6)
        c.diamond(px(r["rms_profile_no_bckg"]), cy, 6.5, fill="#FFFFFF", edge="#111111", lw=1.6)

    lgy = y_end + 80
    c.circle(sx0 + 8, lgy + 2, 5, fill="#888888")
    c.text(sx0 + 20, lgy + 7, "лунка", 15)
    c.line(sx0 + 78, lgy - 8, sx0 + 78, lgy + 14, "#111111", 2.6)
    c.text(sx0 + 88, lgy + 7, "профіль умови", 15)
    c.line(sx0 + 218, lgy + 2, sx0 + 248, lgy + 2, "#888888", 3, alpha=0.6)
    c.text(sx0 + 254, lgy + 7, "90% bootstrap", 15)
    c.diamond(sx0 + 8, lgy + 37, 7, fill="#FFFFFF", edge="#111111", lw=1.6)
    c.text(sx0 + 22, lgy + 43, "RMS профілю без 13 ознак Bckg (95 ознак)", 15)

    cx0, cwid, cmax = sx0 + sw1 + 40, 170.0, 130.0
    cxp = lambda v: cx0 + cwid * v / cmax
    c.text(cx0, y0 - 52, "Клітин, % від DMSO", 20, weight="bold", color="#111111")
    c.text(cx0, y0 - 31, "Nuclei Count, окрема вісь", 15, color="#444444")
    for gv in [0, 50, 100]:
        c.line(cxp(gv), y0 - 6, cxp(gv), y_end, "#DDDDDD" if gv != 100 else "#999999", 1,
               dash=None if gv != 100 else (0, (4, 3)))
        c.text(cxp(gv), y_end + 24, str(gv), 15, ha="center", color="#444444")
    c.text(cx0 + cwid / 2, y_end + 46, "% середнього DMSO", 15, ha="center", color="#444444")
    for compound, dose, yy in rows:
        r = st.loc[f"{compound} | {dose}"]
        cy = yy + rh / 2
        for k, i in enumerate(sorted(range(4), key=lambda i: r["cells_pct"][i])):
            c.circle(cxp(r["cells_pct"][i]), cy + (k - 1.5) * 4.6, 4.6, fill=PALETTE[compound],
                     edge="#FFFFFF", lw=1)

    y_ec90 = next(y for comp, dose, y in rows if comp == "Cmpd 3" and dose == "EC90")
    c.text(cxp(52), y_ec90 + rh / 2 + 5, "← L5: 464 клітини", 14, style="italic")
    c.text(px(14.3), y_ec90 + rh / 2 + 5, "EC90 < EC50", 14, style="italic")
    return fig, clipped


def run(results: Path, output: Path, *, draws: int = 10000, dpi: int = 200) -> dict[str, object]:
    """Зібрати малюнок і записати його в <output>/main/figures/primary_heatmap.png."""
    data = load(results)
    stats = condition_stats(data, draws=draws)
    fig, clipped = draw(data, stats)
    figures = output / "main" / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    path = figures / "primary_heatmap.png"
    fig.savefig(path, dpi=dpi, facecolor="white")
    plt.close(fig)
    table = output / "main" / "primary_figure_stats.csv"
    save_csv(stats.assign(well_rms=stats.well_rms.map(lambda v: " ".join(f"{x:.3f}" for x in v)),
                          cells_pct=stats.cells_pct.map(lambda v: " ".join(f"{x:.1f}" for x in v)),
                          wells=stats.wells.map(" ".join)),
             table, index=False)
    return {"figure": path, "table": table, "clipped": clipped}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--draws", type=int, default=10000)
    args = parser.parse_args()
    out = run(args.results, args.output, draws=args.draws)
    print(f"малюнок: {out['figure']}")
    print(f"таблиця: {out['table']}")
    print(f"обрізано комірок: {out['clipped']} із 1296")


if __name__ == "__main__":
    main()
