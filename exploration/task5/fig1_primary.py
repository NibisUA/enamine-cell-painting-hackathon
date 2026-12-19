"""Figure 1 (primary): condition x feature heatmap (grouped by object/channel/measure family) + per-well RMS + cell count.
Run:  python fig1_primary.py   ->  fig1_primary_heatmap.svg / .png
"""
import math, sys
sys.stdout.reconfigure(encoding="utf-8")
from common import *
from svgkit import SVG, render_png, ramp

# colour-blind-checked compound palette (Okabe-Ito based; see cvd_check.py)
PAL = {"DMSO": "#6B6B6B", "Piperine": "#009E73", "Cmpd 1": "#0072B2", "Cmpd 2": "#E69F00", "Cmpd 3": "#CC79A7"}
CLIP = 40.0
DIV = [(-1, "#1F4E8C"), (-0.5, "#7FB1D9"), (0, "#F7F7F7"), (0.5, "#F4A582"), (1, "#A50F15")]
FAM_COL = {"Кількість": "#FFFFFF", "Розмір/форма": "#355C7D", "Положення/кут": "#9AA5B1", "Інтенсивність": "#F2C14E", "Текстура": "#B07BAC"}


def sl(z):  # signed log, clipped
    a = min(abs(z), CLIP)
    return math.copysign(math.log10(1 + a) / math.log10(1 + CLIP), z)


def build():
    D = load()
    feats, prof, wells = D["feats"], D["prof"], D["wells"]
    info = ordered_features(feats)
    fidx = {f: j for j, f in enumerate(feats)}
    nb_idx = [j for j, f in enumerate(feats) if "Bckg" not in f]
    W, H = 1920, 1080
    s = SVG(W, H)
    # ---------- layout ----------
    x_lab_c, x_lab_d = 36, 168       # compound / dose label x
    x0 = 232                          # heatmap left
    cw, gap = 9.35, 7.0               # column width, block gap
    # blocks
    blocks = []
    for r in info:
        key = "Viab" if r["family"] == "Кількість" else (r["object"], r["channel"])
        if not blocks or blocks[-1][0] != key: blocks.append([key, []])
        blocks[-1][1].append(r)
    xs = {}
    x = x0
    block_x = []
    for key, rs in blocks:
        bx = x
        for r in rs:
            xs[r["feature"]] = x; x += cw
        block_x.append((key, bx, x - cw + cw))
        x += gap
    x_end = x - gap
    rh, cgap = 47.0, 11.0
    y0 = 218
    # rows
    rows = []
    y = y0
    for gi, comp in enumerate(["DMSO"] + COMPOUNDS):
        ds = ["vehicle"] if comp == "DMSO" else DOSES
        for d in ds:
            rows.append((comp, d, y)); y += rh
        y += cgap
    y_end = y - cgap
    # ---------- title ----------
    s.text(36, 44, "Профіль 13 умов за 108 ознаками Cell Painting (клітини 4T1)", 31, weight="bold", fill="#111")
    s.text(36, 76, "Ліворуч: колір комірки = медіана z (відносно DMSO) по 4 лунках; ознаки згруповано за об'єктом, каналом і типом міри. "
                   "Праворуч: ті самі лунки поодинці.", 19, fill="#444")
    s.text(36, 100, f"Шкала z — симетрична логарифмічна, обрізана при |z| > {CLIP:.0f}; біла крапка в комірці = колір обрізано.", 19, fill="#444")
    # ---------- header: objects / channels ----------
    ytop = y0 - 8
    objs = {}
    for key, bx, ex in block_x:
        if key == "Viab": continue
        objs.setdefault(key[0], [bx, ex]); objs[key[0]][1] = ex
    ONAME = {"Nuclei": "Nuclei (ядра)", "Cells": "Cells (клітина)", "Organelles": "Organelles"}
    for o, (a, b) in objs.items():
        s.line(a, ytop - 40, b - 1, ytop - 40, "#333", 2)
        s.text((a + b) / 2, ytop - 48, ONAME[o], 19, anchor="middle", weight="bold", fill="#222")
    for key, bx, ex in block_x:
        if key == "Viab":
            s.text(bx + cw / 2 + 5, ytop - 4, "клітин", 14, anchor="start", fill="#222", weight="bold", rotate=-90)
            continue
        n = [b for b in blocks if b[0] == key][0][1]
        s.text((bx + ex) / 2, ytop - 20, key[1], 17, anchor="middle", fill="#333")
        s.text((bx + ex) / 2, ytop - 3 + 0, f"n={len(n)}", 12, anchor="middle", fill="#777")
    # ---------- heatmap cells ----------
    clipped = 0
    for comp, d, yy in rows:
        c = cname(comp, d)
        for r in info:
            j = fidx[r["feature"]]
            z = prof[c][j]
            col = ramp(DIV, sl(z))
            s.rect(xs[r["feature"]], yy, cw + 0.35, rh, fill=col)
            if abs(z) > CLIP and comp != "DMSO":
                clipped += 1
                s.circle(xs[r["feature"]] + cw / 2, yy + rh / 2, 2.3, fill="#FFFFFF")
    for comp, d, yy in rows:
        if d not in ("vehicle", "EC20"):
            s.line(x0 - 2, yy, x_end + 2, yy, "#FFFFFF", 1.6)
    # frame lines between compound groups
    for comp, d, yy in rows:
        comp_rows = [r for r in rows if r[0] == comp]
        if d == comp_rows[0][1] or comp == "DMSO":
            pass
    # row labels
    for comp in ["DMSO"] + COMPOUNDS:
        rr = [r for r in rows if r[0] == comp]
        ya, yb = rr[0][2], rr[-1][2] + rh
        s.rect(x_lab_c - 12, ya, 5, yb - ya, fill=PAL[comp])
        if comp == "DMSO":
            s.text(x_lab_c, (ya + yb) / 2 + 6, "DMSO", 21, weight="bold", fill="#333")
            s.text(x_lab_d, (ya + yb) / 2 + 6, "контроль", 18, fill="#333")
        else:
            s.text(x_lab_c, (ya + yb) / 2 + 7, comp, 22, weight="bold", fill="#222")
            for _, d, yy in rr:
                s.text(x_lab_d + 10, yy + rh / 2 + 6, d, 19, fill="#222")
    # ---------- stripes below heatmap ----------
    ys1 = y_end + 12
    for r in info:
        s.rect(xs[r["feature"]], ys1, cw + 0.35, 11, fill=FAM_COL[r["family"]], stroke="#111" if r["family"] == "Кількість" else None, sw=1)
    ys2 = ys1 + 15
    for r in info:
        if r["bckg"]:
            s.rect(xs[r["feature"]], ys2, cw + 0.35, 11, fill="#111")
    s.text(x0 - 8, ys1 + 10, "тип міри", 15, anchor="end", fill="#333")
    s.text(x0 - 8, ys2 + 10, "фон (Bckg)", 15, anchor="end", fill="#333")
    # legend for stripes
    lx, ly = x0, ys2 + 44
    for fam in ["Кількість", "Розмір/форма", "Положення/кут", "Інтенсивність", "Текстура"]:
        s.rect(lx, ly - 12, 14, 14, fill=FAM_COL[fam], stroke="#111" if fam == "Кількість" else None, sw=1)
        s.text(lx + 20, ly, fam, 16, fill="#333")
        lx += 28 + 9.2 * len(fam)
    s.rect(lx + 10, ly - 12, 14, 14, fill="#111")
    s.text(lx + 30, ly, "ознака містить «Bckg» (13 із 108)", 16, fill="#333")
    # ---------- colour bar ----------
    cbx, cby, cbw, cbh = x0 + 20, ly + 30, 520, 18
    N = 200
    for i in range(N):
        t = -1 + 2 * i / (N - 1)
        s.rect(cbx + cbw * i / N, cby, cbw / N + 0.5, cbh, fill=ramp(DIV, t))
    for zt in [-40, -10, -3, -1, 0, 1, 3, 10, 40]:
        px = cbx + cbw * (sl(zt) + 1) / 2
        s.line(px, cby + cbh, px, cby + cbh + 5, "#333", 1.5)
        lab = ("−" if zt < 0 else ("+" if zt > 0 else "")) + str(abs(zt))
        if abs(zt) == 40: lab = ("≤−40" if zt < 0 else "≥+40")
        s.text(px, cby + cbh + 23, lab, 15, anchor="middle", fill="#333")
    s.text(cbx - 8, cby + 14, "z:", 17, anchor="end", fill="#333", weight="bold")
    s.text(cbx + cbw + 16, cby + 14, "− нижче DMSO", 15, fill="#1F4E8C", weight="bold")
    s.text(cbx + cbw + 16 + 130, cby + 14, "+ вище DMSO", 15, fill="#A50F15", weight="bold")
    n_all = 12 * 108
    s.text(cbx, cby + cbh + 50, f"Обрізано {clipped} із {n_all} значень (12 умов × 108 ознак) = {100*clipped/n_all:.1f} %", 15, fill="#444")

    # ---------- sidebar 1: RMS ----------
    sx0 = x_end + 36
    sw1 = 300
    rmax = 22.0
    px = lambda v: sx0 + sw1 * v / rmax
    s.text(sx0, y0 - 52, "Сила ефекту: RMS z", 20, weight="bold", fill="#111")
    s.text(sx0, y0 - 31, "по 108 ознаках, кожна лунка окремо", 15, fill="#444")
    for gv in [0, 5, 10, 15, 20]:
        s.line(px(gv), y0 - 6, px(gv), y_end, "#DDDDDD", 1)
        s.text(px(gv), y_end + 24, str(gv), 15, anchor="middle", fill="#444")
    s.text(sx0 + sw1 / 2, y_end + 46, "RMS z (по 108 ознаках)", 15, anchor="middle", fill="#444")
    import json
    st = {r["condition"]: r for r in json.load(open(HERE / "stats.json", encoding="utf-8"))["conditions"]}
    for comp, d, yy in rows:
        c = cname(comp, d); r = st[c]
        cy = yy + rh / 2
        col = PAL[comp]
        s.line(px(r["ci90_lo"]), cy, px(r["ci90_hi"]), cy, col, 3, opacity=0.55, cap="round")
        # per-well dots with small vertical jitter by rank so overlapping values stay visible
        order = sorted(range(4), key=lambda i: r["well_rms"][i])
        for k, i in enumerate(order):
            s.circle(px(r["well_rms"][i]), cy + (k - 1.5) * 4.6, 5.0, fill=col, stroke="#FFFFFF", sw=1)
        s.line(px(r["rms_profile"]), cy - 15, px(r["rms_profile"]), cy + 15, "#111", 2.6)
        v = r["rms_profile_noBckg"]
        s.poly([(px(v), cy - 6.5), (px(v) + 6.5, cy), (px(v), cy + 6.5), (px(v) - 6.5, cy)], fill="#FFFFFF", stroke="#111", sw=1.6)
    # legend under sidebar 1
    lgy = y_end + 80
    s.circle(sx0 + 8, lgy + 2, 5, fill="#888")
    s.text(sx0 + 20, lgy + 7, "лунка", 15, fill="#333")
    s.line(sx0 + 78, lgy - 8, sx0 + 78, lgy + 14, "#111", 2.6)
    s.text(sx0 + 88, lgy + 7, "профіль умови", 15, fill="#333")
    s.line(sx0 + 218, lgy + 2, sx0 + 248, lgy + 2, "#888", 3, opacity=.6)
    s.text(sx0 + 254, lgy + 7, "90% bootstrap", 15, fill="#333")
    s.poly([(sx0 + 8, lgy + 30), (sx0 + 15, lgy + 37), (sx0 + 8, lgy + 44), (sx0 + 1, lgy + 37)], fill="#fff", stroke="#111", sw=1.6)
    s.text(sx0 + 22, lgy + 43, "RMS профілю без 13 ознак Bckg (95 ознак)", 15, fill="#333")

    # ---------- sidebar 2: cell count ----------
    cx0 = sx0 + sw1 + 40
    cwid = 170
    cmax = 130.0
    cxp = lambda v: cx0 + cwid * v / cmax
    s.text(cx0, y0 - 52, "Клітин, % від DMSO", 20, weight="bold", fill="#111")
    s.text(cx0, y0 - 31, "Nuclei Count, окрема вісь", 15, fill="#444")
    for gv in [0, 50, 100]:
        s.line(cxp(gv), y0 - 6, cxp(gv), y_end, "#DDDDDD" if gv != 100 else "#999999", 1, dash=None if gv != 100 else "4 3")
        s.text(cxp(gv), y_end + 24, str(gv), 15, anchor="middle", fill="#444")
    s.text(cx0 + cwid / 2, y_end + 46, "% середнього DMSO", 15, anchor="middle", fill="#444")
    for comp, d, yy in rows:
        c = cname(comp, d); r = st[c]; cy = yy + rh / 2
        order = sorted(range(4), key=lambda i: r["cells_pct"][i])
        for k, i in enumerate(order):
            s.circle(cxp(r["cells_pct"][i]), cy + (k - 1.5) * 4.6, 4.6, fill=PAL[comp], stroke="#fff", sw=1)
    # annotate L5
    r = st["Cmpd 3 | EC90"]
    yy = [y for cmp_, d_, y in rows if cmp_ == "Cmpd 3" and d_ == "EC90"][0]
    s.text(cxp(52), yy + rh / 2 + 5, "← L5: 464 клітини", 14, fill="#333", italic=True)
    ry = [y for cmp_, d_, y in rows if cmp_ == "Cmpd 3" and d_ == "EC90"][0]
    s.text(px(14.3), ry + rh / 2 + 5, "EC90 < EC50", 14, fill="#333", italic=True)
    s.save(HERE / "fig1_primary_heatmap.svg")
    return clipped, W, H


if __name__ == "__main__":
    clipped, W, H = build()
    print("clipped cells (treatments):", clipped)
    render_png(HERE / "fig1_primary_heatmap.svg", HERE / "fig1_primary_heatmap.png", W, H, scale=2)
