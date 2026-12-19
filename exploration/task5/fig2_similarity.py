"""Figure 2 (supporting): direction similarity (cosine) between condition profiles + replicate reproducibility.
Run: python fig2_similarity.py -> fig2_similarity.svg/.png, stats2.txt"""
import json, math, sys
sys.stdout.reconfigure(encoding="utf-8")
from common import *
from svgkit import SVG, render_png, ramp
from fig1_primary import PAL

D = load()
feats, prof, wells, Z = D["feats"], D["prof"], D["wells"], D["Z"]
tc = [cname(c, d) for c in COMPOUNDS for d in DOSES]
nb = [j for j, f in enumerate(feats) if "Bckg" not in f]
allj = list(range(len(feats)))
sub = lambda v, idx: [v[j] for j in idx]
C = {(a, b): cosine(prof[a], prof[b]) for a in tc for b in tc}
Cnb = {(a, b): cosine(sub(prof[a], nb), sub(prof[b], nb)) for a in tc for b in tc}
rep = {}
for c in tc:
    ws = wells[c]
    rep[c] = median([cosine(Z[a], Z[b]) for i, a in enumerate(ws) for b in ws[i + 1:]])
ok = {c: rep[c] >= 0.8 for c in tc}
good = [c for c in tc if ok[c]]
L = []
L.append("reproducible (median replicate cosine >= 0.8): " + ", ".join(f"{c} {rep[c]:.2f}" for c in good))
L.append("not reproducible: " + ", ".join(f"{c} {rep[c]:.2f}" for c in tc if not ok[c]))
pairs = [(C[(a, b)], a, b) for i, a in enumerate(good) for b in good[i + 1:] if a.split(" | ")[0] != b.split(" | ")[0]]
vals = [v for v, _, _ in pairs]
L.append(f"cross-compound cosine among {len(good)} reproducible conditions: n={len(vals)} min {min(vals):.2f} median {median(vals):.2f} max {max(vals):.2f}")
low = sorted(pairs)[:3]
L.append("lowest: " + "; ".join(f"{a}/{b} {v:.2f}" for v, a, b in low))
for d in ["EC50", "EC90"]:
    ps = [(C[(cname(a, d), cname(b, d))], a, b) for i, a in enumerate(COMPOUNDS) for b in COMPOUNDS[i + 1:]]
    L.append(f"same level {d}: cos range {min(p[0] for p in ps):.2f}..{max(p[0] for p in ps):.2f}; " + ", ".join(f"{a}/{b} {v:.2f}" for v, a, b in ps))
diffs = sorted(((abs(C[k] - Cnb[k]), k) for k in C if k[0] < k[1]), reverse=True)[:3]
L.append("largest |cos108 - cos95noBckg|: " + "; ".join(f"{a}/{b} {v:.2f} ({C[(a,b)]:.2f} vs {Cnb[(a,b)]:.2f})" for v, (a, b) in diffs))
dg = [abs(C[k] - Cnb[k]) for k in C if k[0] < k[1] and ok[k[0]] and ok[k[1]]]
L.append(f"max |diff| among reproducible pairs: {max(dg):.2f}")
within = [(C[(cname(c, "EC50"), cname(c, "EC90"))], c) for c in COMPOUNDS]
L.append("same compound EC50 vs EC90 cosine: " + ", ".join(f"{c} {v:.2f}" for v, c in within))
(HERE / "stats2.txt").write_text("\n".join(L), encoding="utf-8")
print("\n".join(L))

# ---------------------------------- draw ----------------------------------
W, H = 1920, 1080
s = SVG(W, H)
s.text(36, 44, "Наскільки схожі профілі умов за напрямком (косинусна схожість)", 31, weight="bold", fill="#111")
s.text(36, 76, "Косинус між медіанними профілями z (108 ознак): 1 — однаковий напрям, 0 — ортогональні. Величину ефекту він ігнорує.", 19, fill="#444")
s.text(36, 100, "Умови з нестабільним профілем між лунками (праворуч, медіана cos між повторами < 0.8) показано блідо: їхні косинуси ненадійні.", 19, fill="#444")
cell = 58
mx0, my0 = 250, 250
n = len(tc)
SEQ = [(0, "#F7F7F7"), (0.5, "#9ECAE1"), (0.8, "#3182BD"), (1.0, "#08306B")]
for i, a in enumerate(tc):
    for j, b in enumerate(tc):
        v = C[(a, b)]
        faded = not (ok[a] and ok[b])
        col = ramp(SEQ, max(v, 0))
        x, y = mx0 + j * cell, my0 + i * cell
        s.rect(x, y, cell - 1.5, cell - 1.5, fill=col, opacity=0.38 if faded else 1)
        tcol = "#FFFFFF" if (v > 0.62 and not faded) else "#222"
        if a == b:
            s.text(x + cell / 2, y + cell / 2 + 5, "1", 16, anchor="middle", fill=tcol, weight="bold")
        else:
            s.text(x + cell / 2, y + cell / 2 + 5, f"{v:.2f}".replace("-0.", "−0."), 15, anchor="middle", fill=tcol if not faded else "#777")
# compound separators
for k in range(1, 4):
    s.line(mx0 + k * 3 * cell - 0.5, my0 - 4, mx0 + k * 3 * cell - 0.5, my0 + n * cell, "#111", 2.5)
    s.line(mx0 - 4, my0 + k * 3 * cell - 0.5, mx0 + n * cell, my0 + k * 3 * cell - 0.5, "#111", 2.5)
# labels
for i, c in enumerate(tc):
    comp, d = c.split(" | ")
    col = "#222" if ok[c] else "#888"
    s.text(mx0 - 12, my0 + i * cell + cell / 2 + 6, d, 17, anchor="end", fill=col)
    s.text(mx0 + i * cell + cell / 2, my0 - 12, d, 17, anchor="middle", fill=col)
for k, comp in enumerate(COMPOUNDS):
    yy = my0 + k * 3 * cell + 1.5 * cell
    s.rect(36, my0 + k * 3 * cell, 6, 3 * cell - 2, fill=PAL[comp])
    s.text(54, yy + 7, comp, 21, weight="bold", fill="#222")
    xx = mx0 + k * 3 * cell + 1.5 * cell
    s.rect(mx0 + k * 3 * cell, my0 - 66, 3 * cell - 2, 6, fill=PAL[comp])
    s.text(xx, my0 - 76, comp, 21, anchor="middle", weight="bold", fill="#222")
# reproducibility bars on the right
bx0, bw = mx0 + n * cell + 50, 260
s.text(bx0, my0 - 76, "Збіг між 4 лунками", 20, weight="bold", fill="#111")
s.text(bx0, my0 - 54, "медіана cos між лунками однієї умови", 15, fill="#444")
bp = lambda v: bx0 + bw * max(v, 0) / 1.0
for i, c in enumerate(tc):
    comp = c.split(" | ")[0]
    y = my0 + i * cell + cell / 2
    s.rect(bx0, y - 9, bw, 18, fill="#F0F0F0")
    s.rect(bx0, y - 9, bp(rep[c]) - bx0, 18, fill=PAL[comp], opacity=1 if ok[c] else 0.45)
    s.text(bx0 + bw + 10, y + 6, f"{rep[c]:.2f}", 15, fill="#222" if ok[c] else "#888")
s.line(bp(0.8), my0 - 6, bp(0.8), my0 + n * cell, "#111", 1.8, dash="5 4")
s.text(bp(0.8), my0 + n * cell + 22, "поріг 0.8", 15, anchor="middle", fill="#111")
# colour bar
cby = my0 + n * cell + 52
for k in range(120):
    t = k / 119
    s.rect(mx0 + 2.6 * cell * 0 + k * 3.3, cby, 3.6, 16, fill=ramp(SEQ, t))
for v in [0, 0.5, 0.8, 1.0]:
    xx = mx0 + v * 119 * 3.3
    s.line(xx, cby + 16, xx, cby + 21, "#333", 1.5)
    s.text(xx, cby + 40, ("0" if v == 0 else f"{v:g}"), 15, anchor="middle", fill="#333")
s.text(mx0 - 8, cby + 14, "cos:", 16, anchor="end", weight="bold", fill="#333")
s.text(mx0 + 119 * 3.3 + 20, cby + 14, "від'ємні значення (мін. −0.08) показано як 0, число в комірці точне", 15, fill="#444")
# takeaways box
tx = bx0 + bw + 70
tw = W - tx - 36
if tw < 380: tx = W - 36 - 380; tw = 380
s.text(tx, my0 - 76, "Що з цього видно", 20, weight="bold", fill="#111")
txt = [
    f"• Серед 8 стабільних умов (EC50/EC90) косинус між",
    f"  сполуками {min(vals):.2f}–{max(vals):.2f} (медіана {median(vals):.2f}); для EC50 і EC90",
    f"  однієї сполуки — {min(v for v,_ in within):.2f}–{max(v for v,_ in within):.2f}. Тобто за напрямком сполуки",
    "  розрізняються приблизно так само, як дози однієї",
    "  сполуки: напрям слабо розділяє сполуки, головна",
    "  відмінність — у величині ефекту.",
    "",
    "• EC20 за напрямком не інтерпретувати: профіль близький",
    f"  до шуму (cos між лунками {rep['Cmpd 1 | EC20']:.2f}–{rep['Cmpd 3 | EC20']:.2f}).",
    "",
    f"• Без 13 ознак Bckg косинус між стабільними умовами",
    f"  зсувається до {max(dg):.2f}; тонкі відмінності чутливі до цього вибору.",
    "",
    "• Спільний напрям — спостереження, а не пояснення: його",
    "  природу (загальна токсичність, щільність клітин) ці дані",
    "  не розрізняють."
]
for k, line in enumerate(txt):
    s.text(tx, my0 - 36 + k * 26, line, 17, fill="#222")
s.save(HERE / "fig2_similarity.svg")
render_png(HERE / "fig2_similarity.svg", HERE / "fig2_similarity.png", W, H, scale=2)
