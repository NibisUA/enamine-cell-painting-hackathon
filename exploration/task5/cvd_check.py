"""Colour-vision-deficiency check (Machado et al. 2009, severity 1.0) of the compound palette: min pairwise CIE76 dE."""
import itertools, math, sys
sys.stdout.reconfigure(encoding="utf-8")

M = {
    "deuteranopia": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
    "protanopia": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
    "tritanopia": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]],
}


def lin(c): return c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4
def gam(c): c = min(max(c, 0), 1); return 12.92 * c if c <= .0031308 else 1.055 * c ** (1 / 2.4) - .055


def rgb(h): return [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]


def lab(r):
    r = [lin(c) for c in r]
    x = .4124 * r[0] + .3576 * r[1] + .1805 * r[2]; y = .2126 * r[0] + .7152 * r[1] + .0722 * r[2]; z = .0193 * r[0] + .1192 * r[1] + .9505 * r[2]
    f = lambda t: t ** (1 / 3) if t > .008856 else 7.787 * t + 16 / 116
    fx, fy, fz = f(x / .95047), f(y), f(z / 1.08883)
    return (116 * fy - 16, 500 * (fx - fy), 200 * (fy - fz))


def sim(h, kind):
    r = [lin(c) for c in rgb(h)]
    m = M[kind]
    return [gam(sum(m[i][j] * r[j] for j in range(3))) for i in range(3)]


def dE(a, b): return math.dist(lab(a), lab(b))


def check(pal, name):
    print(f"== {name}")
    for kind in ["normal"] + list(M):
        cols = {k: (rgb(v) if kind == "normal" else sim(v, kind)) for k, v in pal.items()}
        pairs = sorted((dE(cols[a], cols[b]), a, b) for a, b in itertools.combinations(cols, 2))
        print(f"{kind:13s} min dE {pairs[0][0]:5.1f} ({pairs[0][1]}/{pairs[0][2]}), next {pairs[1][0]:5.1f} ({pairs[1][1]}/{pairs[1][2]})")


if __name__ == "__main__":
    check({"DMSO": "#6B6B6B", "Piperine": "#087F8C", "Cmpd 1": "#4263BA", "Cmpd 2": "#C47520", "Cmpd 3": "#8353A4"}, "team palette")
    check({"DMSO": "#6B6B6B", "Piperine": "#009E73", "Cmpd 1": "#0072B2", "Cmpd 2": "#E69F00", "Cmpd 3": "#CC79A7"}, "Okabe-Ito")
    check({"DMSO": "#6B6B6B", "Piperine": "#087F8C", "Cmpd 1": "#2F4FA8", "Cmpd 2": "#D98A1F", "Cmpd 3": "#B2468F"}, "tweaked")
