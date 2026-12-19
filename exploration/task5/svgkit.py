"""Tiny SVG writer + headless-Chrome PNG rendering (no matplotlib available)."""
import subprocess, sys
from pathlib import Path
from xml.sax.saxutils import escape

CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
FONT = "Arial, 'Segoe UI', Helvetica, sans-serif"


class SVG:
    def __init__(self, w, h, bg="#FFFFFF"):
        self.w, self.h = w, h
        self.parts = [f'<rect x="0" y="0" width="{w}" height="{h}" fill="{bg}"/>']

    def rect(self, x, y, w, h, fill="none", stroke=None, sw=1, opacity=None, rx=0, extra=""):
        s = f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{fill}"'
        if stroke: s += f' stroke="{stroke}" stroke-width="{sw}"'
        if opacity is not None: s += f' opacity="{opacity}"'
        if rx: s += f' rx="{rx}"'
        self.parts.append(s + f' {extra}/>')

    def line(self, x1, y1, x2, y2, stroke="#000", sw=1, dash=None, opacity=None, cap="butt"):
        s = f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{stroke}" stroke-width="{sw}" stroke-linecap="{cap}"'
        if dash: s += f' stroke-dasharray="{dash}"'
        if opacity is not None: s += f' opacity="{opacity}"'
        self.parts.append(s + "/>")

    def circle(self, cx, cy, r, fill="#000", stroke=None, sw=1, opacity=None):
        s = f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r}" fill="{fill}"'
        if stroke: s += f' stroke="{stroke}" stroke-width="{sw}"'
        if opacity is not None: s += f' opacity="{opacity}"'
        self.parts.append(s + "/>")

    def poly(self, pts, fill="none", stroke=None, sw=1):
        p = " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)
        s = f'<polygon points="{p}" fill="{fill}"'
        if stroke: s += f' stroke="{stroke}" stroke-width="{sw}"'
        self.parts.append(s + "/>")

    def text(self, x, y, t, size=18, fill="#222", anchor="start", weight="normal", rotate=None, italic=False, base="auto"):
        tr = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate is not None else ""
        st = ' font-style="italic"' if italic else ""
        self.parts.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" '
                          f'font-weight="{weight}" dominant-baseline="{base}"{st}{tr}>{escape(t)}</text>')

    def raw(self, s):
        self.parts.append(s)

    def save(self, path):
        body = "\n".join(self.parts)
        Path(path).write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" viewBox="0 0 {self.w} {self.h}" '
            f'font-family="{FONT}">\n{body}\n</svg>\n', encoding="utf-8")


def render_png(svg_path, png_path, w, h, scale=2, crop=None):
    """Headless Chrome screenshot of an svg. crop=(x,y,cw,ch) renders only that region (for QA zooms)."""
    svg_path = Path(svg_path).resolve()
    target = svg_path
    ww, hh = w, h
    if crop:
        x, y, cw, ch = crop
        html = svg_path.with_suffix(".crop.html")
        html.write_text(f'<html><body style="margin:0;overflow:hidden"><div style="width:{cw}px;height:{ch}px;overflow:hidden;position:relative">'
                        f'<img src="{svg_path.name}" style="position:absolute;left:{-x}px;top:{-y}px;width:{w}px;height:{h}px"></div></body></html>', encoding="utf-8")
        target, ww, hh = html, cw, ch
    cmd = [CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--no-sandbox", f"--force-device-scale-factor={scale}",
           f"--window-size={ww},{hh}", f"--screenshot={Path(png_path).resolve()}", target.as_uri()]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=120)
    if crop:
        target.unlink()


def lerp(c1, c2, t):
    a = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c2[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(x + (y - x) * t):02X}" for x, y in zip(a, b))


def ramp(stops, t):
    """stops: list of (pos, hex) sorted by pos; t in range."""
    if t <= stops[0][0]: return stops[0][1]
    for (p0, c0), (p1, c1) in zip(stops, stops[1:]):
        if t <= p1:
            return lerp(c0, c1, (t - p0) / (p1 - p0))
    return stops[-1][1]
