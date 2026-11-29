"""Shared style, data loading and geometry helpers for the documentation figures.

All figures: sans-serif 10 pt, sentence-case titles, thin axes without top/right spines,
perceptually uniform colour maps (viridis for magnitudes), Okabe-Ito categorical colours
(V1 blue, V2 orange, V4 green everywhere), walls as smooth dark-grey outlines drawn from the
exact geometry builders, solid regions light grey.  All corpus results are 2D (channel-width plane).
"""
from __future__ import annotations

import base64
import gzip
import json
import math
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402
from scipy import ndimage  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "site" / "data"
OUT = ROOT / "docs" / "figures"

VAR_COLORS = {"V1": "#0072B2", "V2": "#E69F00", "V4": "#009E73"}
VAR_LABELS = {"V1": "V1 Newtonian", "V2": "V2 Bird-Carreau", "V4": "V4 two-phase Euler-Euler"}
# further Okabe-Ito colours (never used for V1/V2/V4)
OI = {"vermillion": "#D55E00", "purple": "#CC79A7", "sky": "#56B4E9", "yellow": "#F0E442", "black": "#000000"}
WALL = "#3b3b3b"
SOLID = "#e6e6e6"
GREY = "#6e6e6e"
NOTE_2D = "2D microfluidic results, channel-width plane; lengths in units of h₁ (star units)"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
    "axes.titleweight": "regular", "axes.titlelocation": "left",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.edgecolor": "#444444", "axes.labelcolor": "#222222", "text.color": "#222222",
    "xtick.color": "#444444", "ytick.color": "#444444",
    "axes.grid": False, "legend.frameon": False,
    "figure.dpi": 100, "savefig.dpi": 200, "svg.fonttype": "none",
    "image.interpolation": "bilinear", "figure.facecolor": "white", "axes.facecolor": "white",
})


def save(fig, name: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200, facecolor="white")
    plt.close(fig)
    print("wrote", name)


# --------------------------------------------------------------------------- corpus data
def load_index() -> dict:
    return json.loads((DATA / "index.json").read_text())


def fam_key(f: str) -> int:
    return int(f[1:])


def load_family(fam: str) -> list[dict]:
    return json.load(gzip.open(DATA / f"{fam}.bin.gz"))["runs"]


def decode_run(r: dict) -> dict:
    """Decode one bundle run -> dict with x, y (1D), mask (ny,nx bool) and float fields (ny,nx)."""
    nx, ny = r["nx"], r["ny"]
    x = np.frombuffer(base64.b64decode(r["x"]), np.float32).astype(float)
    y = np.frombuffer(base64.b64decode(r["y"]), np.float32).astype(float)
    bits = np.frombuffer(base64.b64decode(r["mask"]), np.uint8)
    mask = np.unpackbits(bits)[: nx * ny].reshape(ny, nx).astype(bool)
    out = {"x": x, "y": y, "mask": mask, "meta": r, "fields": {}}
    for k, v in r["fields"].items():
        q = np.frombuffer(base64.b64decode(v["data"]), np.uint8).reshape(ny, nx).astype(float)
        out["fields"][k] = np.where(mask, v["min"] + q / 255.0 * (v["max"] - v["min"]), 0.0)
    return out


def speed(run: dict) -> np.ndarray:
    return np.hypot(run["fields"]["ux"], run["fields"]["uy"])


def shear_rate(run: dict) -> np.ndarray:
    """Scalar shear rate sqrt(2 D:D) in star units (same stencil as site/js/interpolator.js).
    Velocity is exactly zero (no-slip) in the solid pixels, which the bundle stores as 0."""
    ux, uy = run["fields"]["ux"], run["fields"]["uy"]
    dx = float(np.mean(np.diff(run["x"])))
    dy = float(np.mean(np.diff(run["y"])))
    dudy, dudx = np.gradient(ux, dy, dx)
    dvdy, dvdx = np.gradient(uy, dy, dx)
    dxy = 0.5 * (dudy + dvdx)
    return np.sqrt(2 * (dudx**2 + dvdy**2) + 4 * dxy**2)


def fill_nearest(a: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Replace values outside the (down-sampled) fluid mask by the nearest fluid value, so the exact
    wall polygon can clip the image without gaps.  Used for rendering only."""
    idx = ndimage.distance_transform_edt(~mask, return_distances=False, return_indices=True)
    return a[tuple(idx)]


# --------------------------------------------------------------------------- exact geometry
def _arc_points(p0, pm, p1, n=24):
    """Circular arc through three 2D points (sampled)."""
    ax, ay = p0; bx, by = pm; cx, cy = p1
    d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if abs(d) < 1e-12:
        return [p0, p1]
    ux = ((ax**2 + ay**2) * (by - cy) + (bx**2 + by**2) * (cy - ay) + (cx**2 + cy**2) * (ay - by)) / d
    uy = ((ax**2 + ay**2) * (cx - bx) + (bx**2 + by**2) * (ax - cx) + (cx**2 + cy**2) * (bx - ax)) / d
    r = math.hypot(ax - ux, ay - uy)
    a0, am, a1 = (math.atan2(p[1] - uy, p[0] - ux) for p in (p0, pm, p1))
    def unwrap(a, ref):
        while a < ref:
            a += 2 * math.pi
        return a
    am_ = unwrap(am, a0) ; a1_ = unwrap(a1, a0)
    if a1_ < am_:  # clockwise sweep
        a1_ -= 2 * math.pi
        am_ -= 2 * math.pi
    ts = np.linspace(a0, a1_, n)
    return [(ux + r * math.cos(t), uy + r * math.sin(t)) for t in ts]


class Outline:
    """Exact 2D outline of a family instance, built from its MeshSpec boundary patches."""

    def __init__(self, family: str, params: dict | None = None, level: int = 2):
        from hemoflow.geometry.microfluidic import FAMILIES, build_geometry

        merged = {p["name"]: p["default"] for p in FAMILIES[family]["params"]}
        merged.update(params or {})
        self.family, self.params = family, merged
        if family == "KG":  # axisymmetric meridional half-plane (x, r); axis at r = 0
            self._init_kg(build_geometry(family, merged, level=level))
            return
        spec = build_geometry(family, merged, level=level)
        V = spec.vertices
        arcs = {}
        for u, v, mid in spec.arcs:
            if abs(V[u][2]) < 1e-9 and abs(V[v][2]) < 1e-9:
                arcs[frozenset((u, v))] = (u, v, (mid[0], mid[1]))
        self.edges = {"wall": [], "inlet": [], "outlet": [], "other": []}
        for p in spec.patches:
            if p.patch_type == "empty" and p.name != "axis":
                continue
            if p.patch_type == "wedge":
                continue
            kind = ("wall" if p.patch_type == "wall" else "inlet" if p.name.startswith("inlet")
                    else "outlet" if p.name.startswith("outlet") else "other")
            for f in p.faces:
                z0 = [i for i in f if abs(V[i][2]) < 1e-9]
                if len(z0) != 2:
                    continue
                a, b = z0
                key = frozenset((a, b))
                if key in arcs:
                    u, v, mid = arcs[key]
                    pts = _arc_points(V[u][:2], mid, V[v][:2])
                    if (u, v) != (a, b):
                        pts = pts[::-1]
                else:
                    pts = [V[a][:2], V[b][:2]]
                self.edges[kind].append((a, b, pts))
        self.loops = self._loops()
        self.bounds = self._bounds()

    def _init_kg(self, spec):
        v = spec.vertices_2d  # (-Lin,0),(0,0),(Lout,0),(-Lin,r1),(0,r1),(Lout,r1),(0,r2),(Lout,r2)
        wall = [v[3], v[4], v[6], v[7]]
        self.edges = {"wall": [(0, 1, wall[0:2]), (1, 2, wall[1:3]), (2, 3, wall[2:4])],
                      "inlet": [(4, 5, [v[0], v[3]])], "outlet": [(6, 7, [v[2], v[7]])], "other": []}
        self.loops = [np.array([v[0], v[2], v[7], v[6], v[4], v[3]], float)]
        self.bounds = self._bounds()
        self.axis_y = 0.0

    def _loops(self):
        segs = [e for k in ("wall", "inlet", "outlet", "other") for e in self.edges[k]]
        adj: dict[int, list] = {}
        for i, (a, b, _) in enumerate(segs):
            adj.setdefault(a, []).append((i, b))
            adj.setdefault(b, []).append((i, a))
        used, loops = set(), []
        for i0, (a0, b0, pts0) in enumerate(segs):
            if i0 in used:
                continue
            used.add(i0)
            poly = list(pts0)
            cur, start = b0, a0
            while cur != start:
                nxt = [(i, n) for i, n in adj[cur] if i not in used]
                if not nxt:
                    break
                i, n = nxt[0]
                used.add(i)
                a, b, pts = segs[i]
                pts = pts if a == cur else pts[::-1]
                poly.extend(pts[1:])
                cur = n
            loops.append(np.array(poly))
        return loops

    @staticmethod
    def _area(p):
        x, y = p[:, 0], p[:, 1]
        return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)

    def _bounds(self):
        allp = np.vstack(self.loops)
        return allp[:, 0].min(), allp[:, 0].max(), allp[:, 1].min(), allp[:, 1].max()

    def path(self) -> MPath:
        outer = max(self.loops, key=lambda p: abs(self._area(p)))
        verts, codes = [], []
        for p in self.loops:
            q = p if (p is outer) == (self._area(p) > 0) else p[::-1]
            verts.extend(q.tolist() + [q[0].tolist()])
            codes.extend([MPath.MOVETO] + [MPath.LINETO] * (len(q) - 1) + [MPath.CLOSEPOLY])
        return MPath(verts, codes)

    def outer_path(self) -> MPath:
        outer = max(self.loops, key=lambda p: abs(self._area(p)))
        return MPath(np.vstack([outer, outer[:1]]), [MPath.MOVETO] + [MPath.LINETO] * (len(outer) - 1) + [MPath.CLOSEPOLY])

    def islands(self):
        outer = max(self.loops, key=lambda p: abs(self._area(p)))
        return [p for p in self.loops if p is not outer]

    def wall_segments(self):
        segs = []
        for _, _, pts in self.edges["wall"]:
            segs.extend(zip(pts[:-1], pts[1:]))
        return segs

    def port_segments(self, kind):
        return [(pts[0], pts[-1]) for _, _, pts in self.edges[kind]]


def draw_outline(ax, o: Outline, *, fill=SOLID, fluid="white", lw=1.1, ports=False, zorder=2):
    """Fluid polygon (white on a light-grey axes patch) with smooth dark-grey walls."""
    xmin, xmax, ymin, ymax = o.bounds
    pad = 0.04 * max(xmax - xmin, ymax - ymin)
    ax.set_facecolor(fill)
    ax.add_patch(PathPatch(o.outer_path(), fc=fluid, ec="none", zorder=1))
    for isl in o.islands():  # solid islands (no holes in compound paths: renderer-independent)
        ax.add_patch(plt.Polygon(isl, closed=True, fc=fill, ec="none", zorder=1.8))
    ax.add_collection(LineCollection(o.wall_segments(), colors=WALL, linewidths=lw,
                                     capstyle="round", joinstyle="round", zorder=zorder))
    if ports:
        for kind, col in (("inlet", OI["sky"]), ("outlet", OI["vermillion"])):
            ax.add_collection(LineCollection(o.port_segments(kind), colors=col, linewidths=lw * 1.8,
                                             capstyle="butt", zorder=zorder + 1))
    ax.set_xlim(xmin - pad, xmax + pad)
    ax.set_ylim(ymin - pad, ymax + pad)
    ax.set_aspect("equal")


def draw_field(ax, o: Outline, run: dict, arr: np.ndarray, *, cmap="viridis", norm=None, vmin=None, vmax=None):
    """Draw a field clipped to the exact fluid polygon (no bleeding into solids)."""
    draw_outline(ax, o, fluid="white")
    x, y = run["x"], run["y"]
    dx, dy = np.mean(np.diff(x)), np.mean(np.diff(y))
    ext = (x[0] - dx / 2, x[-1] + dx / 2, y[0] - dy / 2, y[-1] + dy / 2)
    a = fill_nearest(arr, run["mask"])
    im = ax.imshow(a, origin="lower", extent=ext, cmap=cmap, norm=norm, vmin=vmin if norm is None else None,
                   vmax=vmax if norm is None else None, interpolation="bilinear", zorder=1.5, aspect="equal")
    clip = PathPatch(o.outer_path(), transform=ax.transData, fc="none", ec="none")
    im.set_clip_path(clip)
    return im


def scalebar(ax, h_um: float | None, length_star: float = 5.0, *, loc=(0.03, 0.04)):
    """Scale bar of `length_star` (in h1) - labelled in star units and, if given, micrometres."""
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    xs, ys = x0 + loc[0] * (x1 - x0), y0 + loc[1] * (y1 - y0)
    ax.plot([xs, xs + length_star], [ys, ys], color="#111111", lw=2.0, solid_capstyle="butt", zorder=6)
    lab = f"{length_star:g} h₁" + (f" = {length_star * h_um:.0f} µm" if h_um else "")
    ax.text(xs + length_star / 2, ys + 0.02 * (y1 - y0), lab, ha="center", va="bottom", fontsize=8, zorder=6)


def star_axes(ax, xlabel=True, ylabel=True):
    if xlabel:
        ax.set_xlabel("x* = x / h₁")
    if ylabel:
        ax.set_ylabel("y* = y / h₁")


def pick_run(rows: list[dict], variant="V1", target_re=None) -> dict:
    """The run of this variant whose Re is closest to `target_re` (default: median Re)."""
    c = [r for r in rows if r["variant"] == variant and r.get("status") == "ok" and r.get("Re")]
    t = target_re if target_re is not None else float(np.median([r["Re"] for r in c]))
    return min(c, key=lambda r: abs(math.log(r["Re"] / t)))


def panel_label(ax, s: str):
    ax.text(0.0, 1.02, s, transform=ax.transAxes, ha="left", va="bottom", fontsize=10, fontweight="bold")


def footnote(fig, text: str, *, lines: int = 1) -> None:
    """Reserve room at the bottom of a constrained-layout figure and write a grey footnote there."""
    h = fig.get_size_inches()[1]
    pad = (0.18 + 0.14 * lines) / h
    fig.get_layout_engine().set(rect=(0, pad, 1, 1 - pad))
    fig.text(0.01, 0.1 / h, text, fontsize=7.5, color=GREY, va="bottom", ha="left")
