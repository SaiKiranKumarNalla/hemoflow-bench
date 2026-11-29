"""fig02 (velocity magnitude) and, via ``panel_figure``, fig03 (shear rate): V1 Newtonian 2D runs of six families."""
from matplotlib.colors import Normalize

from style import *

SEL = [("G2", "Sudden expansion"), ("G3", "Stenosis"), ("G9", "Pinch-relaxation stages"),
       ("G11", "Bifurcation loop with island"), ("G4", "Symmetric Y-split"), ("G6", "Serpentine U-bends"),
       ("G13", "Trifurcation")]


ROWS = [["G2", "G3"], ["G9", "G11"], ["G4", "G6", "G13"]]
TITLES = dict(SEL)
S = 0.15              # inches per h1 (common to all panels), figure width
LM, GAPX = 0.62, 0.62          # left margin (room for y tick labels), horizontal gap between panels (in)
TOP, BOT = 0.55, 1.15           # title block above, tick labels + colour bar below each axes (in)


def panel_figure(name, fieldfn, cbar_label, suptitle, *, pct=None, note=None):
    idx = load_index()
    data = {}
    for fam in (f for r in ROWS for f in r):
        meta = pick_run(idx["runs"][fam], "V1")
        r = next(x for x in load_family(fam) if x["id"] == meta["id"])
        data[fam] = (r, decode_run(r), Outline(fam, r["geometry_params"]))
    dims = {f: (d[2].bounds[1] - d[2].bounds[0], d[2].bounds[3] - d[2].bounds[2]) for f, d in data.items()}
    row_h = [max(dims[f][1] for f in r) * S + TOP + BOT for r in ROWS]
    W = max(sum(max(dims[f][0] * S, 2.5) + GAPX for f in r) for r in ROWS) + LM - GAPX + 0.25
    H = sum(row_h) + 1.3
    fig = plt.figure(figsize=(W, H))
    fig.text(0.01, 1 - 0.1 / H, suptitle, ha="left", va="top", fontsize=11)
    ytop = H - 0.45
    for row, rh in zip(ROWS, row_h):
        x = LM
        for fam in row:
            r, run, o = data[fam]
            w, h = dims[fam][0] * S, dims[fam][1] * S
            ax = fig.add_axes([x / W, (ytop - TOP - h) / H, w / W, h / H])
            arr = fieldfn(run)
            vmax = float(np.percentile(arr[run["mask"]], pct)) if pct else float(arr[run["mask"]].max())
            im = draw_field(ax, o, run, arr, vmin=0, vmax=vmax)
            xmin, xmax, ymin, ymax = o.bounds
            ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax); ax.set_aspect("auto")
            ax.tick_params(labelsize=8)
            star_axes(ax)
            fig.text(x / W, (ytop - 0.04) / H, f"{fam}  {TITLES[fam]}", ha="left", va="top", fontsize=10)
            fig.text(x / W, (ytop - 0.24) / H, f"Re = {r['Re']:.1f},  \u03c6 = {r['phi_in']:.2f},  h\u2081 = {r['h_um']:.0f} \u00b5m",
                     ha="left", va="top", fontsize=8.5, color=GREY)
            bx1, by = (x + w) / W, (ytop - TOP + 0.12) / H
            fig.add_artist(plt.Line2D([bx1 - 5 * S / W, bx1], [by, by], color="#111", lw=2, solid_capstyle="butt"))
            fig.text(bx1 - 5 * S / W - 0.05 / W, by, f"5 h\u2081 = {5 * r['h_um']:.0f} \u00b5m", ha="right", va="center", fontsize=8)
            cw = min(max(w, 1.6), 2.3)
            cax = fig.add_axes([x / W, (ytop - TOP - h - 0.72) / H, cw / W, 0.09 / H])
            cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="max" if pct else "neither")
            cb.set_label(cbar_label, fontsize=8.5); cb.ax.tick_params(labelsize=8); cb.outline.set_linewidth(0.4)
            x += max(w, 2.5) + GAPX
        ytop -= rh
    fig.text(0.01, 0.1 / H, (note + "\n" if note else "") + NOTE_2D + ". Walls from the exact geometry; fields masked to the fluid domain; one length scale for all panels.",
             ha="left", va="bottom", fontsize=7.5, color=GREY, linespacing=1.4)
    save(fig, name)


def main():
    panel_figure("fig02_velocity_fields", speed, "|u*| = |u| / U",
                 "Velocity magnitude, V1 Newtonian runs at the median Re of each family")


if __name__ == "__main__":
    main()
