"""fig01: parameter ranges of the representative families G2-G7 (min / default / max of the primary parameter)
and the Karino-Goldsmith validation tube.  Within a row all panels share one scale."""
from matplotlib.lines import Line2D

from hemoflow.geometry.microfluidic import FAMILIES
from style import *

CASES = [("G2", "E", "Sudden expansion"), ("G3", "throat_ratio", "Stenosis"), ("G4", "theta_deg", "Symmetric Y-split"),
         ("G5", "theta_deg", "Asymmetric Y-split"), ("G6", "Rc_ratio", "Serpentine U-bends"),
         ("G7", "E", "Expansion chamber + Y-split")]
W, LM, GAP, LAB = 10.0, 0.25, 0.28, 0.52   # figure width (in), margins/gaps (in), label height (in)
SHORT = {'E': 'E', 'throat_ratio': 'throat ratio', 'theta_deg': 'angle (deg)', 'Rc_ratio': 'Rc'}
SMAX, HMAX = 0.20, 2.0                      # max inches per h1; max row height (in)


def main():
    rows = []
    for fam, pname, title in CASES:
        spec = {p["name"]: p for p in FAMILIES[fam]["params"]}[pname]
        outs = [(v, Outline(fam, {pname: v})) for v in (spec["min"], spec["default"], spec["max"])]
        rows.append((fam, title, spec, outs))
    layout = []
    for fam, title, spec, outs in rows:
        dims = [(o.bounds[1] - o.bounds[0], o.bounds[3] - o.bounds[2]) for _, o in outs]
        s = min(SMAX, (W - 2 * LM - 2 * GAP) / sum(d[0] for d in dims), HMAX / max(d[1] for d in dims))
        layout.append((s, dims, max(d[1] for d in dims) * s))
    kg = Outline("KG", {"E": 252 / 75.5, "L_in": 1000 / 151, "L_out": 5000 / 151})
    kgw, kgh = kg.bounds[1] - kg.bounds[0], kg.bounds[3] - kg.bounds[2]
    skg = (W - 2 * LM) / kgw
    H = sum(l[2] + LAB + 0.22 for l in layout) + 0.5 + kgh * skg + LAB + 1.0
    fig = plt.figure(figsize=(W, H))
    ytop = H - 0.1
    fig.text(LM / W, ytop / H, "2D microfluidic families: primary parameter at its minimum, default and maximum "
             "(channel-width plane; one scale per row)", ha="left", va="top", fontsize=10.5)
    ytop -= 0.4
    for (fam, title, spec, outs), (s, dims, rh) in zip(rows, layout):
        x = LM
        for (v, o), (w, h) in zip(outs, dims):
            ax = fig.add_axes([x / W, (ytop - LAB - h * s) / H, w * s / W, h * s / H])
            xmin, xmax, ymin, ymax = o.bounds
            draw_outline(ax, o, ports=True, lw=1.1)
            ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax); ax.set_aspect("auto")
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            if x == LM:
                fig.text(x / W, (ytop - 0.02) / H, f"{fam}  {title}", ha="left", va="top", fontsize=10)
            fig.text(x / W, (ytop - 0.27) / H, f"{SHORT[spec['name']]} = {v:g}", ha="left", va="top", fontsize=8.5, color=GREY)
            x += w * s + GAP
        # scale bar (5 h1) at the end of the row
        fig.add_artist(Line2D([(x - GAP + 0.0) / W - 5 * s / W, (x - GAP) / W], [(ytop - LAB - rh - 0.06) / H] * 2, color="#111", lw=2))
        fig.text((x - GAP) / W - 2.5 * s / W, (ytop - LAB - rh - 0.09) / H, "5 h₁", ha="center", va="top", fontsize=8)
        ytop -= rh + LAB + 0.1 + 0.12
    ytop -= 0.1
    ax = fig.add_axes([LM / W, (ytop - LAB - kgh * skg) / H, kgw * skg / W, kgh * skg / H])
    draw_outline(ax, kg, ports=True, lw=1.1)
    ax.set_xlim(kg.bounds[0], kg.bounds[1]); ax.set_ylim(0, kg.bounds[3]); ax.set_aspect("auto")
    ax.axhline(0, color=GREY, lw=0.8, dashes=(6, 2, 1, 2), zorder=4)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.text(LM / W, (ytop - 0.02) / H, "KG  Karino\u2013Goldsmith tube", ha="left", va="top", fontsize=10)
    fig.text(LM / W, (ytop - 0.27) / H, "meridional half-plane, axisymmetric; d\u2081 = 151 \u00b5m, E = 3.34; dash-dot = axis; validation only; lengths in d\u2081",
             ha="left", va="top", fontsize=8.5, color=GREY)
    handles = [Line2D([], [], color=OI["sky"], lw=3, label="inlet"), Line2D([], [], color=OI["vermillion"], lw=3, label="outlet"),
               Line2D([], [], color=WALL, lw=1.2, label="wall"),
               Line2D([], [], marker="s", ls="", color=SOLID, markeredgecolor="#bbbbbb", label="solid")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(LM / W - 0.01, 0.0), ncol=4, fontsize=8.5)
    save(fig, "fig01_geometries")


if __name__ == "__main__":
    main()
