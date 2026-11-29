"""fig00: the 13 microfluidic families G1-G13 at default parameters, same scale, inlet/outlet marked."""
from matplotlib.lines import Line2D

from style import *

S = 0.145  # inches per h1 -- identical for every panel
ROWS = [["G1", "G2"], ["G3", "G8", "G9"], ["G10", "G12"], ["G4", "G5", "G6", "G7"], ["G11", "G13"]]
GAP, LAB, LM = 4.0, 0.30, 0.35  # unit gap between panels (h1), label height (in), left margin (in)
SHORT = {"G1": "Straight channel", "G2": "Sudden expansion", "G3": "Stenosis", "G4": "Symmetric Y-split",
         "G5": "Asymmetric Y-split", "G6": "Serpentine U-bends", "G7": "Expansion + Y-split",
         "G8": "Cosine Venturi", "G9": "Pinch-relaxation stages", "G10": "Vortex pocket",
         "G11": "Bifurcation loop with island", "G12": "Sinusoidal meander", "G13": "Trifurcation"}


def main():
    outs = {f: Outline(f) for r in ROWS for f in r}
    dims = {f: (o.bounds[1] - o.bounds[0], o.bounds[3] - o.bounds[2]) for f, o in outs.items()}
    row_h = [max(dims[f][1] for f in r) * S + LAB + 0.12 for r in ROWS]
    W = max(sum(dims[f][0] + GAP for f in r) * S for r in ROWS) + LM + 0.2
    H = sum(row_h) + 0.8
    fig = plt.figure(figsize=(W, H))
    ytop = H - 0.1
    for r, rh in zip(ROWS, row_h):
        xcur = LM
        for f in r:
            w, h = dims[f]
            o = outs[f]
            ax = fig.add_axes([xcur / W, (ytop - LAB - h * S) / H, w * S / W, h * S / H])
            xmin, xmax, ymin, ymax = o.bounds
            draw_outline(ax, o, ports=True, lw=1.0)
            ax.set_xlim(xmin, xmax); ax.set_ylim(ymin, ymax); ax.set_aspect("auto")
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            fig.text(xcur / W, (ytop - 0.04) / H, f"{f}  {SHORT[f]}", ha="left", va="top", fontsize=9)
            xcur += (w + GAP) * S
        ytop -= rh
    # legend + scale bar at the bottom
        handles = [Line2D([], [], color=OI["sky"], lw=3, label="inlet"), Line2D([], [], color=OI["vermillion"], lw=3, label="outlet"),
               Line2D([], [], color=WALL, lw=1.2, label="wall"),
               Line2D([], [], marker="s", ls="", color=SOLID, markeredgecolor="#bbbbbb", label="solid")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(LM / W - 0.01, 0.0), ncol=4, fontsize=8.5, handlelength=1.6)
    bx = (W - LM - 0.2 - 5 * S) / W
    fig.add_artist(Line2D([bx, bx + 5 * S / W], [0.2 / H] * 2, color="#111", lw=2.2))
    fig.text(bx + 2.5 * S / W, 0.24 / H, "5 h₁", ha="center", va="bottom", fontsize=8.5)
    fig.text(LM / W, 0.46 / H, "2D microfluidic geometries (channel-width plane) at default parameters, one common scale; flow enters at the blue inlet. Panels are packed for compactness.",
             ha="left", va="bottom", fontsize=8, color=GREY)
    save(fig, "fig00_families")


if __name__ == "__main__":
    main()
