"""fig08: window fraction f_window recorded in the corpus QoI, per family and variant."""
from style import *


def main():
    idx = load_index()
    fams = sorted(idx["runs"], key=fam_key)
    fig, ax = plt.subplots(figsize=(11, 4.2), layout="constrained")
    rng = np.random.default_rng(0)
    off = {"V1": -0.27, "V2": 0.0, "V4": 0.27}
    n = 0
    for k, f in enumerate(fams):
        for v in ("V1", "V2", "V4"):
            vals = [r["qoi"]["f_window"] for r in idx["runs"][f] if r["variant"] == v and r["qoi"].get("f_window") is not None]
            if not vals:
                continue
            n += len(vals)
            x = k + off[v]
            ax.scatter(x + rng.uniform(-0.08, 0.08, len(vals)), vals, s=7, color=VAR_COLORS[v], alpha=0.35, edgecolors="none")
            q1, med, q3 = np.percentile(vals, [25, 50, 75])
            ax.plot([x, x], [q1, q3], color=VAR_COLORS[v], lw=3.2, solid_capstyle="butt")
            ax.scatter([x], [med], s=26, color="white", edgecolor=VAR_COLORS[v], zorder=5, lw=1.2)
    ax.set_xticks(range(len(fams)), fams)
    ax.set_xlabel("geometry family"); ax.set_ylabel("f_window (fraction)")
    ax.set_ylim(-0.02, 1.02)
    ax.set_title("Fraction of the flow inside the 30–60 Pa shear window, all corpus runs (2D)")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=VAR_COLORS[v], lw=3, label=VAR_LABELS[v]) for v in VAR_COLORS] +
              [Line2D([], [], ls="", marker="o", mfc="white", mec="#555", label="median (bar: interquartile range)")],
              ncol=4, loc="upper center", fontsize=8.5)
    footnote(fig, f"{n} runs; f_window as recorded in the corpus QoI table (a screening fraction, not exposure or loading). " + NOTE_2D + ".")
    save(fig, "fig08_window_fraction")


if __name__ == "__main__":
    main()
