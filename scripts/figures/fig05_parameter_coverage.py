"""fig05: coverage of the flow / blood parameters over the 380 corpus designs (V1/V2/V4 share a design point)."""
from style import *


def designs():
    seen = {}
    for fam, rs in load_index()["runs"].items():
        for r in rs:
            if r.get("Re") and r.get("phi_in") is not None:
                seen[(fam, round(r["Re"], 6), round(r["phi_in"], 6))] = r
    return list(seen.values())


def main():
    des = designs()
    cols = [("Re", "Re (inlet)", True), ("phi_in", "inlet haematocrit φ", False),
            ("h_um", "h₁ (µm)", False), ("tau_w_Pa", "nominal wall shear τ_w (Pa)", True)]
    n = len(cols)
    fig, axes = plt.subplots(n, n, figsize=(9, 8.6), layout="constrained")
    for i, (ki, li, logi) in enumerate(cols):
        for j, (kj, lj, logj) in enumerate(cols):
            ax = axes[i, j]
            xs = np.array([r[kj] for r in des], float); ys = np.array([r[ki] for r in des], float)
            if j > i:
                ax.axis("off"); continue
            if i == j:
                bins = np.logspace(np.log10(xs.min()), np.log10(xs.max()), 24) if logj else 24
                ax.hist(xs, bins=bins, color="#8c8c8c", edgecolor="white", linewidth=0.5)
                ax.set_yticks([])
                ax.spines["left"].set_visible(False)
            else:
                ax.scatter(xs, ys, s=9, color="#444444", alpha=0.55, edgecolors="none")
                if logi:
                    ax.set_yscale("log")
            if logj:
                ax.set_xscale("log")
            if i == n - 1:
                ax.set_xlabel(lj)
            else:
                ax.tick_params(labelbottom=False)
            if j == 0 and i > 0:
                ax.set_ylabel(li)
            elif j > 0:
                ax.tick_params(labelleft=False)
    axes[0, 0].set_ylabel("designs")
    fig.suptitle(f"Flow and blood parameter coverage of the {len(des)} corpus designs", x=0.01, ha="left", fontsize=11)
    footnote(fig, "Each design is run as V1, V2 and V4 and is drawn once. " + NOTE_2D + ".")
    save(fig, "fig05_parameter_coverage")


if __name__ == "__main__":
    main()
