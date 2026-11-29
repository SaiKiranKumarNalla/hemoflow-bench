import os
"""fig06: Roache grid-convergence index (3 mesh levels, r = 1.5) from the legacy GCI study (legacy 2D G2-G6)."""
from style import *

SRC = Path(os.environ.get("HEMOFLOW_PRIVATE_ROOT", "/nonexistent")) / "cfd/openfoam/gci_summary.md"
FALLBACK = ROOT / "cfd" / "openfoam" / "gci_summary.md"
METRICS = [("Δp*", 2.0, "pressure drop Δp*"), ("x_r/h₁", 2.0, "reattachment length x_r / h₁"),
           ("f_window", 5.0, "window fraction f_window")]


def load():
    path = FALLBACK if FALLBACK.exists() else SRC
    rows = []
    for line in path.read_text().splitlines():
        if line.startswith("| GCI_"):
            p = [v.strip() for v in line.strip("|").split("|")]
            num = lambda s: float(s) if s not in ("-", "") else None
            rows.append({"case": p[0].replace("GCI_", ""), "metric": p[3], "g01": num(p[8]), "g12": num(p[9])})
    return rows


def main():
    if not (FALLBACK.exists() or SRC.exists()):
        print("skip: gci_summary.md not found (set HEMOFLOW_PRIVATE_ROOT)"); return
    rows = load()
    cases = list(dict.fromkeys(r["case"] for r in rows))
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.6), sharey=True, layout="constrained")
    for ax, (m, thr, title) in zip(axes, METRICS):
        rr = {r["case"]: r for r in rows if r["metric"] == m}
        y = np.arange(len(cases))
        ax.axvspan(0, thr, color="#009E73", alpha=0.10, lw=0)
        ax.axvline(thr, color="#009E73", lw=0.9, ls="--")
        for k, c in enumerate(cases):
            r = rr.get(c)
            if not r:
                continue
            if r["g01"] is not None:
                ax.scatter(r["g01"], k, s=34, facecolor="white", edgecolor="#444444", lw=1.0, zorder=3)
            if r["g12"] is not None:
                ax.scatter(r["g12"], k, s=34, color="#222222", zorder=4)
            if r["g01"] is not None and r["g12"] is not None:
                ax.plot([r["g01"], r["g12"]], [k, k], color="#bbbbbb", lw=0.8, zorder=2)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("GCI (%)")
        ax.text(thr, -0.9, f" gate {thr:g} %", color="#007a5a", fontsize=8, va="center")
        ax.set_ylim(len(cases) - 0.4, -1.3)
        if ax is axes[0]:
            ax.set_yticks(y, [c.replace("_", " ") for c in cases])
    from matplotlib.lines import Line2D
    axes[2].legend(handles=[Line2D([], [], ls="", marker="o", mfc="white", mec="#444", label="fine pair L0→L1"),
                            Line2D([], [], ls="", marker="o", color="#222", label="fine pair L1→L2 (production mesh)")],
                   loc="lower right", fontsize=8)
    fig.suptitle("Mesh independence (Roache GCI, 3 levels, r = 1.5): legacy 2D families G2–G6, two corner cases each", x=0.01, ha="left", fontsize=11)
    footnote(fig, "Missing points: GCI not defined (non-monotonic or no scalar). inertial = Newtonian Re 25, shearthin = Bird-Carreau corner. 2D channel-width plane.")
    save(fig, "fig06_gci")


if __name__ == "__main__":
    main()
