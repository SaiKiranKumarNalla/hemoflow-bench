"""fig10: wall time per run vs mesh cells of the legacy 2D OpenFOAM runs (G2-G7).  No 3D timing exists."""
import os
import json

from style import *

LEG = Path(os.environ.get("HEMOFLOW_PRIVATE_ROOT", "/nonexistent")) / "data/corpus_v1_legacy/manifest.jsonl"
FAMS = [f"G{i}" for i in range(2, 8)]
COL = [OI["vermillion"], OI["purple"], OI["sky"], "#B8860B", "#222222", "#8c8c8c"]


def main():
    if not LEG.exists():
        print("skip: set HEMOFLOW_PRIVATE_ROOT to the private data repo to rebuild this figure"); return
    latest = {}
    for line in LEG.read_text().splitlines():
        r = json.loads(line)
        if r["run_id"].startswith("M1_") and r["status"] == "ok":
            latest[r["run_id"]] = r
    rows = list(latest.values())
    fig, ax = plt.subplots(figsize=(7.4, 4.8), layout="constrained")
    allx, ally = [], []
    for f, c in zip(FAMS, COL):
        rr = [r for r in rows if r["family"] == f and r["params"].get("wall_seconds") and r["params"].get("n_cells")]
        x = [r["params"]["n_cells"] for r in rr]; y = [r["params"]["wall_seconds"] for r in rr]
        allx += x; ally += y
        ax.scatter(x, y, s=14, color=c, alpha=0.7, edgecolors="none", label=f)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("mesh cells"); ax.set_ylabel("wall time per run (s)")
    ax.set_title("Cost of one 2D OpenFOAM run (legacy corpus, G2–G7)")
    ax.legend(ncol=3, title="family", title_fontsize=8.5)
    med = float(np.median(ally))
    ax.axhline(med, color=GREY, lw=0.8, ls=":")
    ax.text(ax.get_xlim()[1], med, f"median {med:.0f} s ", ha="right", va="bottom", fontsize=8.5, color=GREY)
    footnote(fig, f"{len(ally)} converged legacy runs. No 3D timings were measured. 2D channel-width plane.")
    save(fig, "fig10_data_scaling")
    print("median", med, "n", len(ally))


if __name__ == "__main__":
    main()
