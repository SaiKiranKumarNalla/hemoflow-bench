"""stats_corpus: corpus overview (runs per family and variant, design coverage, nominal wall shear)."""
import collections

from style import *


def main():
    d = load_index()
    rows = [dict(r, family=f) for f, rs in d["runs"].items() for r in rs]
    fams = sorted({r["family"] for r in rows}, key=fam_key)
    cnt = collections.Counter((r["family"], r["variant"]) for r in rows)
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.0), layout="constrained", gridspec_kw={"width_ratios": [1.7, 1, 1]})
    bottom = np.zeros(len(fams))
    for v in ("V1", "V2", "V4"):
        y = np.array([cnt[(f, v)] for f in fams])
        ax[0].bar(fams, y, bottom=bottom, color=VAR_COLORS[v], label=VAR_LABELS[v], edgecolor="white", linewidth=0.8)
        bottom += y
    ax[0].set_ylabel("runs"); ax[0].set_title(f"{len(rows):,} runs, {len(fams)} families")
    ax[0].set_ylim(0, bottom.max() * 1.28)
    ax[0].legend(ncol=1, loc="upper left", fontsize=8.5)
    seen = {}
    for r in rows:
        if r.get("Re") and r.get("phi_in") is not None:
            seen[(r["family"], round(r["Re"], 6), round(r["phi_in"], 6))] = r
    des = list(seen.values())
    ax[1].scatter([r["phi_in"] for r in des], [r["Re"] for r in des], s=9, color="#444444", alpha=0.55, edgecolors="none")
    ax[1].set_yscale("log"); ax[1].set_xlabel("inlet haematocrit φ"); ax[1].set_ylabel("Re")
    ax[1].set_title(f"Design coverage ({len(des)} designs)")
    tau = [r["tau_w_Pa"] for r in rows if r.get("tau_w_Pa")]
    bins = np.logspace(np.log10(min(tau)), np.log10(max(tau)), 25)
    ax[2].axvspan(30, 60, color="#009E73", alpha=0.14, lw=0)
    ax[2].hist(tau, bins=bins, color="#8c8c8c", edgecolor="white", linewidth=0.5)
    ax[2].set_xscale("log"); ax[2].set_xlabel("nominal wall shear τ_w (Pa)"); ax[2].set_ylabel("runs")
    ax[2].set_title("Shear range"); ax[2].text(42, ax[2].get_ylim()[1] * 0.97, "30–60 Pa\nwindow", ha="center", va="top", fontsize=8.5, color="#007a5a")
    footnote(fig, NOTE_2D + ". Designs are run as V1/V2/V4 (paired).")
    save(fig, "stats_corpus")


if __name__ == "__main__":
    main()
