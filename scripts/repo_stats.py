"""Build README statistics and figures from the corpus index (site/data/index.json).

Usage: python scripts/repo_stats.py   -> docs/figures/stats_corpus.png, docs/figures/stats.json
"""
from __future__ import annotations

import collections
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
INDEX = ROOT / "site" / "data" / "index.json"
OUT = ROOT / "docs" / "figures"
# fixed categorical order, colour-blind-safe (Okabe–Ito), same colour = same variant everywhere
COLORS = {"V1": "#0072B2", "V2": "#E69F00", "V4": "#009E73"}
LABELS = {"V1": "V1 Newtonian", "V2": "V2 Bird–Carreau", "V4": "V4 two-phase Euler–Euler"}


def load():
    d = json.loads(INDEX.read_text())
    rows = [dict(r, family=fam) for fam, rs in d["runs"].items() for r in rs]
    return d, rows


def main() -> None:
    d, rows = load()
    fams = sorted({r["family"] for r in rows}, key=lambda f: int(f[1:]))
    var = [v for v in ("V1", "V2", "V4") if any(r["variant"] == v for r in rows)]
    cnt = collections.Counter((r["family"], r["variant"]) for r in rows)
    ok = sum(r.get("status") == "ok" for r in rows)

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw={"width_ratios": [1.6, 1, 1]})
    bottom = np.zeros(len(fams))
    for v in var:
        y = np.array([cnt[(f, v)] for f in fams])
        ax[0].bar(fams, y, bottom=bottom, color=COLORS[v], label=LABELS[v], edgecolor="white", linewidth=1.5)
        bottom += y
    ax[0].set_title(f"{len(rows):,} runs across {len(fams)} geometry families", loc="left")
    ax[0].set_ylabel("runs")
    ax[0].legend(frameon=False, fontsize=9)
    seen = {}
    for r in rows:  # paired corpus: V1/V2/V4 share one design point -> plot each design once
        if r.get("Re") and r.get("phi_in") is not None:
            seen[(r["family"], round(r["Re"], 6), round(r["phi_in"], 6))] = r
    des = list(seen.values())
    ax[1].scatter([r["phi_in"] for r in des], [r["Re"] for r in des], s=12, alpha=0.7, color="#0072B2",
                  edgecolors="none")
    ax[1].set_title(f"Design coverage ({len(des)} designs, each run as V1/V2/V4)", loc="left", fontsize=11)
    ax[1].set_yscale("log")
    ax[1].set_xlabel("inlet haematocrit φ")
    ax[1].set_ylabel("Re")
    ax[1].set_title("Design coverage", loc="left")
    tau = [r["tau_w_Pa"] for r in rows if r.get("tau_w_Pa")]
    ax[2].hist(tau, bins=np.logspace(np.log10(min(tau)), np.log10(max(tau)), 25), color="#555", edgecolor="white")
    ax[2].axvspan(30, 60, color="#009E73", alpha=0.15, label="30–60 Pa window")
    ax[2].set_xscale("log")
    ax[2].set_xlabel("nominal wall shear stress τ_w (Pa)")
    ax[2].set_ylabel("runs")
    ax[2].set_title("Shear-stress range", loc="left")
    ax[2].legend(frameon=False, fontsize=9)
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    plt.close(fig)
    import sys
    sys.path.insert(0, str(ROOT / "scripts" / "figures"))
    import fig_stats_corpus  # the documentation-style version of the figure (scripts/figures/)
    fig_stats_corpus.main()

    stats = {
        "runs_total": len(rows), "runs_ok": ok, "families": len(fams), "designs": len(des),
        "runs_per_variant": {v: sum(r["variant"] == v for r in rows) for v in var},
        "re_range": [min(r["Re"] for r in rows if r.get("Re")), max(r["Re"] for r in rows if r.get("Re"))],
        "phi_range": [min(r["phi_in"] for r in rows if r.get("phi_in") is not None),
                      max(r["phi_in"] for r in rows if r.get("phi_in") is not None)],
        "tau_w_pa_range": [min(tau), max(tau)],
    }
    (OUT / "stats.json").write_text(json.dumps(stats, indent=1))
    print(json.dumps(stats, indent=1))


if __name__ == "__main__":
    main()
