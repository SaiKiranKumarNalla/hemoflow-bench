"""fig07: Karino-Goldsmith tube reattachment length, legacy OpenFOAM vs Wu 2015 (values from docs/validation.md)."""
from style import *

RE = [12.2, 37.8]
TARGET = [1.5232, 4.7351]   # Wu et al. 2015 Fig. 3 (verified-primary, docs/validation.md)
OURS = [1.5386, 4.6615]     # legacy 2D axisymmetric OpenFOAM run, level-2 mesh


def main():
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.9), layout="constrained", gridspec_kw={"width_ratios": [1.5, 1]})
    a.plot(RE, TARGET, "-o", color="#444444", label="Wu et al. 2015 (target)", ms=6)
    a.plot(RE, OURS, "o", color=VAR_COLORS["V1"], mfc="white", mew=1.6, ms=9, ls="none", label="this work (V1, axisymmetric OpenFOAM)")
    a.set_xlabel("Re (diameter based)"); a.set_ylabel("reattachment length x_r / d₁")
    a.set_xlim(8, 42); a.set_ylim(0, 5.5)
    a.set_title("Karino–Goldsmith tube, d₁ = 151 µm, E = 3.34")
    a.legend(loc="upper left")
    dev = [(o - t) / t * 100 for o, t in zip(OURS, TARGET)]
    for r, t, d in zip(RE, TARGET, dev):
        a.annotate(f"{d:+.2f} %", (r, t), xytext=(0, -20), textcoords="offset points", ha="center", fontsize=9, color=VAR_COLORS["V1"])
    b.bar([f"Re {r}" for r in RE], [abs(d) for d in dev], color=VAR_COLORS["V1"], width=0.5)
    b.axhline(15, color=OI["vermillion"], ls="--", lw=1)
    b.text(1.45, 15.4, "acceptance gate 15 %", ha="right", va="bottom", fontsize=8.5, color=OI["vermillion"])
    b.set_ylim(0, 18); b.set_ylabel("|deviation| (%)"); b.set_title("Deviation from target")
    for i, d in enumerate(dev):
        b.text(i, abs(d) + 0.4, f"{abs(d):.2f} %", ha="center", fontsize=9)
    footnote(fig, "Axisymmetric (meridional-plane) validation case, single phase; 2 runs, 28 008 cells each. Source values: docs/validation.md.")
    save(fig, "fig07_validation_kg")


if __name__ == "__main__":
    main()
