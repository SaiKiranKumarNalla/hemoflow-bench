# Blood rheology and the patient blood vector

Synthetic patient blood vector, rheology laws (Carreau–Yasuda, Quemada), clinical haematocrit ranges, φ-dependent viscosity and carrier fluids. Reorganised from the former `2-theory.md` (Blood models; Haematocrit ↔ rheology).

---

## Blood models


### Patient blood vector (input)
| Symbol | Meaning | Typical range | Used for |
|---|---|---|---|
| Hct (φ) | Haematocrit | 0.20–0.50 (device suspensions may be lower) | Mixture volume fraction, viscosity |
| μp | Plasma viscosity | ~1.1–1.6 mPa·s | Plasma (Newtonian) phase |
| Alb | Albumin | `TODO: range + effect from 2025 follow-up` | Loading-rate correction |
| EI | RBC elongation index (ektacytometry) | `TODO: source` | Scales pore-opening and hemolysis thresholds |
| MCV | Mean cell volume | ~80–100 fL | RBC radius a in migration model |
| Fib | Fibrinogen (optional) | `TODO` | Aggregation / low-shear viscosity |

All patient vectors are **synthetic**, sampled from published ranges. No real patient data.

### Rheology (choose one per study; record in DECISIONS.md)
- **Carreau–Yasuda:** μ(γ̇) = μ∞ + (μ0 − μ∞)[1 + (λγ̇)^a]^((n−1)/a).
  Common whole-blood Carreau fit (a = 2): μ0 = 0.056 Pa·s, μ∞ = 0.00345 Pa·s, λ = 3.313 s, n = 0.3568
  (Cho & Kensey 1991 — `TODO: verify values against the original paper`). Fixed Hct ≈ 0.45, so it must be made
  Hct-dependent for patient inputs.
- **Quemada (Hct-aware, preferred for patient inputs):** μ = μp (1 − ½ k φ)^−2,
  k(γ̇) = (k0 + k∞ (γ̇/γc)^½) / (1 + (γ̇/γc)^½), with k0, k∞, γc fitted vs φ. `TODO: source the fits.`

### Haematocrit transport with shear-induced migration (Phillips et al. 1992)
∂φ/∂t + u·∇φ = −∇·N, with
N = −Kc a² φ ∇(γ̇ φ) − Kμ a² φ² γ̇ ∇(ln μ), Kc ≈ 0.41, Kμ ≈ 0.62 (`TODO: verify constants`).
Produces the cell-free layer and the tubular pinch ring.

### Damage and encapsulation
- **Hemolysis (power law):** HI(%) = C τ^α t^β (Giersiepen et al. 1990: C = 3.62e-5, α = 2.416, β = 0.785;
  `TODO: verify`). Accumulate along RBC paths (MC-1) or as a transported scalar.
- **Encapsulation index I:** Piergiovanni 2020, Eq. 1. `TODO: transcribe exactly; do not approximate.`
- **Shear window:** 30–60 Pa (2023 project, from literature) — scale with EI once calibrated (L3).

---
---

## Haematocrit ↔ rheology: clinical ranges, φ-dependent whole-blood viscosity, carrier fluids


Written 2026-11-24. Labels follow [validation](../validation.md):
`verified` = the original full text (or its PDF/HTML) was read and the number seen there; `secondary` = a paper we
read states it and cites a source we did not read; `abstract` = abstract only; `derived` = computed here from
`verified` inputs by code in this repo (the formula is ours, the inputs are sourced); `TODO` = no source yet.

Purpose: give the paired corpus (V1 `N`, V2 `GN`) a defensible μ_eff(φ) and a φ-dependent shear-thinning law, and
fix the carrier-fluid viscosity as a run parameter (CORPUS_PLAN §6.3, [validation](../validation.md) A4/A13/A14).

### 1. Clinical haematocrit φ (volume fraction, L/L)

| Quantity | Value | Label | Source (read) |
|---|---|---|---|
| Normal range, men | 0.40–0.50 | verified | Northrop-Clewes & Thurnham, *J Blood Med* 2013;4:11–22, §"Hematocrit or packed cell volume", PMC3610441 |
| Normal range, women | 0.36–0.46 | verified | same |
| Reference mean, men 18–45 y | 0.445 (WHO mean; mean − 2 SD = 0.39) | verified as quoted | same paragraph (WHO value quoted there → the WHO source itself is `secondary`) |
| Reference mean, women 18–45 y | 0.400 (mean − 2 SD = 0.34) | verified as quoted | same |
| Anaemia (operational) | φ below the sex-specific reference range (< 0.40 men, < 0.36 women); WHO −2 SD anchors 0.39 / 0.34 | verified ranges; "below range = anaemia" is that paper's framing | same |
| Polycythaemia (WHO 2016 PV major criterion) | φ > 0.49 (men), φ > 0.48 (women) | verified | Waggoner, *J Adv Pract Oncol* 2023;14(5), Table 1 "2016 WHO criteria", PMC10414534 |
| Same thresholds, independent statement | Hct 49 % men / 48 % women | verified | *Ther Clin Risk Manag* 2021, doi:10.2147/TCRM.S213020, PMC7981161 |
| PV treatment target | φ < 0.45 | verified | same (RESPONSE-2 endpoint) |
| Absolute erythrocytosis anchor values | 55.5 % (men), 49.5 % (women) | verified as printed | PMC10414534 Table 1 note b |

**Pinned clinical designs for the corpus (our choice, derived from the thresholds above):**
anaemic **φ = 0.30** (below both reference ranges), normal **φ = 0.445** (male reference mean), polycythaemic
**φ = 0.55** (above the 0.49/0.48 thresholds and equal to the round "55 %" used as an erythrocytosis anchor).
`TODO: source` for a *population mean* of anaemic / polycythaemic patients — no primary series was found.

### 2. φ-dependent whole-blood viscosity: the Quemada law

The form and coefficients below are printed in a peer-reviewed open-access paper that compares rheological models
of human blood; the Quemada originals (Quemada 1976/1977) are paywalled and were **not** read.

Formula (as printed, eq. 4 of the source), with H = haematocrit and γ̇ the shear rate:

    η(γ̇, H) = η_p · [ 1 − ½ · (k0 + k∞·√(γ̇/γ_c)) / (1 + √(γ̇/γ_c)) · H ]^(−2)

| Quantity | Value | Label | Source |
|---|---|---|---|
| k0 | 4.33 | verified | Mimouni, *Open J Biophys* 2016;6:29–33, §3.1.3, doi:10.4236/ojbiphy.2016.62004 |
| k∞ | 2.07 | verified | same |
| γ_c | 1.88 s⁻¹ | verified | same |
| η_p used in the fit | 1.2 × 10⁻³ Pa·s | verified | same |
| Hct of the fitted data | H = 0.45 (single healthy donor) | verified | same §3.2 |
| Temperature | **not stated in the paper** | — | **FLAG** |

Limits used by our V1/V2 parameters (derived from the verified coefficients):

- high shear (γ̇ ≫ γ_c): μ∞(φ) = μ_p (1 − ½ k∞ φ)^(−2)
- at finite reference shear γ̇_ref: μ_eff(φ, γ̇_ref) from the full law above

**Validity guard (found while implementing):** the bracket must stay positive, ½·k(γ̇)·φ < 1. With k0 = 4.33 the
*zero-shear* limit is singular above φ ≈ 0.46, so the law must be evaluated at a finite shear rate for
φ ∈ [0.5, 0.6] — at γ̇ ≥ 100 s⁻¹ the bracket is positive up to φ = 0.6 (checked numerically). Code raises rather
than returning a negative viscosity.

**Cross-check against measured blood (abstract only):** Rosenson, McCormick & Uretz, *Clin Chem* 1996;42:1189–1195
report, at 37 °C for healthy adults, 3.26 ± 0.43 mPa·s at 100 s⁻¹, 4.37 ± 0.60 at 50 s⁻¹, 5.46 ± 0.84 at 1 s⁻¹
(`abstract`). Evaluating the Quemada law at H = 0.45, μ_p = 1.2 mPa·s (`campaign/blood_rheology.py`, T7):

| γ̇ (s⁻¹) | Quemada model (mPa·s) | measured (mPa·s) | model / measured |
|---|---|---|---|
| 100 | 5.37 | 3.26 | 1.65 |
| 50 | 5.88 | 4.37 | 1.35 |
| 1 | 20.80 | 5.46 | 3.81 |

So the shape is right (monotone thinning, right order of magnitude in the 50–100 s⁻¹ band that dominates these
devices) but the single-donor fit **overestimates** the population mean by 35–65 % at 50–100 s⁻¹ and by ~4× at
1 s⁻¹, where the Quemada form keeps thinning too slowly. Consequence for the corpus: μ_eff all levels scale with
this law, so V1/V2 absolute viscosities are ~1.4–1.7× high in the device band; the *ratio* μ_eff(φ)/μ_c, which is
what separates the haematocrit levels, is much less sensitive. **FLAG for the article; a Chien- or Brooks-based
φ-dependent Carreau fit would be preferred as soon as a readable source exists.**

Alternative φ-dependent law (for a robustness check, not used): Krieger–Dougherty μ = μ0(1 − φ/φ_m)^(−α φ_m) with
φ_m = 1.0, α φ_m = 1.3047, μ0 ≈ 1.19 (unit printed only as a number, apparently mPa·s), fitted to Pirofsky
haematocrit–viscosity data, R² = 0.9176 — Kang, *Biosensors* 2026;16(4):216, §3.1 and Fig. 2(A ii), verified as
printed. The ambiguous μ0 unit is why this is a check and not the corpus law.

### 3. φ-dependent Carreau(–Yasuda) fit — **GAP, and what we do instead**

**No readable publication prints μ0(φ), μ∞(φ), λ(φ), n(φ), a(φ) for whole blood.** What exists:
a 2026 preprint documents the *method* (per-Hct fits at 25/65/95 %, PCHIP interpolation in log space, 45 % held out)
but prints no numbers (arXiv:2606.19870, `preprint`), and a paywalled *J Biomech Eng* table titled "Carreau model
parameters with different hematocrits" was seen only as a caption and must not be used unread.

What *is* verified is Sezer 2026's mixture Carreau–Yasuda choice: Jung et al. kinetics with **λ = 0.110 s**,
m(α)/n(α) polynomials split at γ̇ = 6 s⁻¹ (Sezer et al., *Micromachines* 17(3):316, 2026, Eqs. 5–11, verified;
[literature](../literature.md) row 1). Their m(α), n(α) coefficient values are figures/equations we did not read out.

**Corpus construction (derived, FLAG):** V2 `GN` uses a BirdCarreau law whose *levels* come from the verified Quemada
law and whose *time constant* is the verified λ:

| Parameter | How |
|---|---|
| μ∞(φ) | Quemada high-shear limit μ_c (1 − ½ k∞ φ)^(−2) |
| λ | 0.110 s (Jung et al. via Sezer 2026) |
| a | 2 (Carreau–Yasuda exponent used throughout the corpus, `TODO: verify` — Cho & Kensey 1991 is the usual citation) |
| μ0(φ), n(φ) | least-squares fit of the BirdCarreau curve to the Quemada law over γ̇ ∈ [10, 10⁴] s⁻¹ at that φ |

Every record stores the fit residual (`carreau_fit_max_rel_err`), so a reader can see how well V2 approximates the
verified law. This is **our construction, not a published fit** — the article must say so.

### 4. Carrier-fluid viscosity μ_carrier (a run parameter, not a constant)

| Fluid | μ (mPa·s) | Label | Source |
|---|---|---|---|
| Plasma, as used in Wu 2015 and Sezer 2026 | **0.96** | verified | Wu 2015 §3 ([models](README.md)); Sezer 2026 §2.2 ([literature](../literature.md)) |
| Plasma, ICSH selected-method range at 37 °C | 1.16–1.33 (1.50–1.72 at 25 °C) | secondary | ICSH 1984, *J Clin Pathol* 37:1147–1152, as quoted by ScienceDirect topic page (original blocked) |
| Plasma, healthy adults at 37 °C | 1.39 ± 0.08 (n = 126) | abstract | Rosenson et al. 1996, *Clin Chem* 42:1189–1195 |
| PBS / GASP (PBS + 1 % BSA) buffers | 1.12–1.68 (suspension values, Bernardelli Table 3) | verified | Bernardelli et al. 2025, PMC12006216 Table 3 ([validation](../validation.md) A14) |
| Water, 20 °C / 25 °C | 1.002 / 0.890 | verified | Kestin, Sokolov & Wakeham, *J Phys Chem Ref Data* 1978;7(3):941, Table 1 |
| PBS, PBS+1 % BSA | **no verified measured value** | `TODO: source` | searched, none readable |

Corpus rule (CORPUS_PLAN §6.3): **plasma μ_c = 0.96 mPa·s for φ > 0.1** (the Wu/Sezer convention, so the corpus stays
comparable to the validation cases), and a **buffer sampled in 1.1–1.7 mPa·s for φ ≤ 0.1** (device regime, Bernardelli
Table 3). μ_ref of a run is its own μ_carrier; the four variants of a design therefore share Re.

### 5. Open items (FLAG)

1. Temperature: the Quemada coefficients have no stated temperature (`verified` numbers, unknown T). The corpus is
   isothermal and non-dimensional, so this only affects the *dimensional* μ_eff used to build Re.
2. k0, k∞, γ_c are fitted at H = 0.45; using them at φ = 0.01–0.60 is an extrapolation of the *same* law, not a new
   fit. No Hct-dependent k0/k∞/γ_c set could be read out (Roman-type polynomial fits appear only as figures).
3. No published φ-dependent Carreau fit (§3) → V2 is our construction.
4. Buffer viscosity range is taken from measured *suspension* viscosities, not from a PBS/BSA rheology measurement.
5. Population means for anaemic/polycythaemic Hct are `TODO`.
