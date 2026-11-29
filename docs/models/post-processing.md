# Post-processing metrics

Shear-stress field, shear windows, time-aware dose, hemolysis index and the encapsulation index — computed per run from stored fields. Reorganised from the former `2-theory.md` (§3 and authoritative §4).

---

### 3 · Post-processing metrics (same for all models; window and dose are computed per run)

**Shear-stress field:** $\tau^* = \mu_r(\dot\gamma^*)\,\dot\gamma^*$ from the solved field.

**Shear windows (screening statistics).** The 2023 window $[\tau_{lo}, \tau_{hi}] = [30, 60]$ Pa maps to
star units per run as $\tau^*_{lo,hi} = [30,60]\,h_1/(\mu_\infty U)$ (≈ [1.74, 3.48] at the 2023 scale).
Candidate variants from the assumption register ([validation](../validation.md)): W1 = 30–60 Pa, W2 = 15–45 Pa (Amar 2026
thresholds, `secondary`), W3 = 1–7 Pa physiological wall shear (negative control). The flux-weighted window
fraction is

$$f_{window} = \frac{\int_{\tau^*_{lo} \le \tau^* \le \tau^*_{hi}} \phi\, u_n\, dA}{\int \phi\, u_n\, dA}$$

(φ uniform cancels in M1 → fraction of the flow rate; in multiphase models weight by the RBC flux φ·w).

**Time-aware dose (decision criterion).** Pore opening needs *time* above a threshold, so one-sided gates
are also computed along RBC paths: exposure $t^*_{pore}$ above $\tau^*_{lo}$ (15 or 30 Pa), loaded fraction
$f_{load}$, and excess dose $J^* = \int \max(0, \tau^* - \tau^*_{lo})\, dt^*$. A per-design effective upper
bound $\tau_{hi,eff}$ is derived from $HI(\tau, t_{exp}) = HI_{lim}$ instead of assuming a static cap
(`HI_{lim}` `TODO: source`).

**Lagrangian exposure:** along a streamline / particle path, $t_{exp} = \int ds/|u|$ over the part of the
path inside the window.

**Hemolysis index (dose × time).** Giersiepen power law (constants `secondary`, [validation](../validation.md) row 6):

$$HI(\%) = C\,\tau^{\alpha}\, t^{\beta}, \qquad C = 3.62\times10^{-5},\ \alpha = 2.416,\ \beta = 0.785$$

($C = 3.62\times10^{-7}$ if HI is a fraction; τ in Pa, t in s; fit range τ = 120–535 Pa, t = 14–700 ms —
an extrapolation flag for our 0.18 s transits). Eulerian form (Garon & Farinas 2004, `secondary`): transport
the linearised damage $D_I = HI^{1/\beta}$,

$$u \cdot \nabla D_I = (C\,\tau^{\alpha})^{1/\beta}, \qquad
HI = C\, (\mu_c U/h_1)^{\alpha} (h_1/U)^{\beta}\,(D_I^*)^\beta .$$

Sanity checks (from [validation](../validation.md)): Bernardelli's 49.7 Pa × 0.18 s gives HI ≈ 0.12 %; 45 Pa reaches 0.5 %
only after ≈ 1.5 s ($t \propto \tau^{-3.08}$); at fixed geometry $HI \propto U^{\alpha-\beta} = U^{1.63}$
(Newtonian) — a falsifiable corpus check.

**Encapsulation index (2023 Eq. 1, with caveats).** As defined by Piergiovanni et al. 2020 (Eq. 1), transcribed
in the Nalla & Gereige 2023 report (p. 3):

$$I_{encap} = \frac{v \cdot \tau \cdot \phi}{v_{max} \cdot \tau_{max} \cdot \phi_{max}}.$$

Caveats ([models](README.md) §4.5, [9-decisions](../decisions.md)): (i) whether $v = |u|$; (ii) whether the maxima are per-case
or fixed references — if per-case, $I$ ranks only within one case and cannot compare geometries, so the
surrogate targets are the τ-statistics above unless fixed reference maxima are stated. Provisional decision:
maxima taken on the developed inlet channel, where the Poiseuille peak is exactly $2/(3\sqrt3) \approx 0.385$,
matching the 2023 range $0.2 < I < 0.4$. `TODO: verify against Piergiovanni 2020`.
---

### 4. Derived quantities (post-processing; same for all models)

#### 4.1 Shear stress field
τ(x) = μ(γ̇) γ̇ — computed from the solved field (OpenFOAM `wallShearStress` for walls; a `codedFunctionObject`
or Python post-processing for the interior).

#### 4.2 Exposure time along a streamline / RBC path
t_exp = ∫ ds / |u| over the part of the path where τ is inside the shear window [τ_lo, τ_hi] = [30, 60] Pa
(2023 project). Paths from streamline tracing (M1, M2) or particle tracks (M3).

#### 4.3 Order of magnitude check (G1, Newtonian)
Plane channel: τ_wall = 6 μ U_mean / H. With μ = 3.5 mPa·s, U_mean = 0.25 m/s, H = 50 µm: τ_wall ≈ 105 Pa,
γ̇_wall ≈ 3·10⁴ s⁻¹. Circular tube (the 2023 geometry): τ_wall = 8 μ U_mean / D ≈ 140 Pa for D = 50 µm.
Either way the wall exceeds the 30–60 Pa window.

In fully developed flow the momentum balance gives τ linear from 0 at the centre to τ_wall at the wall, **for any
generalized-Newtonian μ(γ̇)** (τ = G·|y − H/2| in the channel, τ = τ_wall·r/R in the tube). So the window sits at
|y − H/2|/(H/2) (or r/R) between 30/τ_wall and 60/τ_wall. In G1 the rheology changes τ(y) only through G at fixed Q.

The 2023 optimum at ≈ 0.56–0.6R is **not** evidence about the window or the velocity: with φ uniform, Eq. 1 gives
I ∝ v·τ ∝ (1 − r²)·r, which peaks at r = R/√3 ≈ 0.577R at any flow rate.

#### 4.4 Hemolysis (power law)
```
HI(%) = C · τ^α · t^β,   C = 3.62e-5, α = 2.416, β = 0.785   (Giersiepen et al. 1990, `TODO: verify`)
```
Accumulated along paths (Lagrangian) or, in Eulerian form, via a transported linear damage variable
D_I = HI^(1/β): u·∇D_I = (C τ^α)^(1/β) (Garon & Farinas 2004 form — `TODO: source/verify`).
Units: HI in **%**, τ in Pa, t in s. If HI is used as a fraction, C = 3.62e-7.

#### 4.5 Encapsulation index I
```
I_encap = (v · τ · φ) / (v_max · τ_max · φ_max)        (Eq. 1)
```
Source: Eq. 1 of Piergiovanni et al. 2020 as reproduced in `knowledge/papers/pdf/nalla-gereige-2023-report.pdf`, p. 3
(image). `TODO: verify against Piergiovanni 2020`: (i) is v = |u|? (ii) are the maxima taken per case (over that
cross-section/domain) or fixed reference values? If per case, I is relative within one case and **cannot rank
different geometries or flow rates** — the surrogate must then use fixed reference maxima (state them) or the
τ-statistics. Until resolved, the surrogate targets are τ-statistics (frac_window, mean t_exp, HI), not I.
