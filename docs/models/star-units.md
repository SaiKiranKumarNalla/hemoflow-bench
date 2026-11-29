# Star units and dimensionless groups

Scales, dimensionless groups and the nondimensional form of the governing equations. Reorganised from the former handbook chapter `2-theory.md` (§1, tutor-mode section, authoritative §1/§3).

---

### 1 · Scales and dimensionless groups

Scales: length $h_1$ (inlet height), velocity $U \equiv U_{\mathrm{mean}} = Q/A$ (a syringe pump sets $Q$;
owner decision 2026-11-24), time $h_1/U$, stress/pressure $\mu_{\mathrm{ref}} U/h_1$ with
$\mu_{\mathrm{ref}} = \mu_\infty$ (high-shear plateau), viscosity $\mu_\infty$, density $\rho$ (set to 1).
Starred quantities: $x^* = x/h_1$, $u^* = u/U$, $p^* = p h_1/(\mu_\infty U)$, $\dot\gamma^* = \dot\gamma h_1/U$,
$\tau^* = \tau h_1/(\mu_\infty U)$.

Physical scale of the reference device (2023 work): $h_1 = 50\,\mu\mathrm{m}$, $U = 0.25\,\mathrm{m/s}$,
$\rho = 1060\,\mathrm{kg/m^3}$, $\mu_\infty = 3.45\,\mathrm{mPa\cdot s}$ ⇒ $\tau_{\mathrm{ref}} \approx
17.25\,\mathrm{Pa}$, $\mathrm{Re} \approx 3.8$, $\mathrm{Cu} \approx 1.7\times10^4$. For a Carreau run the
consistent dimensional mapping is $h = \sqrt{\mathrm{Re}\,\mu_\infty \lambda/(\rho\,\mathrm{Cu})}$,
$U = \sqrt{\mathrm{Re}\,\mu_\infty\,\mathrm{Cu}/(\rho\lambda)}$, $\tau_{\mathrm{ref}} = \mu_\infty\mathrm{Cu}/\lambda$
(decision "consistent dimensional mapping", [9-decisions](../decisions.md)).

| Group | Definition | Meaning | Reference value |
|---|---|---|---|
| $\mathrm{Re}$ | $\rho U h_1/\mu_\infty$ | inertia / viscous | 3.79–3.84 at the 2023 scale (plane channel, $H = 50\,\mu$m) |
| $\mathrm{Cu}$ | $\lambda U/h_1$ | fluid relaxation / flow time | $\approx 1.7\times10^4$ at the 2023 scale ($\lambda = 3.313$ s, `secondary`, Cho & Kensey 1991) |
| $\beta$ | $\mu_0/\mu_\infty$ | shear-thinning strength | $\approx 16.2$ for the Cho & Kensey fit (`secondary`) |
| $n$, $a$ | Carreau exponents | shape of the thinning curve | $n = 0.3568$, $a = 2$ (`secondary`) |
| $\phi$ | haematocrit | RBC volume fraction (M2/M2b/M3) | 0.20–0.50 whole blood; devices run 0.01–0.10 (`verified`, Bernardelli 2025 Table 2 / Table 3) |
| $a/h_1$ | RBC radius / channel | confinement | $\approx 0.056$ at $h_1 = 50\,\mu$m, MCV 90 fL |
| $\mathrm{Ca}_{cell}$ | $\mu_p \dot\gamma a / G_s$ | viscous stress / membrane shear modulus | $G_s$ `TODO: source` |
| $\mathrm{Pe}$ | $U h_1/D_c$ | advection / drug diffusion | $D_c$ (FITC-dextran 40 kDa) `TODO: source` |

Note: a VOF/interface-tension formulation is **not** used — an RBC suspension has no sharp fluid–fluid
interface; deformability enters through $\mathrm{Ca}_{cell}$, not a surface tension
([models](README.md) §3.3 correction).
---

## Nondimensionalization + multiphase math model (tutor mode)


> **Superseded 2026-11-24 by the authoritative model section below.** The scales (§1) still hold; the VOF/interFoam
> multiphase model and the Ca ≈ 88 interpretation below are wrong for blood — see 11 §3.3.

Goal: write the governing equations **without units**, so one simulation covers a whole family of
physical cases (this is what makes a parameterized surrogate meaningful — same trick as the
parameterized PINN over aspect ratio h in `pinn/`).

### 1. Choose scales (the tutor step most people skip)

Pick scales from the *problem*, not from convenience:

| Quantity | Scale | Why |
|---|---|---|
| length | `H` = channel height (50 µm straight / 100 µm after expansion) | the geometry that sets shear |
| velocity | `Umax` = peak inlet velocity (2023 case: 0.25 m/s) | sets the shear rate γ̇ ~ Umax/H |
| time | `H / Umax` | advective time |
| pressure & stress | `μ Umax / H` (viscous scale) | balances the viscous term |
| viscosity | `μ` = plasma viscosity (~1.2 mPa·s; 2023 used 3.5 mPa·s whole-blood) | — |

Dimensionless variables: `x* = x/H`, `u* = u/Umax`, `t* = t Umax/H`, `p* = p H/(μ Umax)`,
`γ̇* = γ̇ H/Umax`.

### 2. Dimensionless numbers for the 2023 case (compute once, reuse forever)

With H = 50 µm, Umax = 0.25 m/s, μ = 3.5 mPa·s, ρ = 1060 kg/m³, σ ≈ 1e-5 N/m (RBC membrane):

- **Re** = ρ Umax H / μ = 1060·0.25·50e-6 / 3.5e-3 ≈ **3.8** → laminar, inertia small but present (matches the V3 `Re_in = 3.75` in the old FEM validation). This is why Stokes/PINN worked and why OpenFOAM laminar is safe.
- **Ca** (capillary) = μ Umax / σ ≈ 3.5e-3·0.25/1e-5 ≈ **88** → interface barely deforms; cells behave nearly rigid at this scale. Fine for MVP; note it in limitations.
- **We** = ρ Umax² H / σ = Re·Ca ≈ 330.
- **Carreau/Quemada relaxation**: λ* = λ Umax/H (dimensionless relaxation). For blood λ ~ 1–10 s → λ* ~ 5–50: strongly non-Newtonian in the high-shear zone near walls, Newtonian in the core.
- **Hematocrit φ** enters through the Quemada/Carreau relative viscosity μ_r(γ̇*, φ) — already dimensionless.

### 3. Dimensionless governing equations

Single phase (momentum, with viscous pressure scaling):

```
Re (∂u*/∂t* + u*·∇*u*) = -∇*p* + ∇*·(μ_r(γ̇*,φ) (∇*u* + ∇*u*ᵀ)) + (1/We) κ* ∇*α      (only in multiphase)
∇*·u* = 0
```

At Re ≈ 3.8 the left side is small → quasi-Stokes; OpenFOAM still solves the full NS, which is fine.

Multiphase — **two-phase incompressible VOF** (OpenFOAM `interFoam`), phase fraction α ∈ [0,1]
(α=1 cell/RBC phase, α=0 plasma):

```
∂α/∂t* + ∇*·(α u*) = 0                      (advection of the interface; MULES keeps α bounded)
ρ(α) = α ρ_cell + (1-α) ρ_plasma               (one-fluid density/viscosity mixing)
μ(α)  = α μ_cell + (1-α) μ_plasma(γ̇*,φ)
momentum: Re(...) = -∇*p* + ∇*·(μ(α)(∇*u*+∇*u*ᵀ)) + (1/We) κ* ∇*α
```

Surface tension enters as `σ κ ∇α` with κ = -∇·(∇α/|∇α|) the interface curvature; in viscous
scaling it is multiplied by **Ca**, in inertial scaling by **1/We** — same physics, two gauges.

Drug loading (the encapsulation index I): advection–diffusion of a scalar c on the cell phase with a
shear-gated source, e.g. `∂c/∂t* + ∇*·(c u*) = Pe⁻¹ ∇*²c + S(γ̇*, α)` — added in P2 once the flow
field is validated.

### 4. What this buys you

- One OpenFOAM case in `*`-units covers all geometrically similar channels — the campaign is over
  **dimensionless parameters** (h = H/L, expansion ratio, φ, λ*, Ca), not physical units.
- The parameterized PINN already speaks the same language (h is its parameter).
- Validation targets stay physical: reattachment 224 µm at Re_in = 3.75 (2023 COMSOL), max
  encapsulation at 0.56R — compare in `*`-units by multiplying back by H.

### 5. Numerical requirements (from the equations)

- Mesh: Δx* ≈ 1/50 (i.e. Δx = H/50) near walls where γ̇ is largest; graded away from walls.
- Time step (VOF/MULES): CFL = Umax Δt/Δx ≤ 0.5 → Δt* = 0.5 Δx*.
- `interFoam` needs `fvSchemes` with `div(phi,alpha)` MULES + `interfaceCompression`; `fvSolution`
  with PIMPLE nOuterCorrectors ≥ 2.
---

## Mathematical model (authoritative; supersedes the equation parts of 10)


Status: **DRAFT v2, 2026-11-24 — reviewed by the maintainers + the maintainers + the maintainers; fixes applied** (see (internal planning notes)).
Constant labels: `verified: <paper, Table/Eq/p.>` (checked against the original PDF in `knowledge/papers/pdf/`),
`secondary: <citing paper>`, or `TODO: verify` (recalled value, no original in the repo yet).
Rule: every constant has a source from `knowledge/` or is marked `TODO: verify` / `TODO: source`. Nothing invented.

Scope: Stage A (device), 2D first. Three model families, compared on the same geometries:

| ID | Model | RBCs treated as | Solver (OpenFOAM ESI unless noted) | When |
|---|---|---|---|---|
| **M1** | Single-phase non-Newtonian (generalized Newtonian) | part of a shear-thinning fluid | `simpleFoam` + `BirdCarreau` / `Casson` | Wed–Thu (Saturday plan) |
| **M2** | Continuum **multiphase**: mixture (Hct transport + migration) | a continuum volume fraction φ | `driftFluxFoam`-style mixture **or** custom φ-equation (see §5.3) | after Saturday |
| **M2b** | Continuum multiphase: Euler–Euler two-fluid | a second interpenetrating fluid | `multiphaseEulerFoam` | comparison, optional |
| **M3** | **Particulate** (not continuum) | discrete rigid spheres (M3a) or deformable cells (M3b) | `DPMFoam`/`MPPICFoam` (M3a); HemoCell LBM-IBM (M3b, L3) | comparison, later |

---

### 1. Geometry and notation

- **G1 straight channel**: height H, length L (L/H ≤ 20), wall at y = 0 and y = H.
- **G2 sudden expansion**: inlet height h₁ = 50 µm → outlet height h₂ = 100 µm (expansion ratio E = h₂/h₁ = 2), step at x = 0.

| Symbol | Meaning | Unit |
|---|---|---|
| **u** = (u, v) | velocity | m/s |
| p | pressure | Pa |
| ρ | density | kg/m³ |
| μ, ν = μ/ρ | dynamic / kinematic viscosity | Pa·s, m²/s |
| **D** = ½(∇**u** + ∇**u**ᵀ) | strain-rate tensor | 1/s |
| γ̇ = √(2 **D**:**D**) | shear rate (scalar) | 1/s |
| τ = μ(γ̇) γ̇ | scalar shear stress | Pa |
| φ | haematocrit (RBC volume fraction) | – |
| a | RBC equivalent radius, a = (3·MCV / 4π)^(1/3) | m |

Note: OpenFOAM `simpleFoam` works with **kinematic** p/ρ and ν. Always divide by ρ when entering viscosities.
---

### 3. Nondimensionalization (applies to M1–M3)

#### 3.1 Scales (from the problem)
| Quantity | Scale |
|---|---|
| length | H (G1) or h₁ (G2) |
| velocity | **U ≡ U_mean = Q/A** (decision 2026-11-24; a syringe pump sets Q). The 2023 "inlet velocity 0.25 m/s" is treated as the mean: Re 3.37 fits U_mean = 0.25 m/s with μ/ρ ≈ 3.7e-6 m²/s; if 0.25 m/s were u_max, Re ≈ 1.9. Not proven from the deck. |
| time | H/U |
| pressure, stress | μ_ref U / H (viscous scaling, correct at Re ~ 1) |
| viscosity | μ_ref = μ∞ (high-shear plateau) |

x* = x/H, u* = u/U, p* = pH/(μ_ref U), γ̇* = γ̇H/U, μ_r = μ/μ_ref.

#### 3.2 Dimensionless equations (M1)
```
∇*·u* = 0
Re (u*·∇*) u* = −∇*p* + ∇*·[ 2 μ_r(γ̇*) D* ]
μ_r(γ̇*) = μ∞/μ_ref + (μ₀ − μ∞)/μ_ref · [1 + (Cu γ̇*)^a]^((n−1)/a)
```

#### 3.3 Dimensionless groups
| Group | Definition | Meaning | 2023 value (H = 50 µm, U = 0.25 m/s, ρ = 1060, μ = 3.5 mPa·s) |
|---|---|---|---|
| **Re** | ρ U H / μ_ref | inertia / viscous | 3.79 with μ = 3.5 mPa·s (3.84 with μ_ref = μ∞), plane channel, based on H. The 2023 value 3.37 is for a **circular tube**, D = 50 µm, with the COMSOL mixture viscosity — not directly comparable |
| **Cu** (Carreau number) | λ U / H | fluid relaxation time / flow time | 3.313 · 0.25 / 50e-6 ≈ 1.7·10⁴ ⇒ strongly shear-thinned everywhere except γ̇ ≲ 1/λ ≈ 0.3 s⁻¹ |
| μ₀/μ∞ | viscosity ratio | strength of shear thinning | 0.056/0.00345 ≈ 16 |
| n, a | Carreau exponents | shape | 0.3568, 2 |
| **φ** | haematocrit | already dimensionless | 0.20–0.50 |
| a/H | confinement | cell size / channel | a ≈ 2.8 µm (MCV 90 fL) → a/H ≈ 0.056 |
| **Ca_cell** | μ_p γ̇ a / G_s | viscous stress / membrane elasticity (RBC deformation) | G_s = membrane shear modulus `TODO: source (literature ~ µN/m)` |
| **Pe** | U H / D_c | advection / diffusion of drug | D_c for FITC-dextran 40 kDa `TODO: source` |

**Correction to the superseded tutor-mode draft above:** it used a VOF surface tension σ ≈ 1e-5 N/m and concluded
"Ca ≈ 88 → interface barely deforms". That is reversed (large Ca = viscous forces dominate = *large* deformation),
and an RBC suspension has no sharp fluid–fluid interface, so VOF/`interFoam` and σ are **not** the right
multiphase model. RBC deformability is described by Ca_cell with the membrane shear modulus, not σ.
Multiphase is handled by the mixture/Euler–Euler models in §5.

What the groups tell you: at Re ≈ 4 inertia is small but non-zero (G2 recirculation exists because of it — at
Re → 0 the expansion would not separate). So the campaign parameters are **(Re, E, φ, Cu, L/H)**, not physical units.
