# Single-phase model (M1; corpus variants V1/V2)

Generalized-Newtonian single-phase flow in star units, viscosity laws, boundary conditions and the plane-Poiseuille analytic reference. Reorganised from the former `2-theory.md` (§2 and authoritative §2).

---

### 2 · M1 — single-phase generalized-Newtonian flow (the legacy corpus model)

Steady, incompressible, laminar; the RBCs are part of a shear-thinning fluid at fixed $\phi$:

$$\nabla^* \cdot u^* = 0, \qquad
\mathrm{Re}\, (u^* \cdot \nabla^*) u^* = -\nabla^* p^* + \nabla^* \cdot \left[ 2\,\mu_r(\dot\gamma^*)\, D^* \right],$$

with $D^* = \tfrac12(\nabla^* u^* + \nabla^* u^{*T})$, $\dot\gamma^* = \sqrt{2\,D^*:D^*}$ and the
Carreau–Yasuda ratio

$$\mu_r(\dot\gamma^*) = 1 + (\beta - 1)\,\left[1 + (\mathrm{Cu}\,\dot\gamma^*)^{a}\right]^{(n-1)/a}.$$

(The stored corpus pressure is viscous-scaled, $p^* = \mathrm{Re}\,p_{OF}$; the balance above is the correct
star form — the $1/\mathrm{Re}$ multiplies the whole viscous+pressure gradient, see the T9 flag in
(internal planning notes).)

- Viscosity models available: Newtonian ($\mu_r = 1$); Carreau–Yasuda (above; dimensional Cho & Kensey 1991
  fit: $\mu_0 = 0.056$ Pa·s, $\mu_\infty = 0.00345$ Pa·s, $\lambda = 3.313$ s, $n = 0.3568$, $a = 2$ —
  `secondary`); Casson and Quemada (Hct-aware) are specified in [models](README.md) §2.2 with `TODO: source`
  for the fits.
- Boundary conditions: inlet fully developed (parabolic $u^* = 6y^*(1-y^*)$ for Newtonian; uniform
  $u^* = 1$ for Carreau, as generated); walls no-slip; outlet $p^* = 0$, zero gradient; 2D `empty` planes.
- Analytic reference (validation): plane Poiseuille $u^*(y^*) = 6 y^*(1-y^*)$ on $y^* \in [0,1]$,
  $\tau^*_{wall} = 6/Re$ (Newtonian), $u^*_{max} = 1.5$; in dimensional terms $\tau_{wall} = 6\mu U/H$
  (≈ 105 Pa at the 2023 scale; ≈ 140 Pa in a 50 µm tube).
---

### 2. M1 — single-phase non-Newtonian flow

#### 2.1 Governing equations (steady, incompressible, laminar)
```
∇·u = 0
ρ (u·∇)u = −∇p + ∇·[ 2 μ(γ̇) D ]
```
The fluid is **generalized Newtonian**: stress is still 2μD, but μ depends on the local shear rate γ̇.
No viscoelasticity, no Hct variation (φ fixed ≈ 0.45 inside the fit).

#### 2.2 Viscosity models
| Model | μ(γ̇) | Parameters | Source | OpenFOAM keyword |
|---|---|---|---|---|
| Newtonian (baseline) | μ = const | μ = 3.5 mPa·s (whole blood, used in 2023) | 2023 project | `Newtonian` |
| **Carreau–Yasuda** | μ∞ + (μ₀ − μ∞)[1 + (λγ̇)^a]^((n−1)/a) | μ₀ = 0.056 Pa·s, μ∞ = 0.00345 Pa·s, λ = 3.313 s, n = 0.3568, a = 2 | Cho & Kensey 1991 — `TODO: verify` | `BirdCarreau` (k = λ, a) |
| Casson | √τ = √τ_y + √(μ_c γ̇) (regularized) | τ_y, μ_c | `TODO: source` | `Casson` |
| Quemada (Hct-aware) | μ_p (1 − ½ k(γ̇) φ)^−2 | k₀, k∞, γ_c (fitted vs φ) | `TODO: source the fits` | custom (codedFunctionObject / library) |

OpenFOAM `BirdCarreau` takes **kinematic** values. Dimensional (ρ = 1060 kg/m³): `nu0 = 5.283e-5`, `nuInf = 3.255e-6` m²/s,
`k = 3.313` s, `n = 0.3568`, `a = 2`. In star units (ρ* = 1, length H, velocity U): ν* = μ/(μ_ref · Re), i.e.
`nu0* = (μ₀/μ_ref)/Re`, `nuInf* = (μ∞/μ_ref)/Re`, `k* = Cu`.

Why Carreau first: it has two Newtonian plateaus (μ₀ at low shear, μ∞ at high shear), so it never blows up
at γ̇ → 0 (centre line) like a pure power law does. In our channels γ̇ near the wall is ~10⁴ s⁻¹ (§4.3),
so the wall region is essentially at μ∞; non-Newtonian effects show up in the **low-shear core**
and in the **recirculation zone** of G2.

#### 2.3 Boundary conditions (both geometries)
| Boundary | u | p |
|---|---|---|
| inlet | fully developed profile (G1 analytic) or uniform U_in | zeroGradient |
| wall | no-slip, u = 0 | zeroGradient |
| outlet | zeroGradient | fixed p = 0 |
| front/back (2D) | `empty` | `empty` |

#### 2.4 Analytic reference: plane Poiseuille (Newtonian) — validation of G1
Fully developed flow, u = u(y), v = 0, constant pressure gradient G = −dp/dx:
```
μ d²u/dy² = −G,  u(0) = u(H) = 0
⇒ u(y) = (G / 2μ) · y (H − y)
u_max = G H² / (8μ)  at y = H/2
U_mean = (2/3) u_max
τ_wall = G H / 2 = 6 μ U_mean / H
γ̇(y) = |du/dy| = (G/μ)|H/2 − y|   (0 at centre, max at the wall)
```
Validation target: CFD centre-line u at the outlet within 2 % of u_max ((internal planning notes), P1).
For Carreau there is no closed form; validate with the ODE solved by shooting (1D, Python) — `TODO: owner writes`.
