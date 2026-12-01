# Design decisions log

Dated modelling, solver, and release decisions across the `hemoflow` project.

---

## Decisions (newest first)

- **2026-11-27 — `hemoflow` library + `G1`–`G13` corpus finalization (`1,139` runs):**
  - Expanded paired corpus to 13 geometry families (`G1`–`G13`): `V1` Newtonian (380/380 `ok`), `V2` Bird–Carreau (379/380 `ok`; `P_G3_B007_GN` hit a pressure residual plateau at `3.65e-5` and is excluded), `V4` Wu Euler–Euler (380/380 `ok`).
  - Packaged clean plug-in/plug-out 2D solver & geometries (`hemoflow`) with lazy FEniCSx imports, full-resolution web bundle (`site/data/*.bin.gz`), and interactive GitHub Pages corpus viewer.
- **2026-11-25 — `V4` convergence, jamming limiter & two-wall lift (T22, T25, T26, T30):**
  - Switched V4 wall lift to **two-wall opposing Abkarian–Viallat (2005) superposition** ($f(d_1) - f(d_2)$ via Spalding potential $-\nabla^2\psi = 1$) so net wall lift vanishes smoothly on the channel centreline.
  - Enabled **non-local Phillips shear rate** ($\dot\gamma_{\mathrm{eff}}^2 = \dot\gamma^2 + (4 a |\mathbf{j}|)^2 + \varepsilon^2$) and smooth corner fillets (`fillet_radius = 0.08`) on sharp `G3`/`G4`/`G5` re-entrant corners.
  - Added numerics-only stabilization for high-$\phi$ runs: trust-region step cap ($|\mathrm{d}U|/|U| \le 0.25$), damped Newton iterate clamp $\phi \in [0, 0.68]$ (`phi_jam = 0.68`), smooth anti-diffusive Phillips taper near jamming, local positivity diffusion (`phi_neg_diff = 3e-3`), conservative outlet flux, and COMSOL-style per-field scaled error ($E < 4\times 10^{-3}$, 10-step QoI window $< 5\times 10^{-3}$).
- **2026-11-24 — Public release & provenance rules:**
  - Public repository ships only 2D/2.5D microfluidic CFD plus generic volumetric/vascular interfaces.
  - All constants follow explicit verification tags (`verified`, `secondary`, `abstract`, `derived`, `recalled`, `TODO`); no real patient data is used (patient blood vectors are synthetic ranges from published literature).
  - 2023 COMSOL validation figures & results (co-authored with Elio Gereige) are attributed wherever shown ([comsol-2023.md](comsol-2023.md)).
- **2026-11-24 — Paired corpus scale & haematocrit/carrier design:**
  - Replaced separate `M1b` / Phillips mixture / Lagrangian sweeps with a paired multi-physics design (`V1`, `V2`, `V4`) on identical meshes and common carrier viscosity scale ($\mu_p = 0.96\,\mathrm{mPa\cdot s}$ for $\phi > 0.10$; device buffers $1.1\text{–}1.7\,\mathrm{mPa\cdot s}$ for $\phi \le 0.10$), sampling $h_1 \in [80, 150]\,\mu\mathrm{m}$ ($\hat d \le 0.1$), $\phi \in [0.01, 0.60]$ (including clinical anchors $0.30, 0.445, 0.55$), and $\tau_w \in [2, 150]\,\mathrm{Pa}$ with $\mathrm{Re} \le 60$.
  - Replaced Cho & Kensey (`V2`) with Quemada-fitted Bird–Carreau per $\phi$ using Jung's verified relaxation time $\lambda = 0.110\,\mathrm{s}$.
- **2026-11-24 — FEniCSx two-fluid production solver & Wu stress-factor choice:**
  - Adopted custom steady FEniCSx (`dolfinx`) Taylor–Hood ($\mathbb{P}_2/\mathbb{P}_1$) + $\mathbb{P}_1(\phi)$ solver with COMSOL pseudo-time stepping (Eqs. 3-60, 3-61) and damped Newton for `V4`; retained OpenFOAM ESI v2306 for single-phase `V1`/`V2`, validation (`Poiseuille`, `Carreau 1D`, `Karino–Goldsmith`), and `LegendreMagnaudet` cross-checks.
  - Preserved Wu (2015) Eq. (6)/(13) stress factor as printed ($\mu_r \mathbf{D}_w$ without an extra factor of 2; `stress_factor_half=True` in OpenFOAM equivalents) for exact benchmark reproducibility.
  - Dropped VOF/`interFoam` (blood suspensions have no liquid–liquid surface tension interface) and dropped virtual mass in steady solves (vanishes at steady state).
- **2026-11-24 — Consistent dimensional mapping & validation target correction:**
  - Each run stores its own physical $(h_1, U, \mu_{\mathrm{ref}}, t_{\mathrm{ref}}, \tau_{\mathrm{ref}})$ mapping rather than evaluating dimensional shear windows at fixed 2023 scales.
  - Corrected 2023 benchmark attribution: slide-7 reference ($r_1 = 75\,\mu\mathrm{m}$, $\mathrm{Re} = 12.2$, $x_r = 224\text{ vs }230\,\mu\mathrm{m}$) corresponds to Karino & Goldsmith (1977) tubular expansion as simulated by Wu et al. (2015 §3.1, axisymmetric wedge), not Zhao et al. (2008).
- **2026-11-24 — OpenFOAM `simpleFoam` convergence criterion (`V1`/`V2`):**
  - A run is `converged` if **(a)** all initial residuals $< 10^{-5}$, **or** **(b)** all initial residuals $< 10^{-3}$, continuity error (`sum local`) $< 10^{-8}$, and both $\Delta p^*$ and outlet-centreline $|U|$ vary by $< 10^{-5}$ relative over the last 500 iterations.
- **2026-11-08 — Encapsulation scope:** Stage A (in-device microfluidic loading) only; arterial drug release (Stage B) is out of scope.
