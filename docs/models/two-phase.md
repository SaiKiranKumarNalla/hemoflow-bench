# Two-phase models (`V4` Wu Euler–Euler, COMSOL form, OpenFOAM `M2b`) and the cell-free layer

Authoritative specification of the 2D two-fluid model solved for the `V4` corpus (`hemoflow/backends/fenicsx/formulation.py`, `form="wu-phase"`), verbatim Wu et al. (2015) closures, COMSOL 6.3 / OpenFOAM v2306 comparison, and cell-free layer (CFL) evidence.

---

## 1. Production `V4` Euler–Euler formulation (`form="wu-phase"`)

Nondimensional star units ($h_1^* = 1$, $U = U_{\mathrm{mean}}^* = 1$, $\mu_{\mathrm{ref}} = \mu_p = 0.96\,\mathrm{mPa\cdot s}$, $\rho_{\mathrm{ref}} = \rho_p = 1027\,\mathrm{kg/m^3}$, $\mathrm{Re}_p = \rho_p U h_1 / \mu_p$, $\hat\rho = \rho_{rbc}/\rho_p = 1093/1027 \approx 1.0643$, $\hat d = d_{\mathrm{RBC}}/h_1$ with $d_{\mathrm{RBC}} = 8\,\mu\mathrm{m}$, $a = \hat d / 2$). Unknowns: plasma velocity $\mathbf{u}$, RBC velocity $\mathbf{w}$, shared pressure $p$, and RBC volume fraction $\phi$.

### 1.1 Governing equations (multiplied phase-fraction form)

With regularized phase fractions $\phi_{\mathrm{reg}} = \mathrm{clip}(\phi, 0, 1)$, $\phi_+ = \max(\phi, \phi_{\mathrm{res}})$, $(1-\phi)_+ = \max(1-\phi, \phi_{\mathrm{res}})$ ($\phi_{\mathrm{res}} = 10^{-4}$), and Phillips migration flux $\mathbf{N}$ entered consistently in **both** mixture continuity and dispersed-phase transport:

$$\nabla \cdot \big(\phi_{\mathrm{reg}}\mathbf{w} + (1 - \phi_{\mathrm{reg}})\mathbf{u} + \mathbf{N}\big) = 0, \qquad
\nabla \cdot (\phi\,\mathbf{w} + \mathbf{N}) = \nabla \cdot (\phi_{\mathrm{diff,eff}} \nabla \phi),$$

$$\mathrm{Re}_p (1 - \phi)_+ (\mathbf{u} \cdot \nabla)\mathbf{u}
= -(1 - \phi)_+ \nabla p
+ \nabla \cdot \big[2(1 - \phi)_+ \mathbf{D}(\mathbf{u})\big]
+ \mathbf{F}_I,$$

$$\mathrm{Re}_p \hat\rho\,\phi_+ (\mathbf{w} \cdot \nabla)\mathbf{w}
= -\phi_+ \nabla p
+ \nabla \cdot \big[(\hat\mu_r + \phi_{\mathrm{res}})\,\mathbf{D}(\mathbf{w})\big]
- \mathbf{F}_I,$$

where $\mathbf{D}(\mathbf{v}) = \tfrac{1}{2}(\nabla\mathbf{v} + \nabla\mathbf{v}^T)$ and virtual mass vanishes identically in steady flow (dropped).

- **RBC shear-thinning viscosity ratio $\hat\mu_r(\phi, \dot\gamma_w)$ (Wu 2015 Eqs. 7, 9a–9c, `verified-primary`):**

$$\hat\mu_r(\phi, \dot\gamma_w) = \max\!\left(\frac{1}{\mu_p}\left[\mu_\infty(\phi) + \big(\mu_0(\phi) - \mu_\infty(\phi)\big)\,\frac{1 + \ln(1 + k^* \dot\gamma_w)}{1 + k^* \dot\gamma_w}\right],\; 10^{-4}\right),$$

with $\mu_0(\phi)$, $\mu_\infty(\phi)$ in cP (Eqs. 9a–9b below), $k^* = 11\,U/h_1$ ($k = 11\,\mathrm{s}$), and regularized shear rate $\dot\gamma_w = \sqrt{2\mathbf{D}(\mathbf{w}):\mathbf{D}(\mathbf{w}) + \varepsilon^2}$ ($\varepsilon = 10^{-3}$). The printed Wu Eq. (13) factor of $1$ (half of the standard $2\mu_r\mathbf{D}$ incompressible stress) is preserved deliberately (`stress_factor_half=True`).

### 1.2 Interphase force $\mathbf{F}_I$ and migration flux $\mathbf{N}$

All interphase terms act on plasma ($+\mathbf{F}_I$) with equal and opposite reaction on RBCs ($-\mathbf{F}_I$):

$$\mathbf{F}_I = K_{\mathrm{drag}}(\mathbf{w} - \mathbf{u}) + \mathbf{F}_{\mathrm{Saff}} + \mathbf{F}_{\mathrm{wl}}.$$

1. **Stokes drag with Rusche–Issa hindrance (`wu_rusche_issa`):**
   $$K_{\mathrm{drag}} = \frac{18\,\phi_{\mathrm{reg}}\,f(\phi_+)}{\hat d^2}, \qquad f(\phi) = e^{2.68\phi} + \phi^{0.43}.$$
2. **Saffman shear lift (`saffman`):**
   $$\mathbf{F}_{\mathrm{Saff}} = C_S\,\phi_{\mathrm{reg}}\,\frac{\sqrt{\mathrm{Re}_p}}{\hat d}\,\dot\gamma_u^{-1/2}\,\mathbf{D}(\mathbf{u})(\mathbf{w} - \mathbf{u}), \qquad C_S = \frac{3 \times 6.46}{4\pi} \approx 1.542.$$
3. **Two-wall opposing Abkarian–Viallat (2005) deformability lift (`abkarian_twowall`, `verified` Eq. 4):**
   Uses the Spalding nearest/opposite wall distances $d_1 = s_\psi - |\nabla\psi|$, $d_2 = s_\psi + |\nabla\psi|$ computed from a pre-solved Poisson wall potential ($-\nabla^2\psi = 1$, $\psi = 0$ on `WALL`, $s_\psi = \sqrt{|\nabla\psi|^2 + 2\max(\psi, 0)}$) so net lift vanishes smoothly at the centreline and points inward ($\mathbf{n}_w = -\nabla\psi / |\nabla\psi|$):
   $$\mathbf{F}_{\mathrm{wl}} = -C_A\,\phi_{\mathrm{reg}}\,\dot\gamma_u\,\big(f_w(d_1) - f_w(d_2)\big)\,\frac{\nabla\psi}{|\nabla\psi|}, \qquad f_w(d) = \frac{1}{\max(d - \tfrac{\hat d}{2},\; 0.05\,\hat d)}, \qquad C_A = \frac{3 f(\nu)}{4\pi} \approx 0.477\;(f=2,\,\nu=0.7).$$
4. **Non-local Phillips shear-induced migration (`phillips_nonlocal`, `secondary` constants $K_c = 0.41$, $K_\mu = 0.62$):**
   $$\mathbf{N} = -a^2\left[K_c\,\mathrm{gate}(\phi_c)\,\phi_c^2\,\nabla\dot\gamma_j + \left(K_c\,\phi_c\,\dot\gamma_j + K_\mu\,\phi_c^2\,\dot\gamma_j\,\frac{\mathrm{d}\ln\hat\mu_{\mathrm{mix}}}{\mathrm{d}\phi}\right)\nabla\phi\right],$$
   with mixture flux $\mathbf{j} = \phi_{\mathrm{reg}}\mathbf{w} + (1 - \phi_{\mathrm{reg}})\mathbf{u}$, non-local shear rate $\dot\gamma_j = \sqrt{2\mathbf{D}(\mathbf{j}):\mathbf{D}(\mathbf{j}) + (4 a |\mathbf{j}|)^2 + \varepsilon^2}$ removing the centreline $\dot\gamma = 0$ singularity, clipped $\phi_c = \mathrm{clip}(\phi, 0, \phi_{\mathrm{jam}})$, and smooth jamming taper $\mathrm{gate}(\phi_c) = \tfrac{1}{2}[1 - \tanh((\phi_c - 0.63)/0.015)]$. Note: $\phi_{\mathrm{jam}} = 0.68$ is a `recalled` random-close-packing margin for numerical boundedness; the sourced RBC packing limit is $\phi_{\max} = 2/k_\infty \approx 0.966$ (Mimouni 2016).

### 1.3 Discretization, BCs, and stationary solver (`ComsolStationary`)

- **Spaces:** Taylor–Hood $\mathbb{P}_2$ ($\mathbf{u}, \mathbf{w}$) / $\mathbb{P}_1$ ($p$) + $\mathbb{P}_1$ ($\phi$) on graded quadrilaterals (`hemoflow/mesh/graded.py`), fixed quadrature degree `qdeg = 4`.
- **Boundary conditions:** Inlet $\mathbf{u} = \mathbf{w} = (6y^*(1-y^*), 0)$ and $\phi = \phi_{\mathrm{in}}$ (Dirichlet); outer & island walls no-slip $\mathbf{u} = \mathbf{w} = \mathbf{0}$ and zero normal RBC flux; outlet zero-gradient velocity traction $(\nabla\mathbf{u})\cdot\mathbf{n} = \mathbf{0}$, $(\nabla\mathbf{w})\cdot\mathbf{n} = \mathbf{0}$, reference pressure $p = 0$, and conservative outflow flux $\phi(\mathbf{w}\cdot\mathbf{n})_+$.
- **Stabilisation:** SUPG with pseudo-time floor + Codina crosswind diffusion (lagged on previous iterate) + clamped lagged positivity/jamming diffusion ($\phi_{\mathrm{neg\_diff}} = 3\times 10^{-3}$ active only for $\phi < 0.005$ or $\phi > 0.62$) + baseline $\phi_{\mathrm{diff}} = 10^{-4}$.
- **Solver & stop rule:** COMSOL pseudo-time stepping ($\Delta\tilde t_k = \mathrm{CFL}(k)\,h / |\mathbf{u}_k|$, CFD Module Eq. 3-60/3-61) with affine-invariant damped Newton + MUMPS LU, trust-region cap $|\mathrm{d}U|/|U| \le 0.25$, iterate clamp $\phi \in [0, 0.68]$, and T25 per-field scaled convergence ($E < 4\times 10^{-3}$, 10-step QoI window $< 5\times 10^{-3}$).

---

## 2. Wu et al. (2015) verbatim transcription & discrepancy notes

**Primary source (`verified-primary`):** Wu, W.-T., Yang, F., Antaki, J. F., Aubry, N., & Massoudi, M. (2015), *Int. J. Eng. Sci.* 95, 49–59, PMC4521229 (author manuscript NIHMS705281 read in full via NCBI BioC).

### 2.1 Governing equations as printed (Eqs. 1–13)

- **Effective densities & mass balance (§2.1):** $\rho_f = (1 - \phi)\rho_{f0}$, $\rho_{rbc} = \phi\,\rho_{rbc0}$,

$$\frac{\partial \rho_f}{\partial t} + \operatorname{div}(\rho_f \mathbf{v}_f) = 0 \tag{1}, \qquad
\frac{\partial \rho_{rbc}}{\partial t} + \operatorname{div}(\rho_{rbc} \mathbf{v}_{rbc}) = 0 \tag{2}.$$

- **Balance of linear momentum (§2.1):**

$$\rho_f \frac{D^f \mathbf{v}_f}{Dt} = \operatorname{div}(\mathbf{T}_f) + \rho_f \mathbf{b}_f + \mathbf{f}_I \tag{3}, \qquad
\rho_{rbc} \frac{D^{rbc} \mathbf{v}_{rbc}}{Dt} = \operatorname{div}(\mathbf{T}_{rbc}) + \rho_{rbc} \mathbf{b}_{rbc} - \mathbf{f}_I \tag{4}.$$

- **Expanded incompressible momentum (§3, Eqs. 12–13):**

$$(1-\phi)\rho_f \left[\frac{\partial \mathbf{v}_f}{\partial t} + (\operatorname{grad}\mathbf{v}_f)\mathbf{v}_f\right]
= -\operatorname{grad}\!\big((1-\phi)p\big)
  + \operatorname{div}\!\big(2\mu_f(1-\phi)\mathbf{D}_f\big)
  + \rho_f(1-\phi)\mathbf{b}_f
  + \mathbf{f}_I \tag{12}$$

$$\phi\,\rho_{rbc} \left[\frac{\partial \mathbf{v}_{rbc}}{\partial t} + (\operatorname{grad}\mathbf{v}_{rbc})\mathbf{v}_{rbc}\right]
= -\operatorname{grad}(\phi p)
  + \operatorname{div}\!\left[\left(\mu_\infty(\phi) + \big(\mu_0(\phi) - \mu_\infty(\phi)\big)\frac{1 + \ln\!\big(1 + k(2\operatorname{tr}\mathbf{D}_{rbc}^2)^{1/2}\big)}{1 + k(2\operatorname{tr}\mathbf{D}_{rbc}^2)^{1/2}}\right)\mathbf{D}_{rbc}\right]
  + \rho_{rbc}\phi\,\mathbf{b}_{rbc}
  - \mathbf{f}_I \tag{13}$$

- **Stress tensors & Brooks experimental polynomials (§2.2):**

$$\mathbf{T}_f = \big[-p(1-\phi) + \lambda_f(1-\phi)\operatorname{tr}\mathbf{D}_f\big]\mathbf{I} + 2\mu_f(1-\phi)\mathbf{D}_f \tag{5}$$
$$\mathbf{T}_{rbc} = \big[-p\phi + \beta_{20}(\phi + \phi^2)\operatorname{tr}\mathbf{D}_{rbc}\big]\mathbf{I} + \mu_{rbc}(\phi, \operatorname{tr}\mathbf{D}_{rbc})\,\phi\,\mathbf{D}_{rbc} \tag{6}$$
$$\mu_{\text{mix}} = \mu_f(1-\phi) + \mu_{rbc}\phi \tag{8}$$
$$\mu_0(\phi) = 537.002\,\phi^3 + 55.006\,\phi^2 - 0.129\,\phi \tag{9a}, \qquad
\mu_\infty(\phi) = 27.873\,\phi^3 - 21.218\,\phi^2 + 14.439\,\phi \tag{9b}, \qquad
k = 11 \tag{9c}$$

- **Printed interphase interaction force (Eq. 10):**

$$\mathbf{f}_I = \frac{9\mu_f}{2a^2}\big(e^{2.68\phi} + \phi^{0.43}\big)(\mathbf{v}_{rbc} - \mathbf{v}_f)
+ \frac{3(6.46)(\rho_f \mu_f)^{1/2}}{4\pi a}\,\phi\,(2\operatorname{tr}\mathbf{D}_f^2)^{-1/4}\,\mathbf{D}_f(\mathbf{v}_{rbc} - \mathbf{v}_f) \tag{10}.$$

### 2.2 Documented discrepancies in the Wu (2015) manuscript
1. **Factor of 2:** Eqs. (6) and (13) omit the factor of $2$ in front of $\mu_{rbc}\phi\mathbf{D}_{rbc}$ (whereas Eq. 5 has $2\mu_f(1-\phi)\mathbf{D}_f$). `V4` keeps the printed form (`stress_factor_half=True`) for benchmark reproducibility.
2. **Drag $\phi$ factor & $a$ vs. $R$:** Standard Stokes drag per unit volume on spheres of radius $R = d/2$ is $\frac{9\mu_f\phi}{2R^2} = \frac{18\mu_f\phi}{d^2}$; Wu Eq. (10) prints $\frac{9\mu_f}{2a^2}f(\phi)$ without an explicit leading $\phi$ and calls $a = 8\,\mu\mathrm{m}$ the diameter. `V4` uses the standard per-volume Stokes form $\frac{18\phi f(\phi)}{\hat d^2}$ (and checks Wu's printed form as sensitivity).
3. **Pressure gradient:** Eqs. (12)–(13) write $-\nabla(\phi_k p)$ directly rather than the shared-pressure $-\phi_k\nabla p$ used in `V4` and OpenFOAM `multiphaseEulerFoam` (which differ by $\pm p\nabla\phi$).
4. **Excluded physics in Wu (2015):** No Phillips dispersion, no wall-deformability lift, no virtual mass, no granular pressure, and no numeric $\phi_m$ printed in PMC4521229.

### 2.3 Wu (2015) Table 1 BCs & Benchmarks (§3.1–§3.4)
- **Table 1 BCs:** Inlet `fixedValue` $\mathbf{v},\phi$ + `fixedFluxPressure`; Outlet `fixedValue` $p$, `zeroGradient` $\mathbf{v},\phi$; Wall no-slip $\mathbf{v}=\mathbf{0}$, `zeroGradient` $\phi$.
- **§3.1 Karino & Goldsmith (1977):** Tubular sudden expansion $R_1 = 75.5\,\mu\mathrm{m} \to R_2 = 252\,\mu\mathrm{m}$ ($d_1 = 151\,\mu\mathrm{m}$, $E = 3.3377$), $\phi = 0.01$ hardened RBCs, $\mathrm{Re} = 12.2$ ($x_r = 230\,\mu\mathrm{m} \Rightarrow x_r/d_1 = 1.523$) and $\mathrm{Re} = 37.8$ ($x_r = 715\,\mu\mathrm{m} \Rightarrow x_r/d_1 = 4.735$).
- **§3.3 Zhao et al. (2008):** Rectangular sudden expansion ($100\,\mu\mathrm{m}$ depth), $\phi = 0.20$, $U_{\mathrm{in}} = 0.167 / 0.833\,\mathrm{m/s}$, qualitative recirculation & RBC depletion.

---

## 3. COMSOL 6.3 divided form (`form="comsol"`) & ESI OpenFOAM v2306

`hemoflow` also provides COMSOL 6.3's **divided-by-$\phi_k$** Euler–Euler formulation (`form="comsol"`, verified against COMSOL docs 09.158/09.159) with Krieger mixture viscosity and Schiller–Naumann drag for solid-particle comparisons (`EulerEulerConfig.comsol_solid`), keeping phase velocities well-defined as $\phi \to 0$.

For OpenFOAM ESI v2306 (`reactingTwoPhaseEulerFoam`, `M2b-B`), direct inspection of `LegendreMagnaudet.C` confirms it reduces analytically in the microfluidic low-$\mathrm{Re}_p$ limit ($\mathrm{Sr} \gg 0.2\,\mathrm{Re}_p$) to exact Saffman shear-lift scaling:

$$\big|\mathbf{F}_{\mathrm{LM,\,low\text{-}Re}}\big| = \phi\,\frac{6 \times 2.255}{\pi^2}\,\frac{(\rho_c\mu_c)^{1/2}}{d_p}\,\dot\gamma^{1/2}\,|U_r|,$$

giving prefactor $K_{\mathrm{LM}} = 1.3709$ (between Wu Eq. 10's $0.7711$ and rigid-sphere Saffman $3.0844$).

---

## 4. Cell-free layer (CFL): physical mechanism & literature

Rigid-sphere slip lift alone yields $< 1\%$ steady-state wall depletion because RBCs barely slip relative to plasma. Physical microchannels sustain a micron-scale CFL driven by **deformability-induced wall lift** balanced against **shear-induced collision diffusion** (Phillips):

1. **Abkarian & Viallat (2005), *Biophys. J.* 89:1055 (`verified` full text, PMC1366591):**
   Measured tank-treading viscous lift $F_l = \eta\,\dot\gamma\,R^3 f(\nu)/h$ (Eq. 4; $h$ = membrane–wall gap, $f \approx 2$ at RBC reduced volume $\nu = 0.7$). Dividing by sphere volume $\frac{4}{3}\pi R^3$ eliminates $R$ cleanly, giving $f_{\mathrm{wl}} = C_A \phi \mu_c \dot\gamma / y_{\mathrm{gap}}$ with $C_A = 3 f(\nu)/(4\pi) \approx 0.48$.
2. **1D near-wall steady balance:** Equating wall-lift flux and Phillips collision counter-flux predicts a CFL thickness $\delta \approx (C_A/K_c)\,a/\phi_\infty$ — nearly independent of flow rate (matching Sezer 2026 §3.2 and Bernardelli 2025) and scaling $\propto 1/\phi$ (wider at lower haematocrit).
3. **Fedosov et al. (2010), *Microcirculation* 17:615 (`verified` full text, PMC3529161):**
   DPD deformable RBCs ($D = 10\text{–}40\,\mu\mathrm{m}$, $\mathrm{Ht} = 0.15\text{–}0.45$) confirm wider CFL at lower Ht and larger $D$, with weak shear-rate dependence.
4. **Gracka et al. (2022), *CMPB* 226:107117 (`verified` full text):**
   Hyperbolic contractions ($54\,\mu\mathrm{m}$ / $20\,\mu\mathrm{m}$ throats, depth $50\,\mu\mathrm{m}$, Ht $5\,\%$) measure CFL $\approx 5\,\mu\mathrm{m}$ (A) and $35\,\mu\mathrm{m}$ (B) downstream of the throat. Note: because depth $50\,\mu\mathrm{m} <$ width $400\,\mu\mathrm{m}$, a planar 2D model uses a Hele-Shaw (`depth_hat`) Brinkman correction for quantitative matching.
