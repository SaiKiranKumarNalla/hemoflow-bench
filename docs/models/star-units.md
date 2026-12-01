# Star units and dimensionless groups

Nondimensional scales, dimensionless groups, and the consistent dimensional mapping used across `hemoflow` (`V1`/`V2`/`V4` paired corpus and legacy `M1`).

---

## 1. Reference scales

All simulations solve nondimensional **star-unit** equations so one geometric/flow point covers any physically similar microchannel:

| Quantity | Scale | Notes |
|---|---|---|
| Length | $h_1$ | Inlet channel height (G1–G13 planar) or inlet diameter $d_1$ (`KG` axisymmetric) |
| Velocity | $U \equiv U_{\mathrm{mean}} = Q/A$ | Syringe pump sets volumetric flow rate $Q$ (decision 2026-11-24) |
| Time | $t_{\mathrm{ref}} = h_1 / U$ | Advective time scale |
| Viscosity | $\mu_{\mathrm{ref}}$ | **Paired V1/V2/V4 corpus:** carrier viscosity $\mu_c$ ($\mu_p = 0.96\text{ mPa}\cdot\text{s}$ for plasma at $\phi > 0.1$; buffer $1.1\text{–}1.7\text{ mPa}\cdot\text{s}$ for $\phi \le 0.1$). **Legacy M1:** $\mu_\infty = 3.45\text{ mPa}\cdot\text{s}$. |
| Pressure / shear stress | $\tau_{\mathrm{ref}} = \mu_{\mathrm{ref}} U / h_1$ | Viscous pressure scaling ($\mathcal{O}(1)$ at $\mathrm{Re} \sim 1\text{–}60$) |
| Density | $\rho_{\mathrm{ref}} = \rho_p$ | Continuous-phase density ($\rho^* = 1$; RBCs in V4 use $\hat\rho = \rho_{rbc}/\rho_p = 1093/1027 \approx 1.0643$) |

Dimensionless ("star") variables:

$$x^* = \frac{x}{h_1}, \qquad
u^* = \frac{u}{U}, \qquad
p^* = \frac{p\,h_1}{\mu_{\mathrm{ref}}\,U} = \mathrm{Re}\,p_{\mathrm{OF}}, \qquad
\dot\gamma^* = \frac{\dot\gamma\,h_1}{U}, \qquad
\tau^* = \frac{\tau\,h_1}{\mu_{\mathrm{ref}}\,U} = \hat\mu\,\dot\gamma^*,$$

where $p_{\mathrm{OF}}$ is OpenFOAM's kinematic pressure ($p/\rho$).

---

## 2. Dimensionless groups

| Group | Definition | Meaning | Typical range / reference value |
|---|---|---|---|
| $\mathrm{Re}$ ($\mathrm{Re}_p$) | $\rho_{\mathrm{ref}} U h_1 / \mu_{\mathrm{ref}}$ | Inertia / viscous | $0.73\text{–}59$ in the paired corpus ($3.8$ at the 2023 scale: $h_1 = 50\,\mu\mathrm{m}$, $U = 0.25\,\mathrm{m/s}$) |
| $\mathrm{Cu}$ | $\lambda U / h_1$ | Fluid relaxation / flow time | V2 uses $\lambda = 0.110\,\mathrm{s}$ (Jung et al. via Sezer 2026, `verified`); legacy M1 used $\lambda = 3.313\,\mathrm{s}$ (Cho & Kensey 1991, `secondary`) |
| $\beta$ | $\mu_0 / \mu_\infty$ | Zero- to infinite-shear viscosity ratio | Quemada-derived $\mu_0(\phi)/\mu_\infty(\phi)$ in V2 (`blood-rheology.md`); $\approx 16.2$ in Cho & Kensey (`secondary`) |
| $n,\,a$ | Carreau–Yasuda exponents | Shear-thinning curve shape | Fitted $n(\phi)$, $a = 2$ in V2 (`TODO: verify` citation for $a=2$) |
| $\phi$ | $V_{\mathrm{RBC}} / V_{\mathrm{total}}$ | Haematocrit (RBC volume fraction) | $0.01\text{–}0.10$ diluted device buffers (`verified`, Bernardelli 2025); $0.20\text{–}0.60$ whole blood (anaemia to polycythaemia) |
| $\hat d$ | $d_{\mathrm{RBC}} / h_1$ | Particle confinement ($a = \hat d / 2$) | $8\,\mu\mathrm{m} / [80\text{–}150]\,\mu\mathrm{m} \approx 0.053\text{–}0.10$ |
| $k^*$ | $k\,U / h_1$ | Wu (2015) RBC shear-thinning constant | $k = 11\,\mathrm{s}$ (`verified-primary`, Wu 2015 Eq. 9c) |
| $\mathrm{Ca}_{\mathrm{cell}}$ | $\mu_p \dot\gamma a / G_s$ | Viscous stress / membrane shear modulus | $G_s$: `TODO: source` (interface tension / VOF is **not** used — blood has no liquid–liquid interface) |
| $\mathrm{Pe}$ | $U h_1 / D_c$ | Advection / drug diffusion | $D_c$ (FITC-dextran 40 kDa): `TODO: source` |

---

## 3. Consistent dimensional mapping

Each run keeps its own physical scale $(h_1, U, \mu_{\mathrm{ref}})$ in metadata so dimensional post-processing (shear windows in Pa and hemolysis index in %) never assumes a single fixed 2023 scale:

- **Paired corpus (V1/V2/V4):** Sample nominal wall shear $\tau_{w,\mathrm{nom}} = 6\,\mu_{\mathrm{eff}}(\phi, \dot\gamma_{\mathrm{ref}})\,U/h_1 \in [2, 150]\,\mathrm{Pa}$, $h_1 \in [80, 150]\,\mu\mathrm{m}$, and $\phi \in [0.01, 0.60]$; derive $U$ and $\mathrm{Re}_p = \rho_p U h_1 / \mu_c$ (keeping $\mathrm{Re} \le 60$).
- **Consistent Carreau mapping (legacy M1):** From independent $(\mathrm{Re}, \mathrm{Cu})$ with fixed Cho & Kensey $(\mu_\infty, \lambda, \rho)$:

$$h = \sqrt{\frac{\mathrm{Re}\,\mu_\infty\,\lambda}{\rho\,\mathrm{Cu}}}, \qquad
U = \sqrt{\frac{\mathrm{Re}\,\mu_\infty\,\mathrm{Cu}}{\rho\,\lambda}}, \qquad
\tau_{\mathrm{ref}} = \frac{\mu_\infty\,\mathrm{Cu}}{\lambda}.$$

Note that the dimensional encapsulation shear window ($30\text{–}60\,\mathrm{Pa}$) breaks strict $\mathrm{Re}$-similarity: one nondimensional star field serves any physical $(h_1, U)$ mapping, while $\tau^*_{\mathrm{lo,hi}} = [30, 60]\,h_1 / (\mu_{\mathrm{ref}} U)$ is evaluated in post-processing.
