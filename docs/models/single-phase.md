# Single-phase models (`V1` Newtonian & `V2` Bird–Carreau; legacy `M1`)

Steady, incompressible, laminar 2D generalized-Newtonian blood models in nondimensional star units ($h_1^* = 1$, $U_{\mathrm{mean}}^* = 1$, $\rho^* = 1$, viscous pressure $p^* = \mathrm{Re}\,p_{\mathrm{OF}}$; see [star-units.md](star-units.md)).

---

## 1. Governing equations

$$\nabla^* \cdot \mathbf{u}^* = 0, \qquad
\mathrm{Re}\,(\mathbf{u}^* \cdot \nabla^*)\mathbf{u}^* = -\nabla^* p^* + \nabla^* \cdot \left[2\,\hat{\mu}(\dot\gamma^*)\,\mathbf{D}^*\right],$$

with symmetric strain-rate tensor $\mathbf{D}^* = \tfrac{1}{2}\big(\nabla^*\mathbf{u}^* + (\nabla^*\mathbf{u}^*)^T\big)$ and scalar shear rate $\dot\gamma^* = \sqrt{2\,\mathbf{D}^*:\mathbf{D}^*}$.

### OpenFOAM mapping (`simpleFoam`)
`simpleFoam` solves with kinematic viscosity $\nu = \mu/\rho$ and kinematic pressure $p_{\mathrm{OF}} = p/\rho$:

$$\nu^* = \frac{\hat{\mu}(\dot\gamma^*)}{\mathrm{Re}}, \qquad
p^* = \mathrm{Re}\,p_{\mathrm{OF}}, \qquad
\tau^* = \hat{\mu}(\dot\gamma^*)\,\dot\gamma^*.$$

In the paired corpus (`V1`/`V2`/`V4`), $\mathrm{Re} = \rho_p U h_1 / \mu_c$ shares the carrier viscosity $\mu_{\mathrm{ref}} = \mu_c$ so velocity, pressure, and shear-stress star fields compare on the same nondimensional basis across variants and haematocrits.

---

## 2. Viscosity variants

| Variant | Viscosity ratio $\hat{\mu} = \mu / \mu_{\mathrm{ref}}$ | Parameters & provenance |
|---|---|---|
| **`V1` Newtonian** | $\hat{\mu} = \mu_{\mathrm{eff}}(\phi, \dot\gamma_{\mathrm{ref}}) / \mu_c$ (constant per run; legacy M1: $\hat{\mu} = 1$) | $\mu_{\mathrm{eff}}(\phi, 3U/h_1)$ from Quemada law with $k_0 = 4.33$, $k_\infty = 2.07$, $\dot\gamma_c = 1.88\,\mathrm{s}^{-1}$ (Mimouni 2016 §3.1.3, `verified`; [blood-rheology.md](blood-rheology.md)) |
| **`V2` Bird–Carreau (paired)** | $\hat{\mu}(\dot\gamma^*) = \frac{\mu_\infty(\phi)}{\mu_c} + \frac{\mu_0(\phi) - \mu_\infty(\phi)}{\mu_c}\left[1 + (\mathrm{Cu}\,\dot\gamma^*)^a\right]^{(n-1)/a}$ | $\mu_\infty(\phi)$ from Quemada high-shear limit; $\lambda = 0.110\,\mathrm{s}$ (Jung et al. via Sezer 2026, `verified`); $(\mu_0, n)$ least-squares fitted to Quemada over $\dot\gamma \in [10, 10^4]\,\mathrm{s}^{-1}$ at $a = 2$ (`derived`, stored per record) |
| **Legacy `M1` Carreau** | Same Bird–Carreau form with $\mu_{\mathrm{ref}} = \mu_\infty$ | Cho & Kensey (1991) fixed $\phi \approx 0.45$ fit: $\mu_0 = 0.056\,\mathrm{Pa}\cdot\mathrm{s}$, $\mu_\infty = 0.00345\,\mathrm{Pa}\cdot\mathrm{s}$, $\lambda = 3.313\,\mathrm{s}$, $n = 0.3568$, $a = 2$ (`secondary`; see [validation.md](../validation.md)) |

---

## 3. Boundary conditions

| Patch | Velocity $\mathbf{u}^*$ | Kinematic pressure $p_{\mathrm{OF}}$ |
|---|---|---|
| **Inlet** | Parabolic $u^*(y^*) = 6y^*(1-y^*)$ (`V1`) or `BirdCarreau` uniform $u^* = 1$ / developed (`V2`) | `zeroGradient` |
| **Walls** | No-slip $\mathbf{u}^* = \mathbf{0}$ | `zeroGradient` |
| **Outlet** | `zeroGradient` | Fixed $p_{\mathrm{OF}} = 0$ |
| **Front / back** | `empty` (2D planar) or `wedge` (`KG` axisymmetric) | `empty` / `wedge` |

---

## 4. Analytic reference (plane Poiseuille, `G1`)

For fully developed planar Newtonian flow on $y^* \in [0, 1]$ with constant viscous pressure gradient $G^* = -\mathrm{d}p^*/\mathrm{d}x^*$:

$$u^*(y^*) = 6\,y^*(1 - y^*), \qquad u^*_{\max} = \frac{3}{2}, \qquad
\dot\gamma^*(y^*) = |u^{*\prime}(y^*)| = 6\,|1 - 2y^*|, \qquad
G^* = 12\,\hat{\mu}.$$

At the walls ($y^* = 0, 1$):

$$\dot\gamma^*_{\mathrm{wall}} = 6, \qquad \tau^*_{\mathrm{wall}} = 6\,\hat{\mu} \quad (\tau^*_{\mathrm{wall}} = 6 \text{ when } \hat{\mu} = 1).$$

*(In OpenFOAM's unscaled kinematic units where $\nu^* = \hat\mu/\mathrm{Re}$, the kinematic wall shear is $6\hat\mu/\mathrm{Re}$, which equals $6\hat\mu$ once multiplied by $\mathrm{Re}$ to convert to star stress units $\tau^* = \mathrm{Re}\,\tau_{\mathrm{OF}}$.)*

For generalized-Newtonian Bird–Carreau flow, momentum balance still forces linear shear stress $\tau^*(y^*) = G^*\,|y^* - \tfrac{1}{2}|$, and velocity is validated against a 1D shooting ODE integrator (`hemoflow/validation/carreau_channel.py`, rel. $L_2 = 0.09\,\%$).
