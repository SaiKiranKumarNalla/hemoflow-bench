# Concepts

## Star units (nondimensional)

All simulations run in nondimensional **star units**: length scaled by the inlet height
$h_1$, velocity by the mean inlet velocity $U = Q/A$, viscosity by the reference viscosity
$\mu_{\mathrm{ref}}$ (high-shear plateau $\mu_\infty$, or the carrier plasma viscosity
$\mu_p$ in the paired corpus), so $\rho^* = 1$ and
$\mathrm{Re} = \rho U h_1/\mu_{\mathrm{ref}}$. Starred fields: $x^* = x/h_1$,
$u^* = u/U$, $p^* = p h_1/(\mu_{\mathrm{ref}} U)$,
$\dot\gamma^* = \dot\gamma h_1/U$, $\tau^* = \tau h_1/(\mu_{\mathrm{ref}} U)$.

Reference device scale (2023 work): $h_1 = 50\,\mu\mathrm{m}$, $U = 0.25\,\mathrm{m/s}$,
$\rho = 1060\,\mathrm{kg/m^3}$, $\mu_\infty = 3.45\,\mathrm{mPa\cdot s}$ ⇒
$\tau_{\mathrm{ref}} \approx 17.25\,\mathrm{Pa}$, $\mathrm{Re} \approx 3.8$,
$\mathrm{Cu} \approx 1.7\times10^4$. Full derivation and dimensionless groups
(Re, Cu, β, n, φ, a/h₁, Ca_cell, Pe): [models/star-units.md](../models/star-units.md).

## A case = geometry + model + backend (+ run settings)

Every run is a **case**: one [geometry](plugins.md) plug-in (e.g. `G4` with its
parameters), one physics **model** (single-phase V1/V2 or Euler–Euler V4 with named
closures), one solver **backend** (OpenFOAM case writer/runner, or the FEniCSx
stationary solver), plus run settings. In code today the model+settings live in
`hemoflow.EulerEulerConfig` (with presets `v1_newtonian`, `v2_carreau`, `v4_wu`,
`comsol_solid`); the target `Case` dataclass composition is specified in the
[architecture](../design/ARCHITECTURE_v0.3.md).

```python
import hemoflow
cfg = hemoflow.EulerEulerConfig.v4_wu(re_p=12.0, d_hat=0.063, phi_in=0.35, k_star=2100.0)
```

## Plug-ins

Geometry domain, physics closures and (in the target architecture) backend and ML model
are independent **plug-ins**, resolved either by registered name or by passing a callable
directly — see [plugins.md](plugins.md) for usage and
[contributing-plugins.md](../contributing-plugins.md) for writing your own.

## Results and provenance

A solve returns a `FlowResult`: fields on the native mesh plus a resampled regular grid
(with mask), scalars (Δp*, reattachment $x_r$, CFL thickness, …), a convergence record
(error estimate, steps, status `ok` / `not_converged` / `unbounded`) and provenance
(code version, plug-in names + parameters). `res.summary()` prints the scalars,
`res.to_npz(path)` writes the arrays, `res.plot_streamlines_with_rbcs()` visualises
RBC advection along streamlines weighted by φ (the explorer's CFL view).
