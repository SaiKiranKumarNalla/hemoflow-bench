# Contributing plug-ins

`hemoflow` is plug-in / plug-out: **geometry domain, physics model, solver backend and ML
model are independent plug-ins**. The contracts below are specified in the
[architecture v0.3](design/ARCHITECTURE_v0.3.md); the in-process registry is
`hemoflow.core.registry`.

Third-party packages plug in via the **entry-point group `hemoflow.plugins`**; inside a
process you register with the decorators below.

## Registry API (works today)

```python
import hemoflow

hemoflow.register_plugin(kind, name)(obj)      # kinds: "viscosity","drag","lift",
                                                # "migration","geometry","bc"
@hemoflow.register_viscosity("my_mu")           # per-kind decorators
@hemoflow.register_drag("my_drag")
@hemoflow.register_lift("my_lift")
@hemoflow.register_migration("my_migration")
@hemoflow.register_geometry("MYCHIP", name=..., topology=..., params=[...])
@hemoflow.register_bc("my_bc")

hemoflow.get_plugin(kind, name_or_callable)     # resolves a name OR a callable
hemoflow.list_plugins(kind=None)
```

Config fields (e.g. `EulerEulerConfig.viscosity`) accept **either** a registered name
(`str`) **or** a direct callable — both are resolved by `get_plugin`.

## Closure plug-in (viscosity / drag / lift / migration)

A closure is a plain callable. The built-ins live in `hemoflow/closures/` and show the
call signatures (e.g. `viscosity(phi, gdot, ...)`, `drag(phi, d_hat, ...)`,
`lift(phi, re, d_hat, gdot, D_u, slip, ...)`, `migration(phi, gdot, grad_gdot, grad_phi,
dlnmu, a, ...)`).

```python
@hemoflow.register_viscosity("my_mu")
def my_mu(phi):
    return 1.0 + 2.5 * phi          # mu_hat(phi) in star units

cfg = hemoflow.EulerEulerConfig(re_p=12.0, d_hat=0.063, phi_in=0.35, viscosity="my_mu")
# or directly: viscosity=my_mu
```

## Geometry plug-in

`@register_geometry(key, **metadata)` stores metadata (`name`, `topology`, `params` —
each param a dict `name/label/default/min/max[/step][/int]`, used by the CLI and the web
bundle) and registers a builder `builder(params, level) -> MeshSpec`:

```python
import hemoflow
from hemoflow.geometry.microfluidic.builders import build_geometry

@hemoflow.register_geometry(
    "G2S", name="Scaled expansion", topology="1 -> 1",
    params=[{"name": "E", "label": "expansion E (h1)", "default": 3.0, "min": 1.5, "max": 4.0}],
)
def g2_scaled(params, level: int = 1):
    spec = build_geometry("G2", params, level=level)   # reuse a built-in family
    return spec._replace(family="G2S")                  # MeshSpec is a frozen dataclass
```

Build a full family from blocks/patches with the dataclasses in
`hemoflow.geometry.microfluidic.builders` (`MeshSpec`, `Block2D`, `PatchSpec`, `Point2D/Point3D`,
`ArcEdge`); boundary patches use the tags `INLET` / `OUTLET` / `WALL` from
`hemoflow.mesh.graded`. Host-safe check:
`hemoflow.mesh.graded.graded_mesh_arrays("G2S", {"E": 3.0})` must run without
dolfinx.

Target protocol (architecture): `Geometry` exposes `name`, `dim` (2 | 3), `params: dict`,
`build_spec(level) -> MeshSpec`, `boundary_tags() -> dict[str,int]`, `metadata() -> dict`
(domain `microfluidic` | `vascular`, `depth_um` or `None`).

## Backend plug-in (target)

`Backend`: `name`, `supports(model, geometry) -> bool`, `run(case, workdir) -> FlowResult`
(prepare → run). Heavy dependencies (dolfinx, OpenFOAM runner, …) are imported **lazily
inside the backend only** — `import hemoflow` must stay host-safe. `FlowResult` carries
fields on the native mesh + resampled grid (+mask), scalars (Δp*, x_r, CFL…), a
convergence record (`ok` | `not_converged` | `unbounded`) and provenance (code version,
plug-in names + params). The FEniCSx backend (`hemoflow/solver/stationary.py`) and the
OpenFOAM case writer (`cfd/`) are the in-repo references.

## Surrogate (ML) plug-in (target)

`Surrogate`: `fit(dataset, cfg)`, `predict(case_or_inputs) -> fields`, `save/load`.
PINN/PINO residuals are generated from the same `physics/` models the solvers use — one
set of equations for CFD and ML (see [architecture](design/ARCHITECTURE_v0.3.md) and
[models/two-phase.md](models/two-phase.md)).

## Rules

- Host-safe import: `import hemoflow` never imports dolfinx/ufl/petsc/torch.
- Physics is frozen at the corpus model (V4/Wu): behaviour-preserving refactors only;
  golden tests compare against the frozen outputs within 1e-6 relative.
- Do not change the contracts without the maintainer; commits are made by the owner only.
