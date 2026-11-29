# hemoflow v0.3 — architecture (one library, plug-in / plug-out)

Goal: a single installable library for blood-flow simulation + data + physics-ML, where **geometry domain, physics model,
solver backend and ML model are independent plug-ins**. Today: 2D/2.5D microfluidics (corpus done). Next weeks: 3D
geometries, arteries, PINNs/PINO. Nothing outside `hemoflow/` is library code; top-level folders are examples, docs,
benchmarks data recipes, site.

## Package layout (target)
```
hemoflow/
  core/          registry.py (plugin registry + entry points "hemoflow.plugins"), units.py (star scaling, physical<->star),
                 config.py (pydantic-free dataclasses: Case = Geometry + Model + Backend + Run settings), io.py (npz/manifest
                 schema, versioned), errors.py
  geometry/      base.py (Geometry protocol), microfluidic/ (G1–G13 builders, 2D + optional depth for 2.5D),
                 volumetric/ (3D: extrusion of 2D families, STL/STEP import — stub now), vascular/ (arteries:
                 centreline/STL import, inlet/outlet tagging — stub now)
  mesh/          base.py (MeshSpec), blockmesh.py (OpenFOAM writer), dolfinx.py (lazy import), gmsh.py (lazy)
  physics/       base.py (Model protocol: fields, parameters, residual hooks), single_phase/ (newtonian, carreau, quemada),
                 two_phase/ (euler_euler_wu: V4; mixture: experimental), closures/ (viscosity, drag, lift, wall_lift,
                 migration, depth_drag) — each closure is a registered plug-in
  backends/      base.py (Backend protocol: prepare(case) -> run() -> FlowResult), openfoam/ (case writer, runner),
                 fenicsx/ (formulation, COMSOL-style stationary solver, transient), lazy heavy imports only here
  post/          shear windows, time-aware dose/exposure, Giersiepen HI, CFL thickness, encapsulation index, profiles
  campaign/      design sampling (paired, GCI), batch runner (local / docker / VM-agnostic), manifest, GCI (Roache)
  data/          corpus dataset (load npz + manifest, masks, normalisation), export (HF/Kaggle), torch adapter (optional)
  ml/            base.py (Surrogate protocol: fit/predict on Dataset), surrogates/ (mlp, fno, mgn adapters),
                 pinn/ (PDE residuals generated from physics/ models — the same equations as the solvers),
                 bridges/physicsnemo.py (optional)
  validation/    benchmarks as code: poiseuille, carreau_channel, karino_goldsmith, wu2015_zhao, gracka2022
                 (each: geometry + model + reference data + metric + tolerance)
  cli.py         `hemoflow run case.yaml | list-plugins | validate <benchmark> | corpus <cmd>`
examples/  docs/  site/  tests/ (mirror package)  recipes/ (corpus designs jsonl, VM scripts) 
```

## Contracts (Protocols) — every contributor codes against these; do not change without the maintainer
- `Geometry`: `name`, `dim` (2 | 3), `params: dict`, `build_spec(level) -> MeshSpec`, `boundary_tags() -> dict[str,int]`,
  `metadata() -> dict` (domain: "microfluidic" | "vascular", depth_um or None).
- `Model`: `name`, `fields` (e.g. ("u","p") or ("u","w","p","phi")), `parameters: dataclass`, `star_groups(case) -> dict`,
  `residual(backend_ctx) -> object` (backend-specific; FEniCSx returns a UFL form), `pde_residual_torch(...)` optional for PINN.
- `Backend`: `name`, `supports(model, geometry) -> bool`, `run(case, workdir) -> FlowResult`.
- `FlowResult`: fields on native mesh + resampled grid (+mask), scalars (Δp*, x_r, CFL…), convergence record
  (error estimate, steps, status ok|not_converged|unbounded), provenance (code version, plug-in names + params).
- `Surrogate`: `fit(dataset, cfg)`, `predict(case_or_inputs) -> fields`, `save/load`.
- Registry: `register(kind, name)(obj)`; kinds = geometry, model, closure.<type>, backend, post, surrogate, benchmark;
  third-party packages plug in via entry points group `hemoflow.plugins`.

## Rules
- Physics is frozen at the corpus model (RELEASE_T20 + T25): refactor must be behaviour-preserving; golden tests compare
  new vs old outputs on Poiseuille, KG, Wu D2 low (Δp*, φ slices) within 1e-6 relative.
- Host-safe import: `import hemoflow` never imports dolfinx/ufl/petsc/torch; heavy deps imported lazily in backends/ml.
- Old top-level folders (`campaign/ cfd/ rbc/ pinn/ tools/`) become thin deprecated shims or move to `recipes/`/`archive/`;
  remove only after the golden tests pass.
- Release rule: public repo = 2D/2.5D + generic 3D/vascular interfaces; no CASSOULET, no scanner parameters.
- No AI or tool names in public files; commits by the owner only (automation never pushes).
