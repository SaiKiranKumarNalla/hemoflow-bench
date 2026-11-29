# Install

## Python library (host-safe)

```bash
pip install -e .          # NumPy/SciPy only: registry, G1–G13 geometries, closures, CLI
pip install -e ".[viz]"   # + matplotlib for plotting helpers
pip install -e ".[dev]"   # + pytest, ruff
```

`import hemoflow` never imports dolfinx/ufl/basix/petsc4py/mpi4py or torch — heavy
dependencies are imported lazily, only inside the FEniCSx solve/mesh entry points
(`hemoflow.backends.fenicsx.formulation`, `hemoflow.backends.fenicsx.stationary`,
`hemoflow.mesh.graded.build_dolfinx_mesh` / `from_gmsh`) and the optional ML
adapters. Everything else (geometry builders, graded mesher, closure registry, configs,
CLI) runs on a plain host.

## FEniCSx backend (dolfinx)

The FEniCSx solve/mesh backend is intentionally **not** a pip dependency. Use the
`dolfinx/dolfinx:v0.9.0` Docker image (or a conda-forge dolfinx environment) and run
`hemoflow` inside it:

```bash
docker run -it --rm -v "$PWD:/work" -w /work dolfinx/dolfinx:v0.9.0 bash
pip install -e .
hemoflow solve G4 --re 12 --phi-in 0.35 --out run.npz
```

## Command-line interface

```bash
hemoflow list-plugins                          # registered geometry / closure / bc plug-ins
hemoflow inspect-geometry G4 --refine 0.5     # metadata + host-safe graded mesh for a family
hemoflow solve G4 --re 12 --out run.npz        # FEniCSx Euler–Euler solve (needs dolfinx)
hemoflow build-web-bundle --src <corpus_flowfields> --out site/data   # rebuild the explorer data
```

## Tests

```bash
pytest          # testpaths = tests/ (see pyproject.toml)
```

## Layout rule

Nothing outside `hemoflow/` is library code; the top-level folders are examples, docs,
benchmark data recipes and the site (see the [repo map](../../README.md#repo-map) and the
[architecture](../design/ARCHITECTURE_v0.3.md)).
