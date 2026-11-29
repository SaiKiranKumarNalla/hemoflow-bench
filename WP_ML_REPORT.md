# WP-ML report — hemoflow/ml + hemoflow/validation (branch wp/ml)

## Tree (new / changed)

```
hemoflow/
  ml/
    __init__.py            host-safe; lazy subpackage access (no torch at import)
    base.py                Dataset (inputs, fields, mask) + Surrogate protocol
                           (fit/predict/save/load) + pickle helpers + npz round-trip
    surrogates/
      mlp.py               scalar-output baseline: design params -> dp*, window fractions (lazy torch)
      fno.py               FNO2d adapter for (n, ny, nx) grid fields, masked MSE (lazy torch)
      mgn.py               Mesh Graph Network adapter via optional physicsnemo (lazy; NotImplementedError)
    pinn/
      residuals.py         PDE residuals written ONCE: single-phase Navier-Stokes (star units,
                           viscous-scaled p*) + Carreau stress form + normalized-coords channel Stokes
      problem.py           ported from top-level pinn/problem.py (geometry import switched to
                           hemoflow.geometries.builders; repo root one level deeper)
      pinn.py              ported from pinn/pinn.py; pde_residuals delegates to residuals.py
      evaluate.py          ported from pinn/evaluate.py; legacy campaign/rbc imports moved inside functions
      microchannel.py      ported from pinn/microchannel.py; pde_residuals delegates to residuals.py
    bridges/
      physicsnemo.py       optional adapter stub (documented interface, NotImplementedError)
  validation/
    base.py                Reference / Case / Benchmark / records, registry "benchmark" kind
                           (added at runtime; registry.py untouched), AnalyticBackend, metric fns
    poiseuille.py          G1 + v1_newtonian vs analytic u*=6y(1-y), dp*/dx=-12 (gate rel L2 < 2 %)
    carreau_channel.py     G1 + Bird-Carreau (Cho & Kensey constants) vs 1D shooting reference
    karino_goldsmith.py    KG wedge (d1=151 um, E=3.3377, Re 12.2) vs x_r/d1 = 1.5232 (gate 15 %)
    wu2015_zhao.py         G2 E=2 Re 12.2 vs x_r/h1 = 3.0667 (CHECK, not comparable)
    gracka2022.py          hyperbolic contractions A/B vs CFL 5 / 35 um at Ht 5 %
pinn/                      thin shims re-exporting hemoflow.ml.pinn.* (6 files)
tests/ml/                  test_base, test_surrogates, test_bridges, test_pinn_port
tests/validation/          test_benchmarks
```

## Moves

- Top-level `pinn/` code moved to `hemoflow/ml/pinn/`; `pinn/*` now re-export it, so
  `from pinn.problem import ...`, `from pinn.pinn import ...`, `from pinn.microchannel import ...`
  etc. keep working (shim-identity asserted in tests/ml/test_pinn_port.py).
- PDE residuals consolidated in `hemoflow/ml/pinn/residuals.py` (NS + Carreau + channel Stokes);
  both `pinn.pde_residuals` and `microchannel.pde_residuals` delegate to it. `grad()` returns
  zeros for constant intermediates (autograd detaches e.g. the x-derivative of `v = 0`),
  which keeps the exact-Poiseuille zero-residual checks working on current torch.
- Reference numbers for the benchmarks were taken only from `docs/`, `tests/` and cited repo
  files (`cfd/openfoam/*.txt`, `cfd/openfoam/carreau_1d.py`); each `Reference.source` records
  where the number comes from. The Carreau 1D reference is recomputed from the sourced
  Cho & Kensey constants and matches the recorded 1D ref (u_max = 0.37431 m/s, G = 4.1890e6 Pa/m).
- The `"benchmark"` registry kind is added at runtime by `hemoflow.validation.base.ensure_benchmark_kind()`
  because `hemoflow/registry.py` is frozen by the workplan; the five benchmarks register via
  `register_benchmark` / `registry.register_plugin("benchmark", ...)`.

## Tests

`python3 -m pytest -q` (rbc-shear-surrogate venv): **218 passed, 20 skipped, 1 failed** —
baseline was 183 passed / 20 skipped / 1 failed; the failure is the pre-existing
`tests/test_microchannel_pinn.py::test_trained_pinn_matches_poiseuille` (needs
`results/pinn/results.json` from a training run). New: 35 tests in tests/ml + tests/validation,
including a subprocess check that `import hemoflow` / `hemoflow.ml` / `hemoflow.validation`
never import torch or dolfinx. torch-dependent surrogate/PINN tests `importorskip("torch")`;
physicsnemo-dependent paths assert the documented NotImplementedError.

## Open issues

- `wu2015_zhao` is a CHECK benchmark: Zhao 2008 is a 3D rectangular channel with RBC depletion;
  a 2D single-phase model cannot reproduce x_r/h1 = 3.0667 (our planar run gives 0.536) —
  recorded honestly as pass/fail against the cited reference with tol 10 %.
- `karino_goldsmith` / `gracka2022` need a real 2D/axisymmetric or two-fluid backend
  (OpenFOAM/FEniCSx); on this host they return `skipped` records from the analytic backend.
  The Re 37.8 KG case (x_r/d1 = 4.7351) is documented in karino_goldsmith.RE37 but not a case yet.
- `gracka2022` geometry `hyperbolic_contraction` is the external Rodrigues-2016 chip, not a
  built-in G-family; physical params are carried in `geometry_params` from docs/2-theory.md.
- MGN (physicsnemo) and the PhysicsNeMo bridge are documented stubs: NotImplementedError until
  physicsnemo is installed.
- `hemoflow/__init__.py` does not import `hemoflow.ml` / `hemoflow.validation` (frozen file);
  import them explicitly (`import hemoflow.ml`, `import hemoflow.validation`).
