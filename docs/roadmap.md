# Roadmap

Status of the library (see the [architecture](design/ARCHITECTURE_v0.3.md) for the target
layout and plug-in contracts, and [validation](validation.md) / [data](data.md) for what is
already run).

## Done

- **2D/2.5D microfluidic corpus + validation.** Geometry families G1–G13 + KG
  (`hemoflow.geometries`), plug-in closures, and the corpus of **1,139 runs** across
  G1–G13 in three variants — `V1` Newtonian (OpenFOAM), `V2` Bird–Carreau (OpenFOAM),
  `V4` Wu Euler–Euler + Saffman + two-wall lift + non-local Phillips (FEniCSx) — explored
  interactively in the [web explorer](https://saikirankumarnalla.github.io/hemoflow-bench/).
  Validation against published benchmarks (plane Poiseuille, Karino–Goldsmith tube via
  Wu 2015 at Re 12.2/37.8, GCI mesh-independence studies): [validation](validation.md).
- Legacy single-phase M1 corpus (384 designed / 366 ok runs, six families): [data](data.md).

## Next

| Item | Scope | Where |
|---|---|---|
| **3D volumetric geometries** | Extrusion of the 2D families to 2.5D/3D (depth), STL/STEP import | `hemoflow/geometry/volumetric/` (stub now) |
| **Arteries / vascular geometries** | Centreline or STL import, inlet/outlet tagging | `hemoflow/geometry/vascular/` (stub now) |
| **PINN / PINO** | PDE residuals generated from the same `physics/` models the solvers use; surrogate plug-ins (MLP, FNO, MGN); optional PhysicsNeMo bridge | `hemoflow/ml/` |
| **6 new microfluidic families** | Six additional geometry families beyond G1–G13 | `hemoflow/geometry/microfluidic/` |
| 3D high-fidelity set + surrogates S0/S1/S2 | Small 3D LBM (L2) set, multi-fidelity surrogates, Monte-Carlo uncertainty, robust inverse design per synthetic patient vector | [models/hierarchy.md](models/hierarchy.md) |

Release rule: the public repo ships 2D/2.5D plus the generic 3D/vascular interfaces;
no CASSOULET and no scanner parameters (see
[architecture](design/ARCHITECTURE_v0.3.md) → Rules).
