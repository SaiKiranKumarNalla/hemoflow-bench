# hemoflow documentation

Single source of documentation for the `hemoflow` library, the microfluidic corpus and the
interactive explorer. Start at the [user guide](user-guide/install.md) or the
[README](../README.md) at the repo root.

## User guide

| Page | Contents |
|---|---|
| [Install](user-guide/install.md) | `pip` install, the FEniCSx/Docker backend environment, CLI, tests |
| [Concepts](user-guide/concepts.md) | Star units, case = geometry + model + backend, results and provenance |
| [Plug-ins](user-guide/plugins.md) | The plug-in registry, the G1–G13 + KG geometry catalogue, built-in closures |

## Models (physics)

| Page | Contents |
|---|---|
| [models/](models/README.md) | Index of the physics pages (reorganised from the former `2-theory` / `3-methods` chapters) |
| [Star units and dimensionless groups](models/star-units.md) | Scales, Re / Cu / β / φ groups, nondimensional equations |
| [Single-phase model (M1; V1/V2)](models/single-phase.md) | Generalized-Newtonian flow, Carreau/Casson/Quemada, Poiseuille reference |
| [Two-phase models (M2; V3/V4)](models/two-phase.md) | Mixture + Phillips migration, Euler–Euler with Wu 2015 closures, wall lift, CFL, steady FEniCSx formulation |
| [Post-processing metrics](models/post-processing.md) | Shear windows, time-aware dose, hemolysis index, encapsulation index |
| [Blood rheology and patient vector](models/blood-rheology.md) | Synthetic patient blood vector, Hct ranges, φ-dependent viscosity, carrier fluids |
| [Hierarchy, surrogates, corpus design](models/hierarchy.md) | Fidelity levels L0–L3, surrogates S0–S2, Monte-Carlo, corpus tiers and run counts |

## Validation, data, roadmap

| Page | Contents |
|---|---|
| [Validation](validation.md) | Replicated benchmarks, verified constants, assumption register, GCI studies |
| [Data](data.md) | Corpus cards (current V1/V2/V4 corpus G1–G13; legacy M1 corpus), NPZ schema, figure index |
| [Roadmap](roadmap.md) | 3D geometries, arteries, PINN/PINO, six new microfluidic families |

## Background and history

| Page | Contents |
|---|---|
| [The problem: RBC drug carriers and shear](problem.md) | Motivation and research question |
| [The 2023 COMSOL study (Nalla & Gereige)](comsol-2023.md) | The original Euler–Euler study that started this project |
| [The data-scaling bottleneck](scaling.md) | Cost of high-fidelity data and why surrogates are needed |
| [Literature and references](literature.md) | Literature review and reference list |
| [Design decisions log](decisions.md) | Dated modelling and engineering decisions |
| [Glossary](glossary.md) | Terms |

## Extending hemoflow

| Page | Contents |
|---|---|
| [Contributing plug-ins](contributing-plugins.md) | Write a geometry / closure / backend / surrogate plug-in; entry-point group `hemoflow.plugins` |
| [Architecture v0.3](design/ARCHITECTURE_v0.3.md) | Package layout, plug-in contracts (protocols), rules |

## Figures and animations

Figures: [`figures/`](figures/) · Animations: [`animations/`](animations/)
