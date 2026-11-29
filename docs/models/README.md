# Models (physics)

The physics pages of the handbook, reorganised from the former numbered chapters
`2-theory.md` (theory) and `3-methods.md` (methods). No equations or numbers were changed —
sections were moved, not rewritten.

| Page | Contents | Former location |
|---|---|---|
| [Star units and dimensionless groups](star-units.md) | Scales, dimensionless groups (Re, Cu, β, n, φ, a/h₁, Ca_cell, Pe), nondimensionalization | `2-theory.md` §1, tutor-mode section, authoritative §1/§3 |
| [Single-phase model (M1; corpus V1/V2)](single-phase.md) | Generalized-Newtonian momentum balance, viscosity laws (Newtonian, Carreau–Yasuda, Casson, Quemada), BCs, plane Poiseuille reference | `2-theory.md` §2, authoritative §2 |
| [Two-phase models (M2; corpus V3/V4)](two-phase.md) | Mixture model + Phillips migration flux, Euler–Euler two-fluid, Wu et al. 2015 closures (verbatim transcription), steady FEniCSx V3/V4 formulation, deformability wall lift, CFL | `2-theory.md` §4–§6, authoritative §5, Wu 2015 section, FEniCSx section, CFL section |
| [Post-processing metrics](post-processing.md) | Shear-stress field, shear windows, time-aware dose, Giersiepen hemolysis, encapsulation index | `2-theory.md` §3, authoritative §4 |
| [Blood rheology and the patient blood vector](blood-rheology.md) | Synthetic patient vector, rheology laws, clinical Hct ranges, φ-dependent viscosity (Quemada), carrier fluids | `2-theory.md` Blood models; Haematocrit ↔ rheology |
| [Model hierarchy, surrogates and corpus design](hierarchy.md) | Fidelity levels L0–L3, Monte-Carlo plans, surrogates S0–S2 and their math form, data schema, compute, corpus tiers V1–V4 and canonical run counts, particulate comparison models M3 | `3-methods.md` (whole), `2-theory.md` authoritative §6–§8 |

Related: [validation](../validation.md) (benchmarks as replicated numbers), [data](../data.md)
(corpus cards), [concepts](../user-guide/concepts.md) (star units and the case = geometry +
model + backend view), [contributing plug-ins](../contributing-plugins.md).
