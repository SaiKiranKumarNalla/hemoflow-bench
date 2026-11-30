# hemoflow

[![tests](https://github.com/SaiKiranKumarNalla/hemoflow-bench/actions/workflows/tests.yml/badge.svg)](https://github.com/SaiKiranKumarNalla/hemoflow-bench/actions/workflows/tests.yml) ![python](https://img.shields.io/badge/python-3.10%2B-blue) [![license](https://img.shields.io/badge/license-MIT-green)](LICENSE) ![runs](https://img.shields.io/badge/CFD%20runs-1,139-0072B2) ![families](https://img.shields.io/badge/geometry%20families-13-009E73)

**hemoflow** simulates red-blood-cell (RBC) suspensions in microfluidic channels and turns the results into
datasets for physics-informed machine learning. It is one library with plug-in/plug-out geometry, physics model,
solver backend and ML model.

> **Current setup: 2D microfluidics.** Every result in this repository is a 2D simulation in the channel-width plane
> of a microfluidic device (channels 80–150 µm wide, steady laminar flow, Re ≤ 60), across 13 channel shapes
> (G1–G13). 3D geometries, arteries and PINN/PINO surrogates are the next stages ([roadmap](docs/roadmap.md)) —
> the library already defines their interfaces, but no 3D or artery results are published yet.

> **How it was built:** The mathematical formulation and nondimensionalization ("star" units) were designed with a
> human in the loop. **Mistral Large 4** (via Mistral Vibe) wrote the solver code and executed the 1,139-run
> simulation corpus on sandboxed GCP SPOT CPU VMs (up to 32-vCPU `c2d-standard-32`), self-iterating on solver and
> convergence issues; **Gemini 4 Neon** and **Claude Opus 5.5** served as orchestrators and reviewers verifying
> physics and bugs, stepping in whenever an issue could not be resolved autonomously.

- **Interactive explorer (GitHub Pages):** [`https://saikirankumarnalla.github.io/hemoflow-bench/`](https://saikirankumarnalla.github.io/hemoflow-bench/) — geometry & flow/blood sliders across `G1`–`G13` (1,139 `V1` Newtonian / `V2` Bird–Carreau / `V4` Wu Euler–Euler runs), $u^*(y)$ / $\varphi(y)$ outlet profiles, and RBCs advected along RK4 streamlines weighted by $\varphi(x,y)$ to show the cell-free layer.
- **Documentation:** [`docs/index.md`](docs/index.md) — user guide, models, validation, data, roadmap, plug-in guide.

## Stages

| Stage | Setup | Status |
|---|---|---|
| **1** | **2D microfluidics** — G1–G13 channel shapes, V1 Newtonian / V2 Bird–Carreau / V4 two-phase Euler–Euler, validated against published benchmarks ([validation](docs/validation.md), [data](docs/data.md)) | ✅ done: 1,139 runs |
| 2 | 3D microfluidic channels (extrusion of the 2D families, STL import) | interface defined, runs next |
| 3 | Arteries (centreline / STL import, vascular boundary conditions) | interface defined |
| 4 | Physics-informed surrogates (PINN / PINO, neural operators) trained on stage 1–3 data | scaffold in `hemoflow.ml` |

## By the numbers

| | |
|---|---|
| CFD runs (all converged) | **1,139** = 380 designs × V1 Newtonian (380) / V2 Bird–Carreau (379) / V4 two-phase Euler–Euler (380) |
| Geometry families | **13** 2D microfluidic channel shapes (G1–G13) |
| Reynolds number | 0.73 – 59 (steady laminar) |
| Inlet haematocrit φ | 0.01 – 0.60 (diluted device blood → polycythaemia) |
| Nominal wall shear stress | 2 – 115 Pa (covers the 30–60 Pa encapsulation window) |
| Simulation compute | Orchestrated & executed by **Mistral Large 4** (Mistral Vibe) on sandboxed **GCP SPOT CPU VMs** (up to 32-vCPU `c2d-standard-32`; OpenFOAM v2306 & FEniCSx `dolfinx:v0.9.0` in Docker) |
| Plug-ins (built in) | 14 geometries · 4 physics models · 16 closures · 2 solver backends · 16 post-processing metrics · 5 validation benchmarks |
| Tests | 346 locally (327 on CI without torch), golden tests pin meshes and post-processing; CI on Python 3.10 and 3.12 |

![corpus statistics](docs/figures/stats_corpus.png)

*Regenerate with `python scripts/repo_stats.py` (reads `site/data/index.json`).*

## Install

```bash
pip install -e .     # host-safe: NumPy/SciPy only — registry, G1–G13 geometries, closures, CLI
```

FEniCSx backend: run inside the `dolfinx/dolfinx:v0.9.0` Docker image (or a conda-forge dolfinx
env); `import hemoflow` itself never imports dolfinx/torch. Details: [install](docs/user-guide/install.md).

## Quick start

```python
import hemoflow                                    # host-safe top-level import
hemoflow.list_plugins()                            # geometry / closure / bc plug-ins
cfg = hemoflow.EulerEulerConfig.v4_wu(re_p=12.0, d_hat=0.063, phi_in=0.35, k_star=2100.0)
params = {p["name"]: p["default"] for p in hemoflow.geometry_metadata("G4")["params"]}
nodes, cells, tags, min_dy = hemoflow.mesh.graded.graded_mesh_arrays("G4", params)
# FEniCSx backend (inside the dolfinx image):
# from hemoflow.backends.fenicsx.stationary import EulerEulerSolver
# res = EulerEulerSolver(cfg).solve("G4"); print(res.summary()); res.to_npz("run.npz")
```

```bash
hemoflow list-plugins
hemoflow inspect-geometry G4 --refine 0.5
hemoflow solve G4 --re 12 --phi-in 0.35 --out run.npz   # needs the dolfinx environment
```

## Plug-in example

```python
@hemoflow.register_viscosity("my_mu")             # add your own closure plug-in
def my_mu(phi):
    return 1.0 + 2.5 * phi

cfg = hemoflow.EulerEulerConfig(re_p=12.0, d_hat=0.063, phi_in=0.35,
                                viscosity="my_mu",              # by registered name ...
                                drag="wu_rusche_issa",         # ... or any built-in
                                lift="saffman_plus_twowall",
                                migration="phillips_nonlocal")
# cfg.viscosity = my_mu                            # ... or pass the callable directly
```

Geometry, backend and surrogate plug-ins, and the `hemoflow.plugins` entry-point group for
third-party packages: [contributing plug-ins](docs/contributing-plugins.md). Concepts (star units,
case = geometry + model + backend): [concepts](docs/user-guide/concepts.md).

## Repo map

| Path | What |
|---|---|
| `hemoflow/` | the library: plug-in registry, `G1`–`G13` + `KG` geometries & mesher, closures, FEniCSx solver, CLI |
| `cfd/` | OpenFOAM case generators and validated cases; FEniCSx two-fluid solver and benchmarks |
| `campaign/` | sampling designs, batch runners, grid-convergence (GCI) tooling, run manifests |
| `rbc/` | post-processing, dataset and evaluation library |
| `pinn/` | physics-informed neural-network benchmark on the corpus runs |
| `scripts/` | `build_web_bundle.py` — builds the explorer data bundle |
| `site/` | interactive GitHub Pages explorer (the `G1`–`G13` corpus) |
| `tools/portfolio/` | scripts that produce every figure and animation |
| `tests/` | unit and integration tests (`pytest`) |
| `docs/` | handbook: user guide, models, validation, data, roadmap, plug-in guide; figures and animations |

## Gallery

### Flow through the device families

Tracer particles advected in the simulated velocity field, coloured by the shear stress they experience
(the 30–60 Pa encapsulation band highlighted).

| Sudden expansion | Stenosis | Symmetric bifurcation |
|---|---|---|
| ![](docs/animations/anim01_particles_G2.gif) | ![](docs/animations/anim01_particles_G3.gif) | ![](docs/animations/anim01_particles_G4.gif) |
| **Asymmetric bifurcation** | **Serpentine** | **Network cell** |
| ![](docs/animations/anim01_particles_G5.gif) | ![](docs/animations/anim01_particles_G6.gif) | ![](docs/animations/anim01_particles_G7.gif) |

Full-HD versions: [`docs/animations/`](docs/animations/) (MP4).

### Fields, validation and convergence

![The 13 microfluidic geometry families](docs/figures/fig00_families.png)
![Geometry parameter ranges](docs/figures/fig01_geometries.png)
![Velocity fields](docs/figures/fig02_velocity_fields.png)
![Shear-rate fields of 2D V1 runs](docs/figures/fig03_shear_fields.png)

| Validation (Karino–Goldsmith tube vs Wu 2015) | Grid convergence (GCI) |
|---|---|
| ![](docs/figures/fig07_validation_kg.png) | ![](docs/figures/fig06_gci.png) |

| 2023 COMSOL study (Nalla & Gereige) | Data-scaling: cost per run |
|---|---|
| ![](docs/figures/fig09_comsol_2023.png) | ![](docs/figures/fig10_data_scaling.png) |

All figures and captions: [`docs/data.md`](docs/data.md).

## Credits

- **Sai Kiran Kumar Nalla** — author; 2023 COMSOL work and all simulation campaigns.
- **Elio Gereige** — co-author of the 2023 COMSOL study; credited wherever its figures or results appear ([2023 study](docs/comsol-2023.md)).

## Licence

MIT — see [LICENSE](LICENSE).
