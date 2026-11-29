# hemoflow

**One installable library for blood-flow simulation + data + physics-ML, with plug-in/plug-out
geometry · physics model · solver backend · ML surrogate.** Today: 2D/2.5D microfluidics across
13 geometry families (corpus done, validated). Next: 3D, arteries, PINN/PINO.

- **Interactive explorer (GitHub Pages):** [`https://saikirankumarnalla.github.io/hemoflow-bench/`](https://saikirankumarnalla.github.io/hemoflow-bench/) — geometry & flow/blood sliders across `G1`–`G13` (1,139 `V1` Newtonian / `V2` Bird–Carreau / `V4` Wu Euler–Euler runs), $u^*(y)$ / $\varphi(y)$ outlet profiles, and RBCs advected along RK4 streamlines weighted by $\varphi(x,y)$ to show the cell-free layer.
- **Documentation:** [`docs/index.md`](docs/index.md) — user guide, models, validation, data, roadmap, plug-in guide.

## Status

| Done | Next |
|---|---|
| 2D/2.5D microfluidic corpus: families `G1`–`G13`, variants `V1`/`V2`/`V4` (1,139 runs), validated against published benchmarks — [validation](docs/validation.md), [data](docs/data.md) | 3D volumetric geometries, arteries, PINN/PINO surrogates, 6 new microfluidic families — [roadmap](docs/roadmap.md) |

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

![Geometries](docs/figures/fig01_geometries.png)
![Velocity fields](docs/figures/fig02_velocity_fields.png)
![Shear-stress fields with the encapsulation window](docs/figures/fig03_shear_fields.png)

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
