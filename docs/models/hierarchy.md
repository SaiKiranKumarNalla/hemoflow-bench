# Multi-fidelity corpus design and next extensions

How the `hemoflow` simulation corpus is structured, nondimensionalized, and stored, followed by planned 3D and surrogate extensions.

---

## 1. Completed 2D corpus (`G1`–`G13`)

Every design in the paired corpus fixes a geometry family + shape parameters, inlet height $h_1 \in [80, 150]\,\mu\mathrm{m}$, inlet haematocrit $\phi_{\mathrm{in}} \in [0.01, 0.60]$ (including diluted buffer device regimes $\phi \le 0.10$ and clinical anchors $0.30 / 0.445 / 0.55$), and nominal wall shear $\tau_w \in [2, 150]\,\mathrm{Pa}$ ($\mathrm{Re}_p \in [0.73, 59]$), solved on paired meshes in three physics tiers:

| Variant | Physics model | Solver backend | Completed runs (`G1`–`G13`) |
|---|---|---|---|
| **`V1` (`N`)** | Newtonian with $\mu_{\mathrm{eff}}(\phi, 3U/h_1)$ (Quemada) | OpenFOAM ESI v2306 `simpleFoam` | **380** (`380 / 380 ok`) |
| **`V2` (`GN`)** | Quemada-fitted Bird–Carreau ($\lambda = 0.110\,\mathrm{s}$) | OpenFOAM ESI v2306 `simpleFoam` | **379** (`P_G3_B007_GN` hit a pressure residual plateau at `3.65e-5` and is excluded) |
| **`V4` (`EE-full`)** | Wu two-phase Euler–Euler + Saffman + two-wall Abkarian lift + non-local Phillips | FEniCSx v0.9.0 (`ComsolStationary`) | **380** (`380 / 380 ok`) |

Total converged corpus runs: **1,139** across 13 families (`G1`: 6, `G2`: 81, `G3`: 80, `G4`–`G7`: 81 each, `G8`–`G13`: 108 each). Legacy exploratory runs (`M1`: 366 ok / 384 designed over `G2`–`G7`, GCI level-1..3 studies, and `KG` validation runs) are archived separately ([data.md](../data.md)).

### Nondimensional formulation & sampling rules
- **Common reference scale across paired variants:** carrier viscosity $\mu_{\mathrm{ref}} = \mu_c$ ($\mu_p = 0.96\text{ mPa}\cdot\mathrm{s}$ at $\phi > 0.1$; buffer $1.1\text{–}1.7\text{ mPa}\cdot\mathrm{s}$ at $\phi \le 0.1$), length $h_1$, speed $U_{\mathrm{mean}}$, density $\rho_p$.
- **Confinement guard:** $\hat{d} = d_{\mathrm{RBC}}/h_1 \le 0.1$ ($h_1 \ge 80\,\mu\mathrm{m}$ for $d_{\mathrm{RBC}} = 8\,\mu\mathrm{m}$) to stay within the continuum two-fluid assumption.
- **Mesh independence:** 3-level Roache GCI ($r = 1.5, F_s = 1.25$) over `G2`–`G7`; FEniCSx `V4` reuses the graded quad topology of `hemoflow/mesh/graded.py` so cells resolve the near-wall cell-free layer.

### Stored fields & web bundle
Each trimmed run archive (`.npz`) stores:
- Fixed resampled regular grid + boolean fluid mask: `grid_x`, `grid_y`, `grid_mask`, `grid_ux`, `grid_uy`, `grid_p` (and `grid_phi` in `V4`),
- Native cell/DOF fields (`x_star`, `y_star`, `U_star`, `p_star`, `phi`),
- Full metadata, physical scales, boundary conditions, and scalar QoIs ($\Delta p^*$, $x_r/h_1$, CFL thickness, window fractions, $\phi_{\min/\max}$, wall shear, slip).

The interactive [GitHub Pages explorer](https://saikirankumarnalla.github.io/hemoflow-bench/) serves these 1,139 runs compressed to 8-bit quantized arrays inside `site/data/G1.bin.gz`–`G13.bin.gz` (`19 MB` total via `scripts/build_web_bundle.py`).

---

## 2. Surrogates & post-processing quantities

The multi-fidelity ML benchmarks (`hemoflow/ml/`, `benchmarks/tasks/`) target:
- **Inputs:** geometry family & shape vector (or SDF/mask), $(\mathrm{Re}, \phi_{\mathrm{in}}, h_1, \hat d)$, and physics variant,
- **Scalar QoIs (`T1`):** $\Delta p^*$, reattachment length $x_r/h_1$, CFL thickness $\delta/h_1$, flux-weighted shear window fraction $f_{\mathrm{window}}$, $\max \tau_w^*$, outlet $\bar\phi$,
- **2D fields (`T2`–`T5`):** $(u_x^*, u_y^*, p^*, \phi)$, multi-fidelity transfer (`V1 → V4`), and PDE-residual-regularized operators (`Re (u·∇)u = −∇p* + ∇²u`, `∇·u = 0`).

Splits are strictly grouped **by design ID** (`V1`/`V2`/`V4` of the same geometry never leak across train/val/test) and evaluated with random and leave-one-family-out (LOFO) protocols.

---

## 3. Planned future extensions (`docs/roadmap.md`)

Interfaces for these stages exist in the library, with simulation campaigns still to come:

| Level / Stage | Description | Package location |
|---|---|---|
| **3D / 2.5D channels** | Finite-depth extrusion & STL/STEP import | `hemoflow/geometry/volumetric/` |
| **Arteries / vascular geometries** | Centreline / STL geometries & physiological vascular BCs | `hemoflow/geometry/vascular/` |
| **Cell-resolved calibration (`L3`)** | Deformable 2D/3D LBM-IBM benchmarks to calibrate pore-opening/CFL constants against discrete RBC membranes | Planned (`S2` multi-fidelity delta learning + `MC-2` uncertainty over synthetic patient vectors) |
