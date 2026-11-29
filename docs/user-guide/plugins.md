# Plug-ins

`hemoflow` resolves every extension point two ways, interchangeably: by **registered
name** (`str`) or by **direct callable / instance**. Inspect the registry from Python or
the CLI:

```python
import hemoflow
hemoflow.list_plugins()          # dict: kind -> sorted names
```

```bash
hemoflow list-plugins
hemoflow inspect-geometry G4 --refine 0.5 --param theta_deg=60
```

Registry kinds: `viscosity`, `drag`, `lift`, `migration`, `geometry`, `bc`.

## Built-in closures

| Kind | Registered names |
|---|---|
| viscosity | `newtonian`, `bird_carreau`, `quemada`, `krieger`, `wu_high_shear`, `wu_shear_thinning` |
| drag | `wu_rusche_issa`, `schiller_naumann` |
| lift | `saffman`, `saffman_plus_twowall`, `abkarian_wall`, `abkarian_twowall`, `none` |
| migration | `phillips_local`, `phillips_nonlocal`, `none` |

Use them by name in a config, or pass your own callable:

```python
cfg = hemoflow.EulerEulerConfig.v4_wu(re_p=12.0, d_hat=0.063, phi_in=0.35, k_star=2100.0)
cfg2 = hemoflow.EulerEulerConfig(re_p=12.0, d_hat=0.063, phi_in=0.35,
                                 viscosity="quemada", drag="wu_rusche_issa",
                                 lift="saffman_plus_twowall", migration="phillips_nonlocal")

@hemoflow.register_viscosity("my_mu")        # plug in a custom closure
def my_mu(phi):
    return 1.0 + 2.5 * phi
cfg3 = hemoflow.EulerEulerConfig(re_p=12.0, d_hat=0.063, phi_in=0.35, viscosity="my_mu")
# ... or skip the registry and pass the function itself: viscosity=my_mu
```

## Geometry catalogue (G1–G13 + KG)

All in star units ($h_1 = 1$); boundary tags `INLET` / `OUTLET` / `WALL`
(`hemoflow.geometries.mesher`).

| ID | Name | Topology | Parameters (default, range) |
|---|---|---|---|
| G1 | Straight microchannel | 1 → 1 | `L_ratio` (20, 10–30) |
| G2 | Sudden symmetric expansion | 1 → 1 | `E` (3.0, 1.5–4.0), `L_in`, `L_out_ratio` |
| G3 | Stenosis (symmetric constriction) | 1 → 1 | `throat_ratio` (0.5, 0.3–0.8), `L_t` (2, 1–5), `fillet_r`, `L_in`, `L_out_ratio` |
| G4 | Symmetric Y-bifurcation | 1 → 2 | `theta_deg` (45, 20–90), `daughter_ratio` (0.75, 0.5–1), `fillet_r`, `L_in`, `L_out_ratio` |
| G5 | Asymmetric Y-bifurcation | 1 → 2 | `width_ratio` (0.75, 0.5–1), `theta_deg` (60, 30–90), `fillet_r`, `L_in`, `L_out_ratio` |
| G6 | Serpentine U-bends | 1 → 1 | `Rc_ratio` (3.5, 1.5–6), `n_bends` (2, 1–4), `L_straight` (2, 0.5–6), `L_in`, `L_out_ratio` |
| G7 | Expansion chamber + Y-split | 1 → 2 | `E` (2.0, 1.5–4), `theta_deg` (55, 20–90), `L_mid` (4, 2–8), `L_in`, `L_out_ratio` |
| G8 | Cosine Venturi nozzle | 1 → 1 | `throat_ratio` (0.7, 0.50–0.85), `L_conv` (2.5, 1.5–4), `L_div` (5, 2.5–7), `L_in`, `L_out_ratio` |
| G9 | Periodic pinch-relaxation stages | 1 → 1 | `throat_ratio` (0.7, 0.55–0.85), `cavity_ratio` (1.45, 1.15–1.75), `n_stages` (3, 2–4), `L_pinch`, `L_cavity`, `L_in`, `L_out_ratio` |
| G10 | Vortex pocket (filleted top) | 1 → 1 | `pocket_ratio` (2.1, 1.4–2.8), `L_pocket` (4, 2.5–7), `L_ramp` (2, 1–5), `L_in`, `L_out_ratio` |
| G11 | Bifurcation loop with island (genus 1) | 1 → 2 → 1 | `branch_bias` (0.42, 0.35–0.50), `L_loop` (6, 4–9), `theta_deg` (35, 20–50), `L_in`, `L_out_ratio` |
| G12 | Sinusoidal meander | 1 → 1 | `amp_ratio` (0.4, 0.15–0.60), `wavelength` (5, 3–7), `n_waves` (3, 2–4), `L_in`, `L_out_ratio` |
| G13 | Trifurcation | 1 → 3 | `center_ratio` (0.7, 0.50–0.90), `outer_ratio` (0.65, 0.50–0.80), `theta_deg` (42, 25–60), `L_in`, `L_out_ratio` |
| KG | Krogh wedge (tapered tissue wedge) | 1 → 1 | `E` (3.0, 1.5–5), `L_in`, `L_out`, `wedge_angle_deg` (2.0, 0.5–5) |

Build a host-safe graded mesh (no FEniCSx needed):

```python
from hemoflow.geometries import mesher
nodes, cells, tags, min_wall_dy = mesher.graded_mesh_arrays("G4", {"theta_deg": 45})
```

Flow/blood slider ranges shared by every family in the corpus bundle (`Re`, `phi_in`,
`h_um`) are defined in `hemoflow/geometries/families.py` (`FLOW_PARAMS`, `VARIANTS`).

Writing your own geometry / closure / backend / surrogate plug-in (including the
`hemoflow.plugins` entry-point group for third-party packages):
[contributing-plugins.md](../contributing-plugins.md).
