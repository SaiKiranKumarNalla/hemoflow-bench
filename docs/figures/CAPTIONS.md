# Captions

**fig00 Geometry families.** The 13 two-dimensional microfluidic families G1-G13 (channel-width plane) at default
parameters, drawn at one common scale from the exact geometry builders. Blue: inlet; orange: outlet; dark grey:
walls; light grey: solid. Panels are packed for compactness.

**fig01 Geometry parameter ranges.** Primary parameter of G2-G7 at its minimum, default and maximum (one scale per
row) and the axisymmetric Karino-Goldsmith validation tube (meridional half-plane, d1 = 151 um; validation only).

**fig02 Velocity magnitude.** |u*| = |u|/U for V1 Newtonian 2D runs, one per family (median Re of the family).
Walls from the exact geometry, field masked to the fluid; common length scale; scale bars in h1 and um.

**fig03 Shear rate.** Scalar shear rate gamma* = gamma h1/U of the same runs (parabolic-inlet wall value 6),
colour scale clipped at the 99th percentile; central differences on the 256-px bundle grid. The 30-60 Pa window
is not overlaid: converting gamma* to Pa needs the run's viscosity scale, which the bundle does not store.

**fig05 Parameter coverage.** Re, inlet haematocrit, h1 and nominal wall shear of the 380 corpus designs (each is run
as V1, V2 and V4 and drawn once).

**fig06 Grid convergence.** Roache GCI (three levels, r = 1.5) of the legacy 2D G2-G6 corner cases for pressure drop,
reattachment length and window fraction, against the gates (2 %, 2 %, 5 %). Hollow: L0-L1 pair; filled: L1-L2
pair (production mesh). Missing points: GCI not defined.

**fig07 Validation.** Reattachment length of the Karino-Goldsmith tube (axisymmetric, single phase) against the
Wu et al. 2015 target at Re 12.2 and 37.8: +1.01 % and -1.55 %, gate 15 %.

**fig08 Window fraction.** f_window as recorded in the corpus QoI, per family and variant (median and interquartile
range, all runs as points). A screening fraction, not exposure or loading.

**fig09 2023 COMSOL results.** Panel of the owner's 2023 COMSOL images (velocity in a sudden expansion, shear in a
U-bend, maximum shear, exposure time, encapsulation index vs inlet diameter and velocity). Nalla & Gereige 2023;
images are cropped and re-tiled, not altered.

**fig10 Run cost.** Wall time per run vs mesh cells of the 366 converged legacy 2D OpenFOAM runs (G2-G7). No 3D
timing was measured; the earlier "illustrative 3D estimate" panel was removed because it was an assumption.

**stats_corpus Corpus overview.** Runs per family and variant, design coverage in (phi, Re), and the nominal wall
shear distribution with the 30-60 Pa window.
