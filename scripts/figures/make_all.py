"""Regenerate every documentation figure: ``python scripts/figures/make_all.py`` (from the repo root)."""
import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
MODULES = ["fig00_families", "fig01_geometries", "fig02_velocity_fields", "fig03_shear_fields", "fig05_parameter_coverage",
           "fig06_gci", "fig07_validation_kg", "fig08_window_fraction", "fig09_comsol_2023", "fig10_data_scaling",
           "fig_stats_corpus"]

if __name__ == "__main__":
    for m in MODULES:
        importlib.import_module(m).main()
