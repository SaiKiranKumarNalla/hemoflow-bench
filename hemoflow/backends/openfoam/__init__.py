"""OpenFOAM backend: case writer and runner/parsers (host-safe; OpenFOAM only invoked via subprocess).

``hemoflow.backends.openfoam.case`` (the case writer) is imported on demand: it needs the
mesh/geometry module (``cfd.gen.geometry`` until the geometry package replaces it)."""
from .runner import (  # noqa: F401
    parse_openfoam_field, parse_simplefoam_log, parse_checkmesh_log, evaluate_convergence,
    latest_time_dir, read_sample_xy, _default_case_runner,
)
from .backend import OpenFoamBackend  # noqa: F401
