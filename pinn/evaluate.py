"""Deprecated shim for :mod:`hemoflow.ml.pinn.evaluate` (re-exports the moved code)."""

from hemoflow.ml.pinn.evaluate import *  # noqa: F401,F403
from hemoflow.ml.pinn.evaluate import (  # noqa: F401
    RESULTS_DIR,
    NEAR_WALL_OFFSET,
    NEAR_WALL_SAMPLES,
    END_MARGIN,
    Metrics,
    relative_l2,
    gauge_offset,
    near_wall_line,
    section_flux,
    flux_error,
    reattachment,
    pressure_drop,
    reference_grid_points,
    evaluate_model,
    plot_fields,
    plot_wall_profile,
    load_model,
    main,
)
