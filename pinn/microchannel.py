"""Deprecated shim for :mod:`hemoflow.ml.pinn.microchannel` (re-exports the moved code)."""

from hemoflow.ml.pinn.microchannel import *  # noqa: F401,F403
from hemoflow.ml.pinn.microchannel import (  # noqa: F401
    L,
    MU,
    UMAX,
    H_MIN,
    H_MAX,
    p_scale,
    ParamPINN,
    solution,
    pde_residuals,
    sample_batch,
    compute_loss,
    train,
    validate,
    plot,
    main,
)
