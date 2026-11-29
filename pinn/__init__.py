"""Deprecated shim: the PINN code moved to :mod:`hemoflow.ml.pinn` (WP-ml).

This package re-exports the moved modules so existing imports keep working:
``pinn.problem``, ``pinn.pinn``, ``pinn.evaluate``, ``pinn.microchannel``,
``pinn.run_microchannel``.
"""

from hemoflow.ml.pinn.microchannel import ParamPINN, train, validate, L, MU, UMAX

__all__ = ["ParamPINN", "train", "validate", "L", "MU", "UMAX"]
