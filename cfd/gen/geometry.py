"""Deprecated shim: the G1-G13 / KG geometry builders live in :mod:`hemoflow.geometry.microfluidic`.

Kept importable for ``campaign/``, ``pinn/`` and ``cfd/gen`` callers; re-exports the same names
(now also G8-G13).
"""
import warnings

warnings.warn("cfd.gen.geometry is deprecated; use hemoflow.geometry.microfluidic.builders",
              DeprecationWarning, stacklevel=2)

from hemoflow.geometry.microfluidic import builders as _b  # noqa: E402

globals().update({k: v for k, v in vars(_b).items() if not k.startswith("__")})
