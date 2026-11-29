"""Deprecated shim: use :mod:`hemoflow.geometry.microfluidic.families`."""
import warnings

warnings.warn("hemoflow.geometries.families is deprecated; use hemoflow.geometry.microfluidic.families",
              DeprecationWarning, stacklevel=2)

from hemoflow.geometry.microfluidic import families as _f  # noqa: E402

globals().update({k: v for k, v in vars(_f).items() if not k.startswith("__")})
