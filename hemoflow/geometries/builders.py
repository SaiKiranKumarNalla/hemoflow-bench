"""Deprecated shim: use :mod:`hemoflow.geometry.microfluidic.builders` / :mod:`hemoflow.mesh`."""
import warnings

warnings.warn("hemoflow.geometries.builders is deprecated; use hemoflow.geometry.microfluidic.builders",
              DeprecationWarning, stacklevel=2)

from hemoflow.geometry.microfluidic import builders as _b  # noqa: E402

globals().update({k: v for k, v in vars(_b).items() if not k.startswith("__")})
