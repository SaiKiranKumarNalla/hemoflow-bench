"""Deprecated shim: use :mod:`hemoflow.post` (same functions, moved unchanged)."""
import sys
import warnings

import hemoflow.post.shear as _new

warnings.warn(
    "rbc.postprocess is deprecated; import from hemoflow.post instead", DeprecationWarning, stacklevel=2
)
sys.modules[__name__] = _new
