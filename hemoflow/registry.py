"""Deprecated: moved to :mod:`hemoflow.core.registry`."""
import sys
import warnings

from hemoflow.core import registry as _new

warnings.warn("hemoflow.registry is deprecated; use hemoflow.core.registry", DeprecationWarning, stacklevel=2)
sys.modules[__name__] = _new
