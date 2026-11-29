"""Deprecated: closures moved to :mod:`hemoflow.physics.closures`."""
import sys
import warnings

from hemoflow.physics import closures as _new
from hemoflow.physics.closures import *  # noqa: F401,F403

warnings.warn("hemoflow.closures is deprecated; use hemoflow.physics.closures", DeprecationWarning, stacklevel=2)

for _name in ("constants", "viscosity", "drag", "lift", "wall_lift", "migration", "depth_drag", "_dual"):
    sys.modules[f"{__name__}.{_name}"] = getattr(_new, _name) if hasattr(_new, _name) else __import__(
        f"hemoflow.physics.closures.{_name}", fromlist=["_"])
