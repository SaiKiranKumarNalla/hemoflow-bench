"""Deprecated shim: the OpenFOAM case writer moved to :mod:`hemoflow.backends.openfoam.case`."""
import warnings as _w

from hemoflow.backends.openfoam import case as _case
from hemoflow.backends.openfoam.case import *  # noqa: F401,F403
from hemoflow.backends.openfoam.case import (  # noqa: F401
    _fmt, _format_u_field, _format_p_field, _format_transport_properties, _format_turbulence_properties,
    _format_fv_schemes, _format_fv_solution, _outlet_centreline_probes, _format_control_dict,
    _read_run_case_template,
)

_w.warn("cfd.gen.case is deprecated; use hemoflow.backends.openfoam.case", DeprecationWarning, stacklevel=2)
