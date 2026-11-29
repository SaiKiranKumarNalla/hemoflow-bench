"""Deprecated shim: use :mod:`hemoflow.campaign.design_ee_gates` (moved unchanged)."""
import sys
import warnings

import hemoflow.campaign.design_ee_gates as _new

warnings.warn(
    "campaign.design_ee_gates is deprecated; import from hemoflow.campaign.design_ee_gates instead", DeprecationWarning, stacklevel=2
)
if __name__ == "__main__":
    _new.main()
else:
    sys.modules[__name__] = _new
