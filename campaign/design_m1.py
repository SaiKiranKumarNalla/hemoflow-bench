"""Deprecated shim: use :mod:`hemoflow.campaign.design_m1` (moved unchanged)."""
import sys
import warnings

import hemoflow.campaign.design_m1 as _new

warnings.warn(
    "campaign.design_m1 is deprecated; import from hemoflow.campaign.design_m1 instead", DeprecationWarning, stacklevel=2
)
if __name__ == "__main__":
    _new.main()
else:
    sys.modules[__name__] = _new
