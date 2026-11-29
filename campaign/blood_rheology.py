"""Deprecated shim: use :mod:`hemoflow.campaign.rheology` (moved unchanged)."""
import sys
import warnings

import hemoflow.campaign.rheology as _new

warnings.warn(
    "campaign.blood_rheology is deprecated; import from hemoflow.campaign.rheology instead", DeprecationWarning, stacklevel=2
)
if __name__ == "__main__":
    _new.main()
else:
    sys.modules[__name__] = _new
