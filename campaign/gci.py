"""Deprecated shim: use :mod:`hemoflow.campaign.gci` (moved unchanged)."""
import sys
import warnings

import hemoflow.campaign.gci as _new

warnings.warn(
    "campaign.gci is deprecated; import from hemoflow.campaign.gci instead", DeprecationWarning, stacklevel=2
)
if __name__ == "__main__":
    _new.main()
else:
    sys.modules[__name__] = _new
