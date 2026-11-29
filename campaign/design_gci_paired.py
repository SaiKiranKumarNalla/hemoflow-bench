"""Deprecated shim: use :mod:`hemoflow.campaign.design_gci_paired` (moved unchanged)."""
import sys
import warnings

import hemoflow.campaign.design_gci_paired as _new

warnings.warn(
    "campaign.design_gci_paired is deprecated; import from hemoflow.campaign.design_gci_paired instead", DeprecationWarning, stacklevel=2
)
if __name__ == "__main__":
    _new.main()
else:
    sys.modules[__name__] = _new
