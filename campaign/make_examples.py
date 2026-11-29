"""Deprecated shim: use :mod:`hemoflow.campaign.make_examples` (moved unchanged)."""
import sys
import warnings

import hemoflow.campaign.make_examples as _new

warnings.warn(
    "campaign.make_examples is deprecated; import from hemoflow.campaign.make_examples instead", DeprecationWarning, stacklevel=2
)
if __name__ == "__main__":
    _new.main()
else:
    sys.modules[__name__] = _new
