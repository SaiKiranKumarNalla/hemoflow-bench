"""Backend protocol: ``supports(model, geometry)`` and ``run(case, workdir) -> FlowResult``."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Protocol, runtime_checkable

from hemoflow.core.result import FlowResult  # noqa: F401  (re-exported)

__all__ = ["Backend", "FlowResult"]


@runtime_checkable
class Backend(Protocol):
    name: str

    def supports(self, model: Any, geometry: Any) -> bool: ...

    def run(self, case: Any, workdir: str | Path) -> FlowResult: ...
