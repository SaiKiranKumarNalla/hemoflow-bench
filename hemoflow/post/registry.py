"""``post`` plug-in registration.

Metrics register under kind ``"post"`` in :mod:`hemoflow.registry` when that kind exists; they are always also kept in
a local table so lookups work with registries that do not yet know the kind.
"""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

from hemoflow import registry as _registry

_LOCAL: dict[str, Any] = {}


def register_post(name: str, obj: Any | None = None) -> Any:
    """Register a post-processing metric; usable as ``register_post("n", f)`` or ``@register_post("n")``."""

    def _do(o: Any) -> Any:
        _LOCAL[name] = o
        try:
            _registry.register_plugin("post", name, o)
        except ValueError:  # registry has no "post" kind yet
            pass
        return o

    return _do(obj) if obj is not None else _do


def get_post(name_or_obj: Any) -> Callable:
    """Resolve a registered metric name (or pass a callable through)."""
    if isinstance(name_or_obj, str):
        if name_or_obj in _LOCAL:
            return _LOCAL[name_or_obj]
        try:
            return _registry.get_plugin("post", name_or_obj)
        except (ValueError, KeyError) as exc:
            raise KeyError(f"no post metric named {name_or_obj!r}; registered: {sorted(_LOCAL)}") from exc
    return name_or_obj


def list_post() -> list[str]:
    return sorted(_LOCAL)
