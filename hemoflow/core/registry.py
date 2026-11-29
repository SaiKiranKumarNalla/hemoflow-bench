"""Plug-in registry for :mod:`hemoflow`.

Closures and geometries can be referenced two ways, interchangeably:

1. by **registered name** (``str``), e.g. ``EulerEulerConfig(viscosity="wu_high_shear")``;
2. by **direct callable / class instance**, e.g. ``EulerEulerConfig(viscosity=my_mu_fn)``.

Use the ``@register_<kind>("name")`` decorators (or ``register_plugin(kind, name, obj)``)
to add your own closure to the global registry, and ``get_plugin(kind, name_or_obj)`` to
resolve either form to the callable.  ``list_plugins(kind=None)`` lists the registry.

Registry kinds: closures ``"viscosity"``, ``"drag"``, ``"lift"``, ``"migration"``
(also addressable as ``"closure.viscosity"`` etc.), plus ``"geometry"``, ``"bc"``,
``"model"``, ``"backend"``, ``"post"``, ``"surrogate"``, ``"benchmark"``.

Third-party packages plug in through the entry-point group ``hemoflow.plugins``
(:data:`ENTRY_POINT_GROUP`): each entry point ``name = module:attr`` is loaded by
:func:`load_entry_points`; the target is either a callable ``register()`` (called with no
argument) or a module whose import registers its plugins as a side effect.
"""
from __future__ import annotations

from collections.abc import Callable
from typing import Any

from .errors import PluginNotFoundError  # noqa: F401  (re-exported; historical home)

ENTRY_POINT_GROUP = "hemoflow.plugins"

CLOSURE_KINDS = ("viscosity", "drag", "lift", "migration")
KINDS = CLOSURE_KINDS + ("geometry", "bc", "model", "backend", "post", "surrogate", "benchmark")

_REGISTRY: dict[str, dict[str, Any]] = {k: {} for k in KINDS}


def _norm_kind(kind: str) -> str:
    """Map ``"closure.<type>"`` to ``"<type>"``; other kinds are returned unchanged."""
    if isinstance(kind, str) and kind.startswith("closure."):
        return kind.split(".", 1)[1]
    return kind


def register_plugin(kind: str, name: str, obj: Any) -> Any:
    """Register ``obj`` under ``name`` in ``kind``. Returns ``obj`` (decorator-friendly)."""
    kind = _norm_kind(kind)
    if kind not in _REGISTRY:
        raise ValueError(f"unknown plugin kind {kind!r}; expected one of {KINDS}")
    if not isinstance(name, str) or not name:
        raise ValueError("plugin name must be a non-empty string")
    _REGISTRY[kind][name] = obj
    return obj


def register_viscosity(name: str) -> Callable:
    return lambda obj: register_plugin("viscosity", name, obj)


def register_drag(name: str) -> Callable:
    return lambda obj: register_plugin("drag", name, obj)


def register_lift(name: str) -> Callable:
    return lambda obj: register_plugin("lift", name, obj)


def register_migration(name: str) -> Callable:
    return lambda obj: register_plugin("migration", name, obj)


def register_geometry(key: str, **metadata: Any) -> Callable:
    """Register a geometry family builder under ``key``; ``metadata`` (name/topology/params) is stored."""
    def deco(obj: Any) -> Any:
        register_plugin("geometry", key, obj)
        if metadata:
            _GEOMETRY_META[key] = dict(metadata)
        return obj
    return deco


def register_bc(name: str) -> Callable:
    return lambda obj: register_plugin("bc", name, obj)


def register_model(name: str) -> Callable:
    return lambda obj: register_plugin("model", name, obj)


def register_backend(name: str) -> Callable:
    return lambda obj: register_plugin("backend", name, obj)


def register_post(name: str) -> Callable:
    return lambda obj: register_plugin("post", name, obj)


def register_surrogate(name: str) -> Callable:
    return lambda obj: register_plugin("surrogate", name, obj)


def register_benchmark(name: str) -> Callable:
    return lambda obj: register_plugin("benchmark", name, obj)


def register(kind: str, name: str) -> Callable:
    """Generic decorator: ``@register("model", "my_model")``."""
    return lambda obj: register_plugin(kind, name, obj)


_ENTRY_POINTS_LOADED = False


def load_entry_points(force: bool = False) -> list[str]:
    """Load third-party plug-ins from the ``hemoflow.plugins`` entry-point group.

    Returns the names of the entry points loaded.  Idempotent unless ``force``.  A broken
    third-party plug-in emits a ``RuntimeWarning`` and is skipped.
    """
    global _ENTRY_POINTS_LOADED
    if _ENTRY_POINTS_LOADED and not force:
        return []
    import warnings
    from importlib import metadata
    try:
        eps = metadata.entry_points(group=ENTRY_POINT_GROUP)
    except TypeError:  # pragma: no cover  (python < 3.10 API)
        eps = metadata.entry_points().get(ENTRY_POINT_GROUP, [])
    loaded: list[str] = []
    for ep in eps:
        try:
            target = ep.load()
            if callable(target) and not isinstance(target, type):
                target()
            loaded.append(ep.name)
        except Exception as exc:  # noqa: BLE001
            warnings.warn(f"hemoflow plug-in entry point {ep.name!r} failed to load: {exc}", RuntimeWarning)
    _ENTRY_POINTS_LOADED = True
    return loaded


_GEOMETRY_META: dict[str, dict[str, Any]] = {}


def get_plugin(kind: str, name_or_obj: Any) -> Any:
    """Resolve a registered name (``str``) or a direct callable/instance to the object."""
    kind = _norm_kind(kind)
    if kind not in _REGISTRY:
        raise ValueError(f"unknown plugin kind {kind!r}; expected one of {KINDS}")
    if isinstance(name_or_obj, str):
        try:
            return _REGISTRY[kind][name_or_obj]
        except KeyError as exc:
            raise PluginNotFoundError(
                f"no {kind} plugin named {name_or_obj!r}; registered: {sorted(_REGISTRY[kind])}"
            ) from exc
    if callable(name_or_obj) or hasattr(name_or_obj, "__call__"):
        return name_or_obj
    raise TypeError(
        f"{kind} plugin must be a registered name (str) or a callable/instance, "
        f"got {type(name_or_obj).__name__}"
    )


def list_plugins(kind: str | None = None) -> dict[str, list[str]]:
    """List registered plugin names, optionally filtered by ``kind``."""
    if kind is not None:
        kind = _norm_kind(kind)
        if kind not in _REGISTRY:
            raise ValueError(f"unknown plugin kind {kind!r}; expected one of {KINDS}")
        return {kind: sorted(_REGISTRY[kind])}
    return {k: sorted(v) for k, v in _REGISTRY.items() if v}


def geometry_metadata(name: str) -> dict[str, Any]:
    """Return the stored metadata (topology, params, ranges) for a geometry family."""
    return dict(_GEOMETRY_META.get(name.upper(), {}))


def resolve_backend(name_or_obj: Any) -> Any:
    """Return a backend *instance* from a registered name (``"fenicsx"``, ``"openfoam"``) or object."""
    if not isinstance(name_or_obj, str):
        return name_or_obj() if isinstance(name_or_obj, type) else name_or_obj
    import hemoflow.backends  # noqa: F401  (registers built-in backends; host-safe)
    load_entry_points()
    obj = get_plugin("backend", name_or_obj)
    return obj() if isinstance(obj, type) else obj
