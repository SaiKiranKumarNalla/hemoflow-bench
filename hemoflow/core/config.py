"""Case configuration: ``Case = Geometry + Model + Backend + Run settings`` (plain dataclasses).

Each component is a *spec* (a registered name plus a parameter dict), so a case can be written
to / read from a YAML/JSON-style dict without importing any heavy dependency.  Resolution of
the names to plug-in objects is done by :meth:`Case.resolve` through
:mod:`hemoflow.core.registry`.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

from .errors import ConfigError

__all__ = ["GeometrySpec", "ModelSpec", "BackendSpec", "RunSettings", "Case"]


@dataclass
class GeometrySpec:
    name: str                                   # registered geometry family key, e.g. "G2"
    params: dict[str, Any] = field(default_factory=dict)
    level: int = 0                              # mesh refinement level
    depth_um: float | None = None               # 2.5D out-of-plane depth; None = planar 2D


@dataclass
class ModelSpec:
    name: str                                   # registered model, e.g. "euler_euler_wu", "newtonian"
    params: dict[str, Any] = field(default_factory=dict)


@dataclass
class BackendSpec:
    name: str = "fenicsx"                       # registered backend: "fenicsx" | "openfoam"
    options: dict[str, Any] = field(default_factory=dict)


@dataclass
class RunSettings:
    seed: int = 0
    workdir: str = "runs"
    run_id: str | None = None
    tags: dict[str, str] = field(default_factory=dict)


_SPECS = {"geometry": GeometrySpec, "model": ModelSpec, "backend": BackendSpec, "run": RunSettings}


@dataclass
class Case:
    geometry: GeometrySpec
    model: ModelSpec
    backend: BackendSpec = field(default_factory=BackendSpec)
    run: RunSettings = field(default_factory=RunSettings)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> "Case":
        unknown = set(d) - set(_SPECS)
        if unknown:
            raise ConfigError(f"unknown case sections: {sorted(unknown)}")
        for req in ("geometry", "model"):
            if req not in d:
                raise ConfigError(f"case is missing the {req!r} section")
        kw = {}
        for key, spec in _SPECS.items():
            if key in d:
                try:
                    kw[key] = spec(**d[key])
                except TypeError as exc:
                    raise ConfigError(f"invalid {key} section: {exc}") from exc
        return cls(**kw)

    def resolve(self) -> dict[str, Any]:
        """Resolve the geometry/model/backend names to registered plug-in objects."""
        from .registry import get_plugin, load_entry_points
        load_entry_points()
        return {
            "geometry": get_plugin("geometry", self.geometry.name),
            "model": get_plugin("model", self.model.name),
            "backend": get_plugin("backend", self.backend.name),
        }
