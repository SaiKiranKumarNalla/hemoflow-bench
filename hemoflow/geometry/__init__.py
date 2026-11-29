"""hemoflow geometry plug-ins: ``microfluidic`` (G1-G13, KG), ``volumetric`` (3D), ``vascular`` (arteries).

Importing this package registers the built-in microfluidic families in :mod:`hemoflow.registry`.
Host-safe: no dolfinx / gmsh import.
"""
from __future__ import annotations

from . import microfluidic, volumetric, vascular  # noqa: F401
from .base import DEFAULT_TAGS, DOMAINS, Geometry, is_geometry  # noqa: F401
from .microfluidic import MicrofluidicGeometry, get_geometry, FAMILIES, FLOW_PARAMS, VARIANTS  # noqa: F401
from .volumetric import Extrusion, StlGeometry  # noqa: F401
from .vascular import ArteryGeometry  # noqa: F401
