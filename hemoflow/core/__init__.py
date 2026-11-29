"""hemoflow.core: registry, units, case config, I/O schema, errors, FlowResult (host-safe)."""
from .errors import (  # noqa: F401
    HemoflowError, PluginNotFoundError, ConfigError, BackendUnavailableError, SchemaError,
)
from .registry import (  # noqa: F401
    register, register_plugin, get_plugin, list_plugins, load_entry_points, resolve_backend, ENTRY_POINT_GROUP, KINDS,
)
from .units import StarScales, reynolds  # noqa: F401
from .config import Case, GeometrySpec, ModelSpec, BackendSpec, RunSettings  # noqa: F401
from .io import SCHEMA_VERSION, save_npz, load_npz, append_manifest, load_manifest  # noqa: F401
from .result import FlowResult  # noqa: F401
