"""Exception hierarchy for :mod:`hemoflow`."""
from __future__ import annotations


class HemoflowError(Exception):
    """Base class of all hemoflow errors."""


class PluginNotFoundError(HemoflowError, KeyError):
    """Raised when a plugin name is not registered in its kind."""

    def __str__(self) -> str:  # KeyError would repr() the message
        return Exception.__str__(self)


class ConfigError(HemoflowError, ValueError):
    """Invalid case / model / backend configuration."""


class BackendUnavailableError(HemoflowError, ImportError):
    """A backend's heavy dependency (dolfinx, OpenFOAM, ...) is not installed."""


class SchemaError(HemoflowError, ValueError):
    """An npz/manifest record does not match the versioned schema."""
