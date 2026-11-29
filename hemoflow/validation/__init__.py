"""hemoflow.validation: benchmark plug-ins as code (ARCHITECTURE_v0.3 ``validation/``).

Built-in benchmarks (registered under the ``"benchmark"`` registry kind):

- ``poiseuille`` — plane Poiseuille channel (G1, v1_newtonian) vs the analytic profile;
- ``carreau_channel`` — developed Carreau channel (G1, Cho & Kensey constants) vs the 1D
  shooting reference;
- ``karino_goldsmith`` — KG tubular expansion (Wu 2015 case 3.1) vs x_r/d1 = 1.5232;
- ``wu2015_zhao`` — Zhao 2008 planar expansion on G2 vs x_r/h1 = 3.0667 (CHECK);
- ``gracka2022`` — hyperbolic contractions vs CFL 5 / 35 µm at Ht 5 %.

Each benchmark = geometry name + params, model name, reference values with their source,
a metric function, a tolerance, and ``run(backend)`` -> pass/fail record. Importing this
package is host-safe (NumPy/scipy only; no torch, no dolfinx).

Usage::

    import hemoflow.validation as hv
    hv.list_benchmarks()
    rec = hv.get_benchmark("poiseuille").run("analytic")   # or an OpenFOAM/FEniCSx backend object
    print(rec.as_dict())
"""
from __future__ import annotations

from .base import (  # noqa: F401
    AnalyticBackend,
    Benchmark,
    BenchmarkBackendError,
    BenchmarkRecord,
    Case,
    CaseRecord,
    Reference,
    channel_outlet_metrics,
    cfl_thickness_metric,
    ensure_benchmark_kind,
    get_benchmark,
    list_benchmarks,
    reattachment_length,
    reattachment_metric,
    register_backend,
    register_benchmark,
    resolve_backend,
)
from . import (  # noqa: F401  (importing registers the five benchmark plug-ins)
    poiseuille,
    carreau_channel,
    karino_goldsmith,
    wu2015_zhao,
    gracka2022,
)

ensure_benchmark_kind()


def run_benchmark(name: str, backend) -> BenchmarkRecord:
    """Run the registered benchmark ``name`` on ``backend`` and return its record."""
    return get_benchmark(name).run(backend)


__all__ = [
    "AnalyticBackend",
    "Benchmark",
    "BenchmarkBackendError",
    "BenchmarkRecord",
    "Case",
    "CaseRecord",
    "Reference",
    "channel_outlet_metrics",
    "cfl_thickness_metric",
    "ensure_benchmark_kind",
    "get_benchmark",
    "list_benchmarks",
    "reattachment_length",
    "reattachment_metric",
    "register_backend",
    "register_benchmark",
    "resolve_backend",
    "run_benchmark",
    "poiseuille",
    "carreau_channel",
    "karino_goldsmith",
    "wu2015_zhao",
    "gracka2022",
]
