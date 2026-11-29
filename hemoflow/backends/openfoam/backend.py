"""OpenFOAM :class:`~hemoflow.backends.base.Backend` implementation (case writer + runner)."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from hemoflow.core.registry import register_backend


@register_backend("openfoam")
class OpenFoamBackend:
    name = "openfoam"

    def supports(self, model: Any, geometry: Any) -> bool:
        return getattr(model, "name", None) in ("newtonian", "carreau")

    def prepare(self, case, workdir: str | Path) -> Path:
        """Write the OpenFOAM case directory for ``case`` and return its path."""
        from .case import write_case
        case_dir = Path(workdir) / (case.run.run_id or "case")
        params = {"family": case.geometry.name, "geometry": dict(case.geometry.params), **case.model.params}
        write_case(case_dir, params, level=case.geometry.level,
                   **{k: v for k, v in case.backend.options.items() if k in ("end_time", "residual_tol")})
        return case_dir

    def run(self, case, workdir: str | Path):
        """Execute the prepared case via ``run_case.sh``; field extraction to ``FlowResult`` is
        done by the campaign extractor (``campaign.run_batch.extract_case``)."""
        from .runner import _default_case_runner
        case_dir = self.prepare(case, workdir)
        ok, reason = _default_case_runner(case_dir, timeout=float(case.backend.options.get("timeout", 3600)))
        if not ok:
            raise RuntimeError(f"OpenFOAM run failed: {reason}")
        raise NotImplementedError(
            "OpenFOAM field extraction to FlowResult is provided by campaign.run_batch.extract_case; "
            f"case run finished in {case_dir}")
