"""OpenFOAM backend runner: ASCII field/log parsers, convergence evaluation, case execution.

Moved verbatim from ``campaign/run_batch.py`` (the batch campaign re-imports these names).
Host-safe: numpy + stdlib only; OpenFOAM itself is only invoked by :func:`_default_case_runner`.
"""
from __future__ import annotations

import math
import re
import subprocess
from pathlib import Path
from typing import Any

import numpy as np

# Convergence criteria (plan/DECISIONS.md, 2026-11-24):
# (a) all initial residuals < 1e-5 ("residual"), OR
# (b) all initial residuals < 1e-3, continuity error (sum local) < 1e-8, AND both
#     dp* and outlet-centreline velocity change by < 1e-5 (relative) over last 500 iters ("qoi").
DEFAULT_RESIDUAL_TOL = 1e-5
QOI_MAX_RESIDUAL = 1e-3
QOI_MAX_REL_CHANGE = 1e-5
QOI_MAX_CONTINUITY_ERROR = 1e-8
QOI_WINDOW_ITERS = 500

# ---------------------------------------------------------------------------
# OpenFOAM ASCII field & log parsers
# ---------------------------------------------------------------------------

_BLOCK_COMMENT_RE = re.compile(r"/\*.*?\*/", re.DOTALL)
_LINE_COMMENT_RE = re.compile(r"//[^\n]*")


def _strip_foam_comments(text: str) -> str:
    """Remove C/C++ style comments from OpenFOAM dictionary/field ASCII text."""
    text = _BLOCK_COMMENT_RE.sub("", text)
    return _LINE_COMMENT_RE.sub("", text)


def _find_matching_delim(text: str, open_pos: int, open_ch: str, close_ch: str) -> int:
    """Return index of the matching closing delimiter starting from open_pos."""
    depth = 0
    for idx in range(open_pos, len(text)):
        ch = text[idx]
        if ch == open_ch:
            depth += 1
        elif ch == close_ch:
            depth -= 1
            if depth == 0:
                return idx
    raise ValueError(f"Unmatched '{open_ch}' at offset {open_pos}")


def _parse_value_spec(text: str, width: int) -> tuple[str, np.ndarray] | None:
    """Parse an OpenFOAM uniform or nonuniform List<...> value specification.

    Returns ``("uniform", array)`` or ``("nonuniform", array)``, or ``None`` if absent.
    """
    m_non = re.search(
        r"\bnonuniform\s+List<\s*(scalar|vector|tensor|symmTensor)\s*>\s*(\d+)\s*\(",
        text,
    )
    if m_non:
        n_items = int(m_non.group(2))
        open_paren = m_non.end() - 1
        close_paren = _find_matching_delim(text, open_paren, "(", ")")
        body = text[open_paren + 1 : close_paren]
        flat = np.fromstring(body.replace("(", " ").replace(")", " "), sep=" ", dtype=np.float64)
        expected = n_items * width
        if flat.size != expected:
            raise ValueError(
                f"Expected {expected} numeric entries in nonuniform List ({n_items} x {width}), "
                f"got {flat.size}"
            )
        if width == 1:
            return "nonuniform", flat
        if width == 9:
            return "nonuniform", flat.reshape((n_items, 3, 3))
        return "nonuniform", flat.reshape((n_items, width))

    m_uni_vec = re.search(r"\buniform\s*\(([^)]+)\)", text)
    if m_uni_vec:
        vals = np.fromstring(m_uni_vec.group(1), sep=" ", dtype=np.float64)
        if vals.size != width:
            raise ValueError(f"Expected {width} components in uniform value, got {vals.size}")
        if width == 9:
            return "uniform", vals.reshape((3, 3))
        return "uniform", vals

    m_uni_sca = re.search(r"\buniform\s+([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)", text)
    if m_uni_sca:
        return "uniform", np.array(float(m_uni_sca.group(1)), dtype=np.float64)

    return None


def _width_from_foam_class(foam_class: str) -> int:
    """Infer component count per element from OpenFOAM FoamFile class string."""
    lower = foam_class.lower()
    if "tensor" in lower and "symm" not in lower:
        return 9
    if "symmtensor" in lower:
        return 6
    if "vector" in lower:
        return 3
    return 1


def parse_openfoam_field(path: Path) -> dict[str, Any]:
    """Parse an ASCII OpenFOAM field file (volScalar/Vector/TensorField or Internal).

    Returns a dictionary with keys:
    - ``class``: OpenFOAM class string
    - ``internal``: ``(kind, np.ndarray)`` from ``internalField`` (or top-level ``value``
      for ``volScalarField::Internal`` such as ``V``)
    - ``boundary``: ``dict[patch_name, {"type": str | None, "value": (kind, np.ndarray) | None}]``
    """
    raw = path.read_text(encoding="utf-8", errors="replace")
    clean = _strip_foam_comments(raw)

    m_cls = re.search(r"\bclass\s+([^\s;]+)\s*;", clean)
    foam_class = m_cls.group(1) if m_cls else "volScalarField"
    width = _width_from_foam_class(foam_class)

    # Locate boundaryField block (if present) so internal parsing does not cross into it.
    bf_match = re.search(r"\bboundaryField\s*\{", clean)
    header_and_internal = clean[: bf_match.start()] if bf_match else clean

    # Parse internalField (or top-level value for DimensionedField / volScalarField::Internal).
    m_int = re.search(r"\binternalField\b", header_and_internal)
    if m_int:
        internal_spec = _parse_value_spec(header_and_internal[m_int.end() :], width)
    else:
        # Remove FoamFile { ... } before searching for top-level 'value'
        ff = re.search(r"\bFoamFile\s*\{", header_and_internal)
        search_start = _find_matching_delim(header_and_internal, ff.end() - 1, "{", "}") + 1 if ff else 0
        m_val = re.search(r"\bvalue\b", header_and_internal[search_start:])
        internal_spec = (
            _parse_value_spec(header_and_internal[search_start + m_val.end() :], width)
            if m_val
            else None
        )

    if internal_spec is None:
        raise ValueError(f"Could not locate internalField/value in OpenFOAM file {path}")

    boundary: dict[str, dict[str, Any]] = {}
    if bf_match:
        bf_open = bf_match.end() - 1
        bf_close = _find_matching_delim(clean, bf_open, "{", "}")
        bf_body = clean[bf_open + 1 : bf_close]
        pos = 0
        while pos < len(bf_body):
            m_patch = re.search(r"([A-Za-z0-9_.\-]+)\s*\{", bf_body[pos:])
            if not m_patch:
                break
            patch_name = m_patch.group(1)
            p_open = pos + m_patch.end() - 1
            p_close = _find_matching_delim(bf_body, p_open, "{", "}")
            p_body = bf_body[p_open + 1 : p_close]
            m_type = re.search(r"\btype\s+([^\s;]+)\s*;", p_body)
            m_pval = re.search(r"\bvalue\b", p_body)
            pval = _parse_value_spec(p_body[m_pval.end() :], width) if m_pval else None
            boundary[patch_name] = {
                "type": m_type.group(1) if m_type else None,
                "value": pval,
            }
            pos = p_close + 1

    return {"class": foam_class, "internal": internal_spec, "boundary": boundary}


def _expand_internal(spec: tuple[str, np.ndarray], n_cells: int) -> np.ndarray:
    """Broadcast a uniform internal field to n_cells or validate nonuniform length."""
    kind, arr = spec
    if kind == "uniform":
        if arr.ndim == 0:
            return np.full((n_cells,), float(arr), dtype=np.float64)
        return np.broadcast_to(arr, (n_cells, *arr.shape)).copy()
    if arr.shape[0] != n_cells:
        raise ValueError(f"Field length {arr.shape[0]} != n_cells {n_cells}")
    return arr


def latest_time_dir(case_dir: Path) -> Path:
    """Return the numerically largest positive time directory in an OpenFOAM case."""
    candidates: list[tuple[float, Path]] = []
    for child in case_dir.iterdir():
        if not child.is_dir():
            continue
        try:
            t_val = float(child.name)
        except ValueError:
            continue
        if t_val > 0.0:
            candidates.append((t_val, child))
    if not candidates:
        raise FileNotFoundError(f"No positive time directory found in {case_dir}")
    candidates.sort(key=lambda item: item[0])
    return candidates[-1][1]


def parse_simplefoam_log(log_path: Path) -> dict[str, Any]:
    """Parse OpenFOAM version, iteration count, convergence flag, residuals, and continuity error."""
    if not log_path.is_file():
        return {
            "openfoam_version": "unknown",
            "iterations": 0,
            "converged": False,
            "final_residuals": {},
            "continuity_error": None,
        }
    text = log_path.read_text(encoding="utf-8", errors="replace")

    version = "unknown"
    m_ver = re.search(r"Build\s*:\s*([^\n]+)", text)
    if m_ver:
        version = m_ver.group(1).strip()
    else:
        m_v2 = re.search(r"Version\s*:\s*([^\n]+)", text)
        if m_v2:
            version = m_v2.group(1).strip()

    times = re.findall(r"^Time\s*=\s*([0-9.eE+-]+)", text, flags=re.MULTILINE)
    iterations = int(round(float(times[-1]))) if times else 0
    converged = "SIMPLE solution converged" in text

    # Track per-timestep initial residuals (taking first solve per field within each step,
    # matching OpenFOAM's SIMPLE residualControl check when nNonOrthogonalCorrectors >= 1).
    last_step_residuals: dict[str, float] = {}
    current_step_residuals: dict[str, float] = {}
    continuity_error: float | None = None

    time_re = re.compile(r"^Time\s*=\s*([0-9.eE+-]+)")
    res_re = re.compile(
        r"Solving for\s+([A-Za-z0-9_]+),\s+Initial residual\s*=\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[+-]?nan|[+-]?inf)",
        flags=re.IGNORECASE,
    )
    cont_re = re.compile(
        r"time step continuity errors\s*:\s*sum local\s*=\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[+-]?nan|[+-]?inf)",
        flags=re.IGNORECASE,
    )

    for line in text.splitlines():
        if time_re.match(line):
            if current_step_residuals:
                last_step_residuals = current_step_residuals
                current_step_residuals = {}
            continue
        m_res = res_re.search(line)
        if m_res:
            field = m_res.group(1)
            val = float(m_res.group(2))
            if field not in current_step_residuals:
                current_step_residuals[field] = val
            continue
        m_cont = cont_re.search(line)
        if m_cont:
            continuity_error = abs(float(m_cont.group(1)))

    if current_step_residuals:
        last_step_residuals = current_step_residuals

    return {
        "openfoam_version": version,
        "iterations": iterations,
        "converged": converged,
        "final_residuals": last_step_residuals,
        "continuity_error": continuity_error,
    }


def _sorted_numeric_subdirs(parent: Path) -> list[Path]:
    """Return numerically sorted subdirectories under ``parent`` (ignoring non-numeric names)."""
    if not parent.is_dir():
        return []
    items: list[tuple[float, Path]] = []
    for child in parent.iterdir():
        if not child.is_dir():
            continue
        try:
            t_val = float(child.name)
        except ValueError:
            continue
        items.append((t_val, child))
    items.sort(key=lambda item: item[0])
    return [p for _, p in items]


def read_inlet_pressure_history(case_dir: Path) -> tuple[np.ndarray, np.ndarray] | None:
    """Read per-iteration inlet patch areaAverage(p) from ``postProcessing/inletPressure``."""
    parent = case_dir / "postProcessing" / "inletPressure"
    subdirs = _sorted_numeric_subdirs(parent)
    if not subdirs:
        return None

    by_iter: dict[float, float] = {}
    for sub in subdirs:
        dat = sub / "surfaceFieldValue.dat"
        if not dat.is_file():
            continue
        for line in dat.read_text(encoding="utf-8", errors="replace").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 2:
                continue
            try:
                t_val = float(parts[0])
                p_val = float(parts[1])
            except ValueError:
                continue
            by_iter[t_val] = p_val

    if not by_iter:
        return None
    iters_sorted = sorted(by_iter)
    return (
        np.array(iters_sorted, dtype=np.float64),
        np.array([by_iter[t] for t in iters_sorted], dtype=np.float64),
    )


_VEC_TUPLE_RE = re.compile(r"\(\s*([^\s)]+)\s+([^\s)]+)\s+([^\s)]+)\s*\)")


def read_outlet_probe_velocity_history(case_dir: Path) -> tuple[np.ndarray, np.ndarray] | None:
    """Read per-iteration outlet-centreline speed ``|U|`` from ``postProcessing/qoiProbes/*/U``."""
    parent = case_dir / "postProcessing" / "qoiProbes"
    subdirs = _sorted_numeric_subdirs(parent)
    if not subdirs:
        return None

    by_iter: dict[float, list[float]] = {}
    n_probes: int | None = None
    for sub in subdirs:
        u_path = sub / "U"
        if not u_path.is_file():
            continue
        for line in u_path.read_text(encoding="utf-8", errors="replace").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            m_first = re.match(r"^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s+", s)
            if not m_first:
                continue
            t_val = float(m_first.group(1))
            vecs = _VEC_TUPLE_RE.findall(s[m_first.end() :])
            if not vecs:
                continue
            try:
                mags = [math.sqrt(float(vx) ** 2 + float(vy) ** 2 + float(vz) ** 2) for vx, vy, vz in vecs]
            except ValueError:
                continue
            if n_probes is None:
                n_probes = len(mags)
            if len(mags) != n_probes:
                continue
            by_iter[t_val] = mags

    if not by_iter or n_probes is None:
        return None
    iters_sorted = sorted(by_iter)
    arr = np.array([by_iter[t] for t in iters_sorted], dtype=np.float64)
    return np.array(iters_sorted, dtype=np.float64), arr


def _window_relative_change(
    iters: np.ndarray,
    values: np.ndarray,
    window_iters: int,
) -> float | None:
    """Compute peak-to-peak relative change ``(max - min) / |final|`` over the last ``window_iters``.

    Returns ``None`` if the time series spans fewer than ``window_iters`` iterations, has
    non-finite values, or has near-zero final value (``<= 1e-12``).
    """
    if iters.size < 2:
        return None
    t_end = float(iters[-1])
    t_start = float(iters[0])
    if t_end - t_start < float(window_iters):
        return None

    sel = iters >= (t_end - float(window_iters) - 1e-9)
    win = values[sel]
    if win.shape[0] < 2 or not np.all(np.isfinite(win)):
        return None

    if win.ndim == 1:
        denom = abs(float(win[-1]))
        if denom <= 1e-12:
            return None
        return float((np.max(win) - np.min(win)) / denom)

    # Multi-probe array (n_steps, n_probes): return worst (maximum) relative change across probes.
    worst = 0.0
    for col in range(win.shape[1]):
        series = win[:, col]
        denom = abs(float(series[-1]))
        if denom <= 1e-12:
            return None
        rel = float((np.max(series) - np.min(series)) / denom)
        if rel > worst:
            worst = rel
    return worst


def evaluate_convergence(
    case_dir: Path,
    *,
    residual_tol: float = DEFAULT_RESIDUAL_TOL,
    qoi_max_residual: float = QOI_MAX_RESIDUAL,
    qoi_max_rel_change: float = QOI_MAX_REL_CHANGE,
    qoi_max_continuity_error: float = QOI_MAX_CONTINUITY_ERROR,
    qoi_window_iters: int = QOI_WINDOW_ITERS,
) -> dict[str, Any]:
    """Evaluate dual convergence criterion (plan/DECISIONS.md):

    - Criterion (a) ``converged_by = "residual"``: all initial residuals < ``residual_tol`` (1e-5).
    - Criterion (b) ``converged_by = "qoi"``: all initial residuals < 1e-3, continuity error
      (``sum local``) < 1e-8, and both ``dp*`` and outlet-centreline velocity change by
      < 1e-5 (relative) over the last 500 iterations.
    - Otherwise ``converged = False, converged_by = None`` (run must fail with ``not_converged``).
    """
    sf_log = parse_simplefoam_log(case_dir / "log.simpleFoam")
    residuals: dict[str, float] = sf_log["final_residuals"]
    cont_err: float | None = sf_log["continuity_error"]

    all_res_finite = bool(residuals) and all(math.isfinite(v) for v in residuals.values())
    max_res = max(residuals.values()) if all_res_finite else None

    # Criterion (a): residual convergence (< 1e-5).
    if residuals:
        res_converged = all_res_finite and (max_res is not None) and (max_res < residual_tol)
    else:
        res_converged = bool(sf_log["converged"])

    if res_converged:
        return {
            "converged": True,
            "converged_by": "residual",
            "iterations": sf_log["iterations"],
            "final_residuals": residuals,
            "max_initial_residual": max_res,
            "continuity_error": cont_err,
            "dp_rel_change_500": None,
            "u_out_rel_change_500": None,
            "window_iters": qoi_window_iters,
            "openfoam_version": sf_log["openfoam_version"],
        }

    # Criterion (b): QoI plateau convergence.
    dp_hist = read_inlet_pressure_history(case_dir)
    u_hist = read_outlet_probe_velocity_history(case_dir)
    dp_rel = _window_relative_change(dp_hist[0], dp_hist[1], qoi_window_iters) if dp_hist is not None else None
    u_rel = _window_relative_change(u_hist[0], u_hist[1], qoi_window_iters) if u_hist is not None else None

    qoi_converged = (
        all_res_finite
        and max_res is not None
        and max_res < qoi_max_residual
        and cont_err is not None
        and math.isfinite(cont_err)
        and cont_err < qoi_max_continuity_error
        and dp_rel is not None
        and dp_rel < qoi_max_rel_change
        and u_rel is not None
        and u_rel < qoi_max_rel_change
    )

    return {
        "converged": qoi_converged,
        "converged_by": "qoi" if qoi_converged else None,
        "iterations": sf_log["iterations"],
        "final_residuals": residuals,
        "max_initial_residual": max_res,
        "continuity_error": cont_err,
        "dp_rel_change_500": dp_rel,
        "u_out_rel_change_500": u_rel,
        "window_iters": qoi_window_iters,
        "openfoam_version": sf_log["openfoam_version"],
    }


def parse_checkmesh_log(log_path: Path) -> dict[str, Any]:
    """Parse cell count and mesh status from log.checkMesh."""
    if not log_path.is_file():
        return {"n_cells": None, "mesh_ok": None}
    text = log_path.read_text(encoding="utf-8", errors="replace")
    m_cells = re.search(r"^\s*cells:\s*(\d+)", text, flags=re.MULTILINE)
    return {
        "n_cells": int(m_cells.group(1)) if m_cells else None,
        "mesh_ok": "Mesh OK." in text,
    }


def read_sample_xy(case_dir: Path, time_name: str, line_name: str) -> dict[str, np.ndarray]:
    """Read an OpenFOAM ``sets`` raw ``.xy`` file for ``line_name`` at ``time_name``."""
    sample_dir = case_dir / "postProcessing" / "sample" / time_name
    if not sample_dir.is_dir():
        # Fall back to latest numerically sorted directory under postProcessing/sample
        parent = case_dir / "postProcessing" / "sample"
        if not parent.is_dir():
            raise FileNotFoundError(f"Missing sample directory {parent}")
        dirs = sorted(
            (d for d in parent.iterdir() if d.is_dir()),
            key=lambda p: float(p.name),
        )
        if not dirs:
            raise FileNotFoundError(f"No time subdirectories in {parent}")
        sample_dir = dirs[-1]

    matches = sorted(sample_dir.glob(f"{line_name}_*.xy"))
    if not matches:
        raise FileNotFoundError(f"No sample file matching {line_name}_*.xy in {sample_dir}")

    # Prefer combined _p_U.xy / _U_p.xy; fall back to merging separate _p.xy and _U.xy files.
    combined = [m for m in matches if m.stem.endswith("_p_U") or m.stem.endswith("_U_p")]
    if combined:
        path = combined[0]
        data = np.loadtxt(path, comments="#", dtype=np.float64)
        if data.ndim == 1:
            data = data[None, :]
        if data.shape[1] < 5:
            raise ValueError(
                f"Expected >= 5 columns (coord, p, Ux, Uy, Uz) in {path}, got {data.shape}"
            )
        if path.stem.endswith("_U_p"):
            return {
                "coord": data[:, 0],
                "ux": data[:, 1],
                "uy": data[:, 2],
                "uz": data[:, 3],
                "p": data[:, 4],
            }
        return {
            "coord": data[:, 0],
            "p": data[:, 1],
            "ux": data[:, 2],
            "uy": data[:, 3],
            "uz": data[:, 4],
        }

    u_file = sample_dir / f"{line_name}_U.xy"
    p_file = sample_dir / f"{line_name}_p.xy"
    if u_file.is_file():
        u_data = np.loadtxt(u_file, comments="#", dtype=np.float64)
        if u_data.ndim == 1:
            u_data = u_data[None, :]
        p_col = (
            np.loadtxt(p_file, comments="#", dtype=np.float64).reshape(-1, 2)[:, 1]
            if p_file.is_file()
            else np.zeros(u_data.shape[0], dtype=np.float64)
        )
        return {
            "coord": u_data[:, 0],
            "p": p_col,
            "ux": u_data[:, 1],
            "uy": u_data[:, 2],
            "uz": u_data[:, 3],
        }
    raise FileNotFoundError(f"Unrecognized sample file layout in {sample_dir}: {matches}")


def _default_case_runner(case_dir: Path, timeout: float) -> tuple[bool, str | None]:
    """Execute ``bash run_case.sh`` inside ``case_dir``."""
    try:
        proc = subprocess.run(
            ["bash", "run_case.sh"],
            cwd=case_dir,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return False, f"timeout after {timeout:.0f}s"
    if proc.returncode != 0:
        err_tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-5:]
        reason = f"run_case.sh exit {proc.returncode}: " + " | ".join(err_tail)
        return False, reason
    return True, None
