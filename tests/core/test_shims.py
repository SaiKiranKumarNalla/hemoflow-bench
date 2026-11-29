import subprocess
import sys

import pytest


def _run(code):
    return subprocess.run([sys.executable, "-W", "always::DeprecationWarning", "-c", code],
                          capture_output=True, text=True)


@pytest.mark.parametrize("old,new", [
    ("hemoflow.registry", "hemoflow.core.registry"),
    ("hemoflow.closures.viscosity", "hemoflow.physics.closures.viscosity"),
    ("hemoflow.closures.lift", "hemoflow.physics.closures.lift"),
    ("hemoflow.solver.formulation", "hemoflow.backends.fenicsx.formulation"),
    ("hemoflow.solver.stationary", "hemoflow.backends.fenicsx.stationary"),
    ("hemoflow.solver.result", "hemoflow.core.result"),
    ("hemoflow.solver.analytic", "hemoflow.physics.two_phase.euler_euler_wu.analytic"),
])
def test_old_module_is_new_module_with_warning(old, new):
    r = _run(f"import {old} as o, {new} as n; assert o is n; print('ok')")
    assert r.returncode == 0, r.stderr
    assert "DeprecationWarning" in r.stderr and "ok" in r.stdout


def test_solver_config_shim_exports_all_three():
    r = _run("from hemoflow.solver.config import EulerEulerConfig, BoundaryConfig, SolverConfig; print('ok')")
    assert r.returncode == 0 and "DeprecationWarning" in r.stderr


def test_plain_import_emits_no_deprecation():
    r = _run("import warnings; warnings.simplefilter('error', DeprecationWarning); import hemoflow; print('ok')")
    assert r.returncode == 0, r.stderr


def test_top_level_solver_attribute():
    r = _run("import hemoflow; assert hemoflow.solver.FlowResult is hemoflow.FlowResult; print('ok')")
    assert r.returncode == 0, r.stderr
