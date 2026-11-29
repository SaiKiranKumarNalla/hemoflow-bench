import numpy as np
import pytest

import hemoflow
from hemoflow.backends import Backend, FlowResult
from hemoflow.backends.fenicsx import BoundaryConfig, FenicsxBackend, SolverConfig
from hemoflow.backends.openfoam import OpenFoamBackend, evaluate_convergence, parse_openfoam_field
from hemoflow.core import BackendUnavailableError, Case
from hemoflow.physics.two_phase.euler_euler_wu.analytic import poiseuille


def test_backends_registered_and_protocol():
    assert {"fenicsx", "openfoam"} <= set(hemoflow.list_plugins("backend")["backend"])
    assert isinstance(FenicsxBackend(), Backend) and isinstance(OpenFoamBackend(), Backend)


def test_supports():
    class M:
        name = "euler_euler_wu"
    assert FenicsxBackend().supports(M(), None) and not OpenFoamBackend().supports(M(), None)


def test_fenicsx_configs_and_inlet():
    bc = BoundaryConfig()
    assert bc.inlet_function() is poiseuille
    assert SolverConfig().tol_E == 1e-6
    with pytest.raises(ValueError):
        BoundaryConfig(inlet_profile="bogus")
    with pytest.raises(ValueError):
        SolverConfig(cfl_scale=0)


def test_fenicsx_run_requires_dolfinx():
    try:
        import dolfinx  # noqa: F401
        pytest.skip("dolfinx present: covered by test_fenicsx_pipeline")
    except ImportError:
        pass
    case = Case.from_dict({"geometry": {"name": "G2"}, "model": {"name": "newtonian",
                           "params": {"re_p": 1.0, "d_hat": 0.05, "phi_in": 0.3}}})
    with pytest.raises(BackendUnavailableError):
        FenicsxBackend().run(case, ".")


def test_flowresult_exposed_from_backends_base():
    from hemoflow.core.result import FlowResult as core_fr
    assert FlowResult is core_fr


def test_openfoam_scalar_field_parser(tmp_path):
    f = tmp_path / "p"
    f.write_text("FoamFile { version 2.0; format ascii; class volScalarField; object p; }\n"
                 "dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<scalar>\n3\n(\n1\n2\n3\n);\n"
                 "boundaryField { }\n")
    out = parse_openfoam_field(f)
    kind, values = out["internal"]
    assert kind == "nonuniform" and values.tolist() == [1.0, 2.0, 3.0]


def test_openfoam_case_writer_importable_and_template_found():
    from hemoflow.backends.openfoam import case
    assert "controlDict" in case._format_control_dict.__code__.co_names or callable(case.write_case)
    assert "#!/" in case._read_run_case_template()


def test_old_cfd_gen_case_shim_same_function():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        from cfd.gen.case import write_case as old
    from hemoflow.backends.openfoam.case import write_case as new
    assert old is new
