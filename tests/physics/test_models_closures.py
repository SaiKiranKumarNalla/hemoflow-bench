import numpy as np
import pytest

import hemoflow
from hemoflow.physics import BackendContext, EulerEulerWu, Model, Newtonian, Carreau, Quemada
from hemoflow.physics.closures import depth_drag, wall_lift, lift, constants
from hemoflow.physics.single_phase import CarreauParams, SinglePhaseParams
from hemoflow.physics.two_phase.euler_euler_wu import EulerEulerConfig


def test_models_registered_and_follow_protocol():
    names = hemoflow.list_plugins("model")["model"]
    assert {"newtonian", "carreau", "quemada", "euler_euler_wu"} <= set(names)
    for m in (EulerEulerWu.v4(10.0, 0.063, 0.3, 2092.0), Newtonian(), Carreau(), Quemada()):
        assert isinstance(m, Model)


def test_euler_euler_groups_and_fields():
    m = EulerEulerWu.v4(10.0, 0.063, 0.3, 2092.0)
    assert m.fields == ("u", "w", "p", "phi")
    assert m.star_groups()["Re"] == 10.0 and m.parameters.qdeg == 4   # frozen default


def test_v4_preset_frozen():
    c = EulerEulerConfig.v4_wu(10.0, 0.063, 0.3, 2092.0)
    assert (c.viscosity, c.drag, c.lift, c.migration) == (
        "wu_shear_thinning", "wu_rusche_issa", "saffman_plus_twowall", "phillips_nonlocal")
    assert c.form == "wu-phase" and c.qdeg == 4


def test_single_phase_viscosity():
    assert Newtonian().viscosity(1.0, 0.3) == 1.0
    carreau = Carreau(CarreauParams())
    assert carreau.viscosity(0.0) == pytest.approx(5.0)
    assert 1.0 < carreau.viscosity(1e6) < carreau.viscosity(1.0) < 5.0   # monotone shear-thinning
    assert Quemada(SinglePhaseParams(phi_in=0.4)).viscosity(10.0) > 1.0


@pytest.mark.xfail(strict=True, reason="pre-existing: V1/V2 limit presets use drag='none', which is not a registered drag closure")
def test_single_phase_limit_presets_resolve():
    Newtonian().euler_config()


def test_wall_lift_split_two_wall_vanishes_at_centreline():
    # symmetric channel psi = y(1-y)/2, centreline y=0.5: grad_psi = 0 -> opposing lifts cancel
    d = 0.063
    f1 = wall_lift.wall_law(np.array(0.5), 0.5 * d)
    assert wall_lift.abkarian_twowall is lift.abkarian_twowall
    gp = np.array([1e-12, 0.0])
    out = wall_lift.abkarian_twowall(0.3, 1.0, gp, 0.125, constants.WALL_LIFT_C, d)
    assert np.allclose(out, 0.0, atol=1e-6) and f1 > 0


def test_depth_drag_coefficients():
    assert depth_drag.plasma_friction(0.7, 0.2) == pytest.approx(12 * 0.7 / 0.04)
    assert depth_drag.rbc_friction(2.0, 0.2) == pytest.approx(6 * 2.0 / 0.04)
    assert depth_drag.gdot_depth_term(0.2) == pytest.approx(300.0)


def test_nonlocal_phillips_registered():
    assert "phillips_nonlocal" in hemoflow.list_plugins("migration")["migration"]


def test_backend_context_is_dict():
    assert BackendContext(W=1)["W"] == 1
