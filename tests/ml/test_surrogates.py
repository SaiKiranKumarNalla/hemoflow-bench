"""Tests for the hemoflow.ml surrogate adapters (mlp / fno / mgn). torch parts skip if absent."""
from __future__ import annotations

import numpy as np
import pytest

from hemoflow.ml.base import Dataset, check_surrogate

torch = pytest.importorskip("torch", reason="torch not installed; surrogate adapters are lazy")


def _scalar_dataset(n=48, d=3, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.uniform(0.5, 2.0, (n, d))
    dp = 10.0 * X[:, 0] + 5.0 * X[:, 1] ** 2 + X[:, 2]
    fw = np.clip(0.5 * X[:, 2] / X[:, 0], 0.0, 1.0)
    return Dataset(inputs=X, fields={"dp_star": dp, "f_window": fw})


def test_mlp_scalar_baseline_fit_predict_save_load(tmp_path):
    from hemoflow.ml.surrogates.mlp import MLPSurrogate

    ds = _scalar_dataset()
    sur = MLPSurrogate(cfg={"epochs": 400, "hidden": 32, "depth": 2, "seed": 0}).fit(ds)
    assert check_surrogate(sur)
    assert sur.name == "mlp"
    assert set(sur.field_names) == {"dp_star", "f_window"}

    pred = sur.predict(ds.inputs)
    assert pred["dp_star"].shape == (ds.n_samples,)
    assert pred["f_window"].shape == (ds.n_samples,)
    rel = np.sqrt(np.mean((pred["dp_star"] - ds.fields["dp_star"]) ** 2)
                  / np.mean(ds.fields["dp_star"] ** 2))
    assert rel < 0.1, f"MLP baseline did not fit the synthetic map (rel L2 {rel:.3f})"

    path = tmp_path / "mlp.pt"
    sur.save(path)
    sur2 = MLPSurrogate.load(path)
    pred2 = sur2.predict(ds.inputs[:7])
    np.testing.assert_allclose(pred2["dp_star"], sur.predict(ds.inputs[:7])["dp_star"], rtol=1e-5)


def test_mlp_rejects_grid_fields():
    from hemoflow.ml.surrogates.mlp import MLPSurrogate

    ds = Dataset(inputs=np.ones((4, 2)), fields={"u": np.zeros((4, 3, 3))})
    with pytest.raises(ValueError, match="scalar"):
        MLPSurrogate(cfg={"epochs": 2}).fit(ds)


def test_fno_grid_fit_predict_save_load(tmp_path):
    from hemoflow.ml.surrogates.fno import FNOSurrogate

    rng = np.random.default_rng(1)
    n, ny, nx = 6, 16, 16
    gx = np.linspace(0.0, 1.0, nx)
    gy = np.linspace(0.0, 1.0, ny)
    X, Y = np.meshgrid(gx, gy)
    inputs = rng.uniform(0.5, 2.0, (n, 2))
    fields = {"u": np.stack([a * np.sin(np.pi * X) * np.cos(np.pi * Y) + b
                             for a, b in inputs])}
    ds = Dataset(inputs=inputs, fields=fields,
                 mask=np.ones((n, ny, nx), dtype=bool), grid=(gx, gy))
    sur = FNOSurrogate(cfg={"epochs": 40, "modes": (4, 4), "width": 16, "n_layers": 2}).fit(ds)
    assert check_surrogate(sur) and sur.name == "fno"

    pred = sur.predict(inputs[:2])
    assert pred["u"].shape == (2, ny, nx)

    path = tmp_path / "fno.pt"
    sur.save(path)
    sur2 = FNOSurrogate.load(path)
    np.testing.assert_allclose(sur2.predict(inputs[:2])["u"], pred["u"], rtol=1e-5, atol=1e-6)


def test_fno_requires_grid_fields():
    from hemoflow.ml.surrogates.fno import FNOSurrogate

    ds = Dataset(inputs=np.ones((4, 2)), fields={"dp": np.zeros(4)})
    with pytest.raises(ValueError, match="grid"):
        FNOSurrogate(cfg={"epochs": 2}).fit(ds)


def test_mgn_adapter_lazy_physicsnemo():
    from hemoflow.ml.surrogates.mgn import MGNPhysicsNeMoSurrogate, physicsnemo_available

    assert isinstance(physicsnemo_available(), bool)
    ds = Dataset(inputs=np.ones((2, 1)), fields={"u": np.zeros((2, 4, 1))},
                 meta={"edges": np.array([[0, 1], [1, 2]])})
    mgn = MGNPhysicsNeMoSurrogate()
    assert check_surrogate(mgn) or hasattr(mgn, "fit")
    if physicsnemo_available():
        pytest.skip("physicsnemo installed on this host")
    with pytest.raises(NotImplementedError, match="physicsnemo"):
        mgn.fit(ds)
