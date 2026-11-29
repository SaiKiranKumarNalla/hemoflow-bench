"""Tests for hemoflow.ml.base (Dataset + Surrogate protocol) — pure Python, no torch."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from hemoflow.ml.base import (
    Dataset,
    Surrogate,
    check_surrogate,
    load_surrogate,
    save_surrogate,
)

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_dataset_shapes_and_scalars():
    rng = np.random.default_rng(0)
    X = rng.uniform(0.5, 2.0, (10, 3))
    ds = Dataset(
        inputs=X,
        fields={"dp_star": rng.normal(size=10), "u": rng.normal(size=(10, 4, 5))},
        mask=np.ones((10, 4, 5), dtype=bool),
    )
    assert ds.n_samples == 10 and ds.n_inputs == 3
    assert set(ds.scalar_fields()) == {"dp_star"}
    assert ds.field_shapes()["u"] == (10, 4, 5)


def test_dataset_rejects_bad_shapes():
    with pytest.raises(ValueError):
        Dataset(inputs=np.zeros(5), fields={"y": np.zeros(5)})          # inputs must be 2D
    with pytest.raises(ValueError):
        Dataset(inputs=np.zeros((5, 2)), fields={})                      # fields non-empty
    with pytest.raises(ValueError):
        Dataset(inputs=np.zeros((5, 2)), fields={"y": np.zeros(4)})      # leading dim != n
    with pytest.raises(ValueError):
        Dataset(inputs=np.zeros((5, 2)), fields={"y": np.zeros(5)},
                mask=np.zeros(4, dtype=bool))                            # mask leading dim != n
    with pytest.raises(ValueError):
        Dataset(inputs=np.zeros((5, 2)), fields={"u": np.zeros((5, 3, 3))},
                mask=np.zeros((5, 4, 4), dtype=bool))                    # mask incompatible


def test_dataset_npz_roundtrip(tmp_path):
    rng = np.random.default_rng(1)
    gx = np.linspace(0, 1, 4)
    gy = np.linspace(0, 1, 3)
    ds = Dataset(
        inputs=rng.normal(size=(6, 2)),
        fields={"dp_star": rng.normal(size=6), "p": rng.normal(size=(6, 3, 4))},
        mask=np.ones((6, 3, 4), dtype=bool),
        grid=(gx, gy),
        meta={"family": "G1"},
    )
    path = tmp_path / "ds.npz"
    ds.to_npz(path)
    ds2 = Dataset.from_npz(path)
    np.testing.assert_allclose(ds2.inputs, ds.inputs)
    np.testing.assert_allclose(ds2.fields["p"], ds.fields["p"])
    np.testing.assert_allclose(ds2.fields["dp_star"], ds.fields["dp_star"])
    assert ds2.mask is not None and ds2.mask.all()
    np.testing.assert_allclose(ds2.grid[0], gx)
    assert ds2.meta["family"] == "G1"


class _DummySurrogate:
    name = "dummy"

    def __init__(self):
        self.w = 0.0

    def fit(self, dataset, cfg=None):
        self.w = float(np.mean(dataset.fields["y"]))
        return self

    def predict(self, inputs):
        return {"y": np.full(len(inputs), self.w)}

    def save(self, path):
        import pickle

        with Path(path).open("wb") as fh:
            pickle.dump(self, fh)

    @classmethod
    def load(cls, path):
        import pickle

        with Path(path).open("rb") as fh:
            return pickle.load(fh)


def test_surrogate_protocol_and_pickle_helpers(tmp_path):
    ds = Dataset(inputs=np.ones((4, 2)), fields={"y": np.arange(4.0)})
    sur = _DummySurrogate().fit(ds)
    assert check_surrogate(sur)
    assert isinstance(sur, Surrogate)
    pred = sur.predict(np.ones((3, 2)))
    assert pred["y"].shape == (3,) and np.allclose(pred["y"], 1.5)

    path = tmp_path / "sur.pkl"
    save_surrogate(sur, path)
    sur2 = load_surrogate(path)
    assert check_surrogate(sur2) and sur2.w == pytest.approx(1.5)
    # own save/load classmethod path
    sur.save(path)
    sur3 = _DummySurrogate.load(path)
    assert sur3.w == pytest.approx(1.5)


def test_import_hemoflow_and_ml_is_host_safe():
    """`import hemoflow` and the ml/validation subpackages must not import torch/dolfinx."""
    code = (
        "import sys;"
        "import hemoflow, hemoflow.ml, hemoflow.ml.surrogates, hemoflow.ml.bridges,"
        " hemoflow.ml.pinn, hemoflow.validation;"
        "assert 'torch' not in sys.modules, 'torch leaked into host-safe import';"
        "assert 'dolfinx' not in sys.modules, 'dolfinx leaked into host-safe import';"
        "print('host-safe ok')"
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                       cwd=REPO_ROOT)
    assert r.returncode == 0, r.stderr
    assert "host-safe ok" in r.stdout
