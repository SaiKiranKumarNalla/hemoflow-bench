"""Scalar-output MLP baseline surrogate: design parameters -> scalar QoIs.

Maps ``inputs`` ``(n, d)`` (design parameters such as Re, phi_in, geometry ratios) to the
**scalar** fields of a :class:`~hemoflow.ml.base.Dataset` — e.g. ``dp_star`` and the window
fractions (``f_window``) — via a small MLP trained with Adam on the MSE in standardised
space, keeping the best-validation checkpoint. Grid-valued fields are NOT handled here;
use :mod:`hemoflow.ml.surrogates.fno` (grids) or :mod:`hemoflow.ml.surrogates.mgn` (meshes).

torch is an **optional** dependency and is imported lazily inside ``fit`` / ``predict`` /
``save`` / ``load``; importing this module never imports torch.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping

import numpy as np

from ..base import Dataset

__all__ = ["MLPSurrogate", "DEFAULT_MLP_CFG"]

DEFAULT_MLP_CFG: dict[str, Any] = {
    "hidden": 64,        # hidden width
    "depth": 2,          # hidden layers
    "epochs": 2000,
    "lr": 3.0e-3,
    "weight_decay": 0.0,
    "val_fraction": 0.2,
    "seed": 0,
    "activation": "silu",
}


def _require_torch():
    try:
        import torch
    except ImportError as exc:  # pragma: no cover - depends on host
        raise ImportError(
            "MLPSurrogate requires PyTorch (optional hemoflow.ml dependency); "
            "install torch to fit/predict with the MLP baseline"
        ) from exc
    return torch


def _build_mlp(torch, n_in: int, n_out: int, hidden: int, depth: int, activation: str):
    act = {"silu": torch.nn.SiLU, "tanh": torch.nn.Tanh, "relu": torch.nn.ReLU}[activation]
    layers: list = []
    size = n_in
    for _ in range(depth):
        layers += [torch.nn.Linear(size, hidden), act()]
        size = hidden
    layers.append(torch.nn.Linear(size, n_out))
    return torch.nn.Sequential(*layers)


class MLPSurrogate:
    """Scalar-output baseline implementing the :class:`~hemoflow.ml.base.Surrogate` protocol.

    ``fit`` reads only the ``(n,)`` scalar fields of the dataset (targets); ``predict``
    returns a dict with one ``(m,)`` array per scalar field name.
    """

    name = "mlp"

    def __init__(self, cfg: Mapping[str, Any] | None = None) -> None:
        self.cfg: dict[str, Any] = dict(DEFAULT_MLP_CFG)
        if cfg:
            self.cfg.update(cfg)
        self.field_names: list[str] = []
        self._net = None
        self._x_mean = self._x_std = None
        self._y_mean = self._y_std = None

    # ------------------------------------------------------------------ fit
    def fit(self, dataset: Dataset, cfg: Mapping[str, Any] | None = None) -> "MLPSurrogate":
        torch = _require_torch()
        if cfg:
            self.cfg.update(cfg)
        scalars = dataset.scalar_fields()
        if not scalars:
            raise ValueError(
                "MLPSurrogate is the scalar-output baseline: the dataset has no (n,) "
                "fields; use hemoflow.ml.surrogates.fno for grid fields"
            )
        self.field_names = list(scalars)
        X = dataset.inputs
        Y = np.column_stack([scalars[k] for k in self.field_names])

        c = self.cfg
        rng = np.random.default_rng(int(c["seed"]))
        perm = rng.permutation(dataset.n_samples)
        n_val = max(1, int(round(c["val_fraction"] * dataset.n_samples))) if dataset.n_samples > 1 else 0
        val_idx, tr_idx = perm[:n_val], perm[n_val:]
        if tr_idx.size == 0:
            tr_idx = perm
            val_idx = perm

        self._x_mean = X[tr_idx].mean(axis=0)
        self._x_std = X[tr_idx].std(axis=0)
        self._x_std[self._x_std == 0.0] = 1.0
        self._y_mean = Y[tr_idx].mean(axis=0)
        self._y_std = Y[tr_idx].std(axis=0)
        self._y_std[self._y_std == 0.0] = 1.0

        Xt = torch.as_tensor((X[tr_idx] - self._x_mean) / self._x_std, dtype=torch.float32)
        Yt = torch.as_tensor((Y[tr_idx] - self._y_mean) / self._y_std, dtype=torch.float32)
        Xv = torch.as_tensor((X[val_idx] - self._x_mean) / self._x_std, dtype=torch.float32)
        Yv = torch.as_tensor((Y[val_idx] - self._y_mean) / self._y_std, dtype=torch.float32)

        torch.manual_seed(int(c["seed"]))
        self._net = _build_mlp(torch, X.shape[1], Y.shape[1], int(c["hidden"]), int(c["depth"]), str(c["activation"]))
        opt = torch.optim.Adam(self._net.parameters(), lr=float(c["lr"]), weight_decay=float(c["weight_decay"]))
        loss_fn = torch.nn.MSELoss()
        best_val, best_state = float("inf"), None
        for _ in range(int(c["epochs"])):
            self._net.train()
            opt.zero_grad()
            loss = loss_fn(self._net(Xt), Yt)
            loss.backward()
            opt.step()
            self._net.eval()
            with torch.no_grad():
                val = float(loss_fn(self._net(Xv), Yv))
            if val < best_val:
                best_val = val
                best_state = {k: v.detach().clone() for k, v in self._net.state_dict().items()}
        if best_state is not None:
            self._net.load_state_dict(best_state)
        self._net.eval()
        self.best_val_loss_ = best_val
        return self

    # -------------------------------------------------------------- predict
    def predict(self, inputs: np.ndarray) -> dict[str, np.ndarray]:
        torch = _require_torch()
        if self._net is None:
            raise RuntimeError("MLPSurrogate is not fitted; call fit() or load() first")
        X = np.asarray(inputs, dtype=float)
        if X.ndim == 1:
            X = X.reshape(1, -1)
        with torch.no_grad():
            z = self._net(torch.as_tensor((X - self._x_mean) / self._x_std, dtype=torch.float32))
        Y = z.numpy() * self._y_std + self._y_mean
        return {k: Y[:, j] for j, k in enumerate(self.field_names)}

    # ------------------------------------------------------------ save/load
    def save(self, path) -> None:
        torch = _require_torch()
        if self._net is None:
            raise RuntimeError("MLPSurrogate is not fitted; nothing to save")
        torch.save(
            {
                "cfg": self.cfg,
                "field_names": self.field_names,
                "state_dict": self._net.state_dict(),
                "x_mean": self._x_mean,
                "x_std": self._x_std,
                "y_mean": self._y_mean,
                "y_std": self._y_std,
            },
            Path(path),
        )

    @classmethod
    def load(cls, path) -> "MLPSurrogate":
        torch = _require_torch()
        blob = torch.load(Path(path), map_location="cpu", weights_only=False)
        obj = cls(cfg=blob["cfg"])
        obj.field_names = list(blob["field_names"])
        n_in = blob["x_mean"].shape[0]
        n_out = blob["y_mean"].shape[0]
        obj._net = _build_mlp(torch, n_in, n_out, int(blob["cfg"]["hidden"]), int(blob["cfg"]["depth"]), str(blob["cfg"]["activation"]))
        obj._net.load_state_dict(blob["state_dict"])
        obj._net.eval()
        obj._x_mean, obj._x_std = blob["x_mean"], blob["x_std"]
        obj._y_mean, obj._y_std = blob["y_mean"], blob["y_std"]
        return obj
