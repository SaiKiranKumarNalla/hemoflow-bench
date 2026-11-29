"""FNO adapter: 2D Fourier Neural Operator mapping grid inputs -> grid fields (masked MSE).

Dataset contract (see :class:`~hemoflow.ml.base.Dataset`): fields with shape
``(n, ny, nx)`` are the prediction targets; the FNO input channels are the ``(n, d)``
design parameters broadcast onto the grid plus any extra input fields named ``in_*``
(e.g. an inlet/BC field). ``mask`` (``(n, ny, nx)`` or ``(ny, nx)``) restricts the loss
and the reported fields to fluid cells. ``grid`` (optional ``(x, y)``) is stored for
consumers; the network itself is resolution-independent (spectral convolutions).

torch is an **optional** dependency, imported lazily inside ``fit`` / ``predict`` /
``save`` / ``load``; importing this module never imports torch.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping

import numpy as np

from ..base import Dataset

__all__ = ["FNOSurrogate", "DEFAULT_FNO_CFG"]

DEFAULT_FNO_CFG: dict[str, Any] = {
    "modes": (8, 8),     # Fourier modes kept per axis
    "width": 32,         # lifted channel width
    "n_layers": 4,
    "epochs": 500,
    "lr": 1.0e-3,
    "weight_decay": 0.0,
    "seed": 0,
}


def _require_torch():
    try:
        import torch
    except ImportError as exc:  # pragma: no cover - depends on host
        raise ImportError(
            "FNOSurrogate requires PyTorch (optional hemoflow.ml dependency); "
            "install torch to fit/predict with the FNO adapter"
        ) from exc
    return torch


def _build_fno(torch, c_in: int, c_out: int, modes: tuple[int, int], width: int, n_layers: int):
    """Build a small FNO2d: lift -> [spectral conv + pointwise linear] x n -> project."""

    class SpectralConv2d(torch.nn.Module):
        def __init__(self, in_ch, out_ch, m1, m2):
            super().__init__()
            self.in_ch, self.out_ch, self.m1, self.m2 = in_ch, out_ch, m1, m2
            scale = 1.0 / (in_ch * out_ch)
            self.weight = torch.nn.Parameter(
                scale * torch.randn(in_ch, out_ch, m1, m2, dtype=torch.cfloat)
            )

        def forward(self, x):
            # x: (b, c, ny, nx)
            x_ft = torch.fft.rfft2(x)
            out_ft = torch.zeros(
                x.shape[0], self.out_ch, x.shape[2], x.shape[3] // 2 + 1,
                dtype=torch.cfloat, device=x.device,
            )
            out_ft[:, :, : self.m1, : self.m2] = torch.einsum(
                "bixy,ioxy->boxy", x_ft[:, :, : self.m1, : self.m2], self.weight
            )
            return torch.fft.irfft2(out_ft, s=(x.shape[2], x.shape[3]))

    class FNO2d(torch.nn.Module):
        def __init__(self):
            super().__init__()
            m1, m2 = modes
            self.lift = torch.nn.Conv2d(c_in, width, 1)
            self.convs = torch.nn.ModuleList(
                [SpectralConv2d(width, width, m1, m2) for _ in range(n_layers)]
            )
            self.linears = torch.nn.ModuleList(
                [torch.nn.Conv2d(width, width, 1) for _ in range(n_layers)]
            )
            self.project = torch.nn.Conv2d(width, c_out, 1)

        def forward(self, x):
            x = self.lift(x)
            for conv, lin in zip(self.convs, self.linears):
                x = torch.tanh(conv(x) + lin(x))
            return self.project(x)

    return FNO2d()


class FNOSurrogate:
    """FNO adapter implementing the :class:`~hemoflow.ml.base.Surrogate` protocol on grids."""

    name = "fno"

    def __init__(self, cfg: Mapping[str, Any] | None = None) -> None:
        self.cfg: dict[str, Any] = dict(DEFAULT_FNO_CFG)
        if cfg:
            self.cfg.update(cfg)
        self.cfg["modes"] = tuple(self.cfg["modes"])
        self.field_names: list[str] = []
        self.grid = None
        self._grid_shape = (0, 0)
        self._net = None
        self._x_mean = self._x_std = None
        self._y_mean = self._y_std = None

    # ------------------------------------------------------------------ fit
    def fit(self, dataset: Dataset, cfg: Mapping[str, Any] | None = None) -> "FNOSurrogate":
        torch = _require_torch()
        if cfg:
            self.cfg.update(cfg)
            self.cfg["modes"] = tuple(self.cfg["modes"])
        grid_fields = {k: v for k, v in dataset.fields.items() if v.ndim == 3}
        if not grid_fields:
            raise ValueError(
                "FNOSurrogate needs grid fields of shape (n, ny, nx); "
                "use hemoflow.ml.surrogates.mlp for scalar outputs"
            )
        self.field_names = list(grid_fields)
        self.grid = dataset.grid
        n, ny, nx = grid_fields[self.field_names[0]].shape
        self._grid_shape = (ny, nx)
        for k, v in grid_fields.items():
            if v.shape != (n, ny, nx):
                raise ValueError(f"grid field {k!r} shape {v.shape} != {(n, ny, nx)}")

        # input channels: broadcast design params + optional extra "in_*" grid fields
        in_fields = {k[3:]: v for k, v in dataset.fields.items() if k.startswith("in_") and v.ndim == 3}
        c_in = dataset.n_inputs + len(in_fields)
        X = np.zeros((n, c_in, ny, nx))
        for j in range(dataset.n_inputs):
            X[:, j] = dataset.inputs[:, j][:, None, None]
        for j, (k, v) in enumerate(in_fields.items()):
            X[:, dataset.n_inputs + j] = v

        Y = np.stack([grid_fields[k] for k in self.field_names], axis=1)  # (n, c_out, ny, nx)
        mask = dataset.mask
        if mask is None:
            mask = np.ones((n, ny, nx), dtype=bool)
        elif mask.ndim == 2:
            mask = np.broadcast_to(mask, (n, ny, nx))
        elif mask.ndim == 1:
            mask = np.broadcast_to(mask[:, None, None], (n, ny, nx))

        c = self.cfg
        self._x_mean = X.reshape(n, c_in, -1).mean(axis=(0, 2))
        self._x_std = X.reshape(n, c_in, -1).std(axis=(0, 2))
        self._x_std[self._x_std == 0.0] = 1.0
        self._y_mean = Y.reshape(n, len(self.field_names), -1).mean(axis=(0, 2))
        self._y_std = Y.reshape(n, len(self.field_names), -1).std(axis=(0, 2))
        self._y_std[self._y_std == 0.0] = 1.0

        Xt = torch.as_tensor((X - self._x_mean[None, :, None, None]) / self._x_std[None, :, None, None], dtype=torch.float32)
        Yt = torch.as_tensor((Y - self._y_mean[None, :, None, None]) / self._y_std[None, :, None, None], dtype=torch.float32)
        Mt = torch.as_tensor(mask, dtype=torch.float32)

        torch.manual_seed(int(c["seed"]))
        self._net = _build_fno(torch, c_in, len(self.field_names), self.cfg["modes"], int(c["width"]), int(c["n_layers"]))
        opt = torch.optim.Adam(self._net.parameters(), lr=float(c["lr"]), weight_decay=float(c["weight_decay"]))
        for _ in range(int(c["epochs"])):
            self._net.train()
            opt.zero_grad()
            pred = self._net(Xt)
            diff = (pred - Yt) * Mt
            loss = (diff**2).sum() / Mt.sum().clamp_min(1.0)
            loss.backward()
            opt.step()
        self._net.eval()
        self.final_loss_ = float(loss.detach())
        return self

    # -------------------------------------------------------------- predict
    def predict(self, inputs: np.ndarray) -> dict[str, np.ndarray]:
        """Predict grid fields for ``inputs`` ``(m, d)``; needs the fit-time grid shape."""
        torch = _require_torch()
        if self._net is None:
            raise RuntimeError("FNOSurrogate is not fitted; call fit() or load() first")
        X = np.asarray(inputs, dtype=float)
        if X.ndim == 1:
            X = X.reshape(1, -1)
        m = X.shape[0]
        ny, nx = self._grid_shape
        c_in = self._net.lift.in_channels
        Xin = np.zeros((m, c_in, ny, nx))
        for j in range(X.shape[1]):
            Xin[:, j] = X[:, j][:, None, None]
        with torch.no_grad():
            z = self._net(torch.as_tensor((Xin - self._x_mean[None, :, None, None]) / self._x_std[None, :, None, None], dtype=torch.float32))
        Y = z.numpy() * self._y_std[None, :, None, None] + self._y_mean[None, :, None, None]
        return {k: Y[:, j] for j, k in enumerate(self.field_names)}

    # ------------------------------------------------------------ save/load
    def save(self, path) -> None:
        torch = _require_torch()
        if self._net is None:
            raise RuntimeError("FNOSurrogate is not fitted; nothing to save")
        torch.save(
            {
                "cfg": self.cfg,
                "field_names": self.field_names,
                "grid_shape": self._grid_shape,
                "state_dict": self._net.state_dict(),
                "x_mean": self._x_mean,
                "x_std": self._x_std,
                "y_mean": self._y_mean,
                "y_std": self._y_std,
            },
            Path(path),
        )

    @classmethod
    def load(cls, path) -> "FNOSurrogate":
        torch = _require_torch()
        blob = torch.load(Path(path), map_location="cpu", weights_only=False)
        obj = cls(cfg=blob["cfg"])
        obj.field_names = list(blob["field_names"])
        obj._grid_shape = tuple(blob["grid_shape"])
        c_in = blob["x_mean"].shape[0]
        c_out = blob["y_mean"].shape[0]
        obj._net = _build_fno(torch, c_in, c_out, tuple(blob["cfg"]["modes"]), int(blob["cfg"]["width"]), int(blob["cfg"]["n_layers"]))
        obj._net.load_state_dict(blob["state_dict"])
        obj._net.eval()
        obj._x_mean, obj._x_std = blob["x_mean"], blob["x_std"]
        obj._y_mean, obj._y_std = blob["y_mean"], blob["y_std"]
        return obj
