"""Tests for the optional bridges stubs (pure Python)."""
from __future__ import annotations

import pytest

from hemoflow.ml.bridges import PhysicsNeMoBridge, physicsnemo_available


def test_physicsnemo_availability_probe():
    assert isinstance(physicsnemo_available(), bool)


def test_bridge_stub_raises_not_implemented_without_physicsnemo():
    if physicsnemo_available():
        pytest.skip("physicsnemo installed on this host")
    bridge = PhysicsNeMoBridge()
    assert bridge.name == "physicsnemo"
    with pytest.raises(NotImplementedError):
        bridge.wrap_surrogate(object())
    with pytest.raises(NotImplementedError):
        bridge.train_pino(object())
    with pytest.raises(NotImplementedError):
        bridge.export_onnx(object(), "out.onnx")
