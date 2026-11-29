import importlib
import json
import warnings

import numpy as np
import pytest

from hemoflow.campaign import manifest as mf
from hemoflow.campaign.paths import DESIGNS_DIR, EXAMPLES_DIR
from hemoflow.campaign.runner import docker_command, run_campaign


class FakeResult:
    def __init__(self, scalars):
        self.scalars = scalars
        self.metadata = {}

    def save(self, path):
        np.savez(path, v=np.arange(3))


class FakeBackend:
    name = "fake"

    def __init__(self, fail=()):
        self.fail, self.calls = set(fail), []

    def run(self, case, workdir):
        self.calls.append(case["run_id"])
        if case["run_id"] in self.fail:
            raise RuntimeError("boom")
        assert workdir.is_dir()
        return FakeResult({"dp_star": float(case["x"]) * 2})


def cases(n=4):
    return [{"run_id": f"R{i}", "family": "g1", "x": i} for i in range(n)]


def test_recipes_exist():
    assert (DESIGNS_DIR / "paired_design.jsonl").is_file()
    assert EXAMPLES_DIR.is_dir()
    assert len(mf.load_design_jsonl(DESIGNS_DIR / "paired_design.jsonl")) > 0


def test_manifest_last_ok_and_dedupe(tmp_path):
    p = tmp_path / "m.jsonl"
    for r in [{"run_id": "a", "status": "ok", "v": 1}, {"run_id": "a", "status": "failed"},
              {"run_id": "b", "status": "failed"}, {"run_id": "b", "status": "ok", "v": 2}]:
        mf.append_manifest_row(p, r)
    rows = mf.load_manifest(p)
    assert mf.last_ok_rows(rows)["a"]["v"] == 1 and mf.last_ok_rows(rows)["b"]["v"] == 2
    assert [r["status"] for r in mf.dedupe_manifest_rows(rows)] == ["failed", "ok"]


def test_run_campaign_resume(tmp_path):
    be = FakeBackend(fail={"R2"})
    s1 = run_campaign(be, cases(), tmp_path, workers=2)
    assert (s1["run"], s1["ok"], s1["failed"], s1["skipped"]) == (4, 3, 1, 0)
    rows = mf.load_manifest(tmp_path / "manifest.jsonl")
    ok = mf.last_ok_rows(rows)
    assert set(ok) == {"R0", "R1", "R3"}
    assert ok["R3"]["scalars"] == {"dp_star": 6.0} and ok["R3"]["sha256"]
    assert (tmp_path / "npz" / "G1" / "R3.npz").is_file()
    be2 = FakeBackend()
    s2 = run_campaign(be2, cases(), tmp_path)
    assert be2.calls == ["R2"] and s2["skipped"] == 3 and s2["ok"] == 1


def test_run_campaign_backend_by_name_and_errors(tmp_path):
    from hemoflow import registry
    with pytest.raises((LookupError, KeyError)):
        run_campaign("does-not-exist", cases(1), tmp_path)
    if "backend" in registry.KINDS:  # registry may gain the kind later
        registry.register_plugin("backend", "fake-test", FakeBackend)
        assert run_campaign("fake-test", cases(1), tmp_path / "w")["ok"] == 1
    with pytest.raises(ValueError):
        run_campaign(FakeBackend(), cases(1), tmp_path, executor="slurm")


def test_docker_command(tmp_path):
    cmd = docker_command("img:1", tmp_path, "fenicsx", tmp_path / "jobs" / "R0" / "record.json")
    assert cmd[:3] == ["docker", "run", "--rm"] and "/work/jobs/R0/record.json" in cmd and "fenicsx" in cmd


@pytest.mark.parametrize("name", ["design_gci", "design_m1", "design_paired", "gci"])
def test_campaign_shims(name):
    import sys
    sys.modules.pop(f"campaign.{name}", None)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        old = importlib.import_module(f"campaign.{name}")
    new = importlib.import_module(f"hemoflow.campaign.{name}")
    assert old is new and any(issubclass(x.category, DeprecationWarning) for x in w)


def test_design_golden_m1_count():
    from hemoflow.campaign.design_m1 import generate_design
    a, b = generate_design(), generate_design()
    assert a == b and len(a) == len(mf.load_design_jsonl(DESIGNS_DIR / "m1_design.jsonl"))
    assert json.loads(json.dumps(a[0])) == mf.load_design_jsonl(DESIGNS_DIR / "m1_design.jsonl")[0]
