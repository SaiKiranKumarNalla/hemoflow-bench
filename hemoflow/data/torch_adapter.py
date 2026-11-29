"""Optional PyTorch adapter; torch is imported only when :func:`torch_dataset` is called."""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from hemoflow.data.corpus import DEFAULT_FIELDS, Corpus


def torch_dataset(
    corpus: Corpus,
    run_ids: Sequence[str],
    fields: Sequence[str] = DEFAULT_FIELDS,
    norm: dict[str, dict[str, float]] | None = None,
    scalar_keys: Sequence[str] = (),
) -> Any:
    """``torch.utils.data.Dataset`` yielding ``{"x": (C, ny, nx), "mask": (ny, nx), "scalars": (K,), "run_id"}``.

    Fields are normalised with ``norm`` (from :meth:`Corpus.norm_stats`) and zeroed outside the fluid mask.
    All runs must share one grid shape (use one family, or families with equal grids).
    """
    import torch  # lazy: keep ``import hemoflow.data`` torch-free
    from torch.utils.data import Dataset

    ids = list(run_ids)
    scal = corpus.scalar_table(list(scalar_keys), ids) if scalar_keys else np.zeros((len(ids), 0))

    class _CorpusDataset(Dataset):
        def __len__(self) -> int:
            return len(ids)

        def __getitem__(self, i: int) -> dict[str, Any]:
            s = corpus.load(ids[i])
            x = np.stack([s.field(f) for f in fields]).astype(np.float32)
            if norm is not None:
                for c, f in enumerate(fields):
                    x[c] = (x[c] - norm[f]["mean"]) / norm[f]["std"]
            x = np.where(s.mask[None], x, 0.0).astype(np.float32)
            return {"x": torch.from_numpy(x), "mask": torch.from_numpy(s.mask),
                    "scalars": torch.from_numpy(scal[i].astype(np.float32)), "run_id": ids[i]}

    return _CorpusDataset()
