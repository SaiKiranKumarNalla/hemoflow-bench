"""Export a corpus to a Hugging Face / Kaggle ready folder (no upload is performed)."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

from hemoflow.campaign.manifest import compute_sha256
from hemoflow.data.corpus import Corpus


def export_corpus(
    corpus: Corpus,
    out_dir: str | Path,
    *,
    title: str = "hemoflow 2D blood-flow corpus",
    license_id: str = "cc-by-4.0",
    description: str = "Synthetic 2D microfluidic blood-flow simulations (star units). No patient data.",
    kaggle_id: str = "OWNER/hemoflow-corpus",
) -> Path:
    """Copy ok runs (``data/<FAMILY>/<run_id>.npz``), write ``manifest.jsonl`` (ok rows), ``checksums.sha256``,
    a Hugging Face ``README.md`` dataset card and Kaggle ``dataset-metadata.json``. Returns ``out_dir``."""
    out = Path(out_dir)
    data_root = out / "data"
    data_root.mkdir(parents=True, exist_ok=True)
    lines, rows_out = [], []
    for rid in corpus.run_ids():
        row = dict(corpus.rows[rid])
        fam = str(row["family"]).upper()
        dst = data_root / fam / f"{rid}.npz"
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(corpus.npz_path(rid), dst)
        digest = compute_sha256(dst)
        lines.append(f"{digest}  data/{fam}/{rid}.npz")
        row["npz_path"] = f"data/{fam}/{rid}.npz"
        row["sha256"] = digest
        row.pop("case_dir", None)
        rows_out.append(row)
    with (out / "manifest.jsonl").open("w", encoding="utf-8") as fh:
        for r in rows_out:
            fh.write(json.dumps(r) + "\n")
    (out / "checksums.sha256").write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
    fams = ", ".join(corpus.families())
    (out / "README.md").write_text(
        f"---\nlicense: {license_id}\ntags: [cfd, blood-flow, microfluidics, physics-ml]\n---\n# {title}\n\n"
        f"{description}\n\n- runs: {len(rows_out)}\n- families: {fams}\n- layout: `data/<FAMILY>/<run_id>.npz`, "
        "`manifest.jsonl` (one row per run), `checksums.sha256`\n",
        encoding="utf-8",
    )
    (out / "dataset-metadata.json").write_text(
        json.dumps({"title": title, "id": kaggle_id, "licenses": [{"name": "CC-BY-4.0"}]}, indent=2), encoding="utf-8")
    return out
