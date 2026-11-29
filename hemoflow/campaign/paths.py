"""Locations of campaign data recipes (design ``.jsonl`` files and worked examples).

Recipes are data, not code: they live in the top-level ``recipes/`` folder of the repository.
"""
from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
RECIPES_DIR = REPO_ROOT / "recipes"
DESIGNS_DIR = RECIPES_DIR / "designs"
EXAMPLES_DIR = RECIPES_DIR / "examples"
