# WP_DOCS report

Work done on branch `wp/docs` per `WP_DOCS.md`. No `.py` file was edited.

## 1. New `README.md` (116 lines, limit 150)

Rewritten around the v0.3 plug-in/plug-out story: what hemoflow is (one library, plug-in/plug-out
geometry · physics · backend · ML), status table (done: 2D/2.5D microfluidic corpus V1/V2/V4 across
G1–G13, 1,139 runs, + validation; next: 3D, arteries, PINN/PINO, 6 new microfluidic families),
install (`pip install -e .` + `dolfinx/dolfinx:v0.9.0` Docker for the FEniCSx backend), a 10-line
quick start on the real API (`list_plugins`, `EulerEulerConfig.v4_wu`, `graded_mesh_arrays`,
`EulerEulerSolver(cfg).solve(...)`, CLI), a closure plug-in example, repo map (one line per
top-level folder), links to the explorer and `docs/index.md`. The existing gallery images
(`docs/animations/*.gif`, `docs/figures/*.png`) are kept unchanged. The quick-start and plug-in
code was executed and passes on the host-safe API.

## 2. `docs/` restructure

| New | From |
|---|---|
| `docs/index.md` | new map (replaces `docs/README.md`, removed) |
| `docs/user-guide/install.md`, `concepts.md`, `plugins.md` | new (install/CLI from `pyproject.toml` + CLI; concepts: star units, case = geometry+model+backend from `docs/design/ARCHITECTURE_v0.3.md`; plug-ins: registry + G1–G13+KG catalogue from `hemoflow/geometries/families.py`) |
| `docs/models/README.md`, `star-units.md`, `single-phase.md`, `two-phase.md`, `post-processing.md`, `blood-rheology.md`, `hierarchy.md` | split from `docs/2-theory.md` (removed) and `docs/3-methods.md` → `models/hierarchy.md`; sections moved verbatim, no equations or numbers invented |
| `docs/validation.md` | `git mv` from `4-validation.md` |
| `docs/data.md` | `git mv` from `5-data.md` + new "current corpus" card (V1/V2/V4, G1–G13, 1,139 runs, explorer link) |
| `docs/roadmap.md` | new: 3D, arteries, PINN/PINO, 6 new microfluidic families (+ release rule) |
| `docs/contributing-plugins.md` | new: geometry / closure / backend / surrogate plug-ins, entry-point group `hemoflow.plugins`, from the architecture contracts + `hemoflow/registry.py` |
| `docs/problem.md`, `comsol-2023.md`, `scaling.md`, `literature.md`, `decisions.md` | `git mv` from `1-`, `6-`, `7-`, `8-`, `9-` files |
| `docs/glossary.md`, `docs/design/ARCHITECTURE_v0.3.md`, `docs/figures/`, `docs/animations/` | unchanged location |

All cross-references between chapters were rewritten to the new paths (scripted remap + manual
fixes); stale internal paths (`docs/02_math.md`, `11-math-model.md`, …) repointed or de-linked.

## 3. Relative link check (scripted)

Script (run from repo root; also saved at scratchpad `check_links.py`):

```python
import re, pathlib
link_re = re.compile(r'!\[[^\]]*\]\(([^)]+)\)|\[[^\]]*\]\(([^)]+)\)')
files = [p for p in pathlib.Path('.').rglob('*.md') if '.git' not in p.parts and p.name != 'WP_DOCS.md']
total = broken = 0
for p in sorted(files):
    for m in link_re.finditer(p.read_text()):
        t = m.group(1) or m.group(2)
        if not t or re.match(r'^[a-z]+:', t) or t.startswith('#'):
            continue
        target = t.split('#')[0]
        total += 1
        if target and not (p.parent / target).exists():
            broken += 1
            print('BROKEN', p, '->', t)
print(f'checked {len(files)} md files, {total} relative links, broken: {broken}')
```

Result: **checked 23 md files, 172 relative links, broken: 0** (README.md + all of `docs/`).

## 4. Name check

The case-insensitive grep for the AI/assistant tool names listed in `WP_DOCS.md`, run over all
tracked non-Python files at HEAD (`git grep -niE "<pattern>" HEAD -- . ':!*.py'`), is **empty** —
markdown, the SVG figure metadata, and `.vscode/settings.json` were cleaned. Remaining matches exist
only inside `*.py` docstrings/comments referencing internal plan files — those files were not
touched because the task forbids editing any `.py` file. The untracked task brief `WP_DOCS.md`
also contains the words and is not committed.

## Files changed

`README.md`, `.vscode/settings.json`, `WP_DOCS_REPORT.md` (this file); `docs/`: removed
`2-theory.md`, `README.md`; renamed `1-problem.md`→`problem.md`, `3-methods.md`→`models/hierarchy.md`,
`4-validation.md`→`validation.md`, `5-data.md`→`data.md`, `6-comsol-2023.md`→`comsol-2023.md`,
`7-scaling.md`→`scaling.md`, `8-literature.md`→`literature.md`, `9-decisions.md`→`decisions.md`;
new `index.md`, `roadmap.md`, `contributing-plugins.md`, `user-guide/{install,concepts,plugins}.md`,
`models/{README,star-units,single-phase,two-phase,post-processing,blood-rheology}.md` (hierarchy.md
= moved 3-methods.md); edited `design/ARCHITECTURE_v0.3.md`, `figures/*.svg` (metadata only),
and the moved files (titles, links, name cleanup).
