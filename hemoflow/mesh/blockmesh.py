"""OpenFOAM ``system/blockMeshDict`` writer for :class:`hemoflow.mesh.base.MeshSpec` (host-safe)."""
from __future__ import annotations

from hemoflow.mesh.base import MeshSpec


def _fmt_float(val: float) -> str:
    """Format a float cleanly for OpenFOAM ASCII dictionaries."""
    if abs(val) < 1e-13:
        return "0"
    return f"{val:.8g}"


def format_block_mesh_dict(mesh: MeshSpec) -> str:
    """Render a MeshSpec into an OpenFOAM v2306 system/blockMeshDict string."""
    lines: list[str] = [
        "FoamFile",
        "{",
        "    version     2.0;",
        "    format      ascii;",
        "    class       dictionary;",
        "    object      blockMeshDict;",
        "}",
        "",
        "scale 1;",
        "",
        "vertices",
        "(",
    ]
    for idx, (x, y, z) in enumerate(mesh.vertices):
        lines.append(f"    ({_fmt_float(x)} {_fmt_float(y)} {_fmt_float(z)})  // {idx}")
    lines.extend([");", "", "blocks", "("])

    for hex_verts, (nx, ny, nz), (gx, gy, gz) in mesh.blocks:
        v_str = " ".join(str(v) for v in hex_verts)
        lines.append(
            f"    hex ({v_str}) ({nx} {ny} {nz}) simpleGrading "
            f"({_fmt_float(gx)} {_fmt_float(gy)} {_fmt_float(gz)})"
        )
    lines.extend([");", "", "edges", "("])
    for u, v, (mx, my, mz) in mesh.arcs:
        lines.append(f"    arc {u} {v} ({_fmt_float(mx)} {_fmt_float(my)} {_fmt_float(mz)})")
    lines.extend([");", "", "boundary", "("])

    for patch in mesh.patches:
        lines.append(f"    {patch.name}")
        lines.append("    {")
        lines.append(f"        type {patch.patch_type};")
        lines.append("        faces")
        lines.append("        (")
        for face in patch.faces:
            f_str = " ".join(str(v) for v in face)
            lines.append(f"            ({f_str})")
        lines.append("        );")
        lines.append("    }")
    lines.extend([");", "", "mergePatchPairs", "(", ");", ""])
    return "\n".join(lines)
