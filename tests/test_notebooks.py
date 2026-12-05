"""Integrity checks for the executed Jupyter notebooks and MyST table of contents."""

from __future__ import annotations

import ast
import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")


def _myst_toc_files():
    text = (ROOT / "myst.yml").read_text(encoding="utf-8")
    return re.findall(r"^\s*-\s*file:\s*(\S+)\s*$", text, flags=re.MULTILINE)


def _all_notebooks():
    return sorted(
        p.relative_to(ROOT).as_posix()
        for folder in ("notebooks", "solutions")
        for p in (ROOT / folder).rglob("*.ipynb")
    )


def test_myst_toc_covers_all_notebooks():
    toc_files = _myst_toc_files()
    assert toc_files, "no file entries found in myst.yml"
    for rel in toc_files:
        assert (ROOT / rel).exists(), f"myst.yml entry missing on disk: {rel}"
    toc_nbs = sorted(f for f in toc_files if f.endswith(".ipynb"))
    disk_nbs = _all_notebooks()
    assert toc_nbs == disk_nbs, (
        f"myst.yml notebooks differ from disk: "
        f"only in myst={set(toc_nbs) - set(disk_nbs)}, "
        f"only on disk={set(disk_nbs) - set(toc_nbs)}"
    )


def test_notebooks_executed_cleanly_with_valid_links():
    for rel in _all_notebooks():
        path = ROOT / rel
        nb = json.loads(path.read_text(encoding="utf-8"))
        prev_count = 0
        for idx, cell in enumerate(nb.get("cells", [])):
            src = "".join(cell.get("source", []))
            ctype = cell.get("cell_type")
            if ctype == "code":
                stripped = "\n".join(
                    line for line in src.splitlines()
                    if not line.lstrip().startswith(("%", "!"))
                )
                if stripped.strip():
                    ast.parse(stripped, filename=f"{rel}#cell{idx}")
                    count = cell.get("execution_count")
                    assert isinstance(count, int) and count > prev_count, (
                        f"{rel} cell {idx}: expected sequential execution_count > {prev_count}, got {count!r}"
                    )
                    prev_count = count
                for out in cell.get("outputs", []):
                    assert out.get("output_type") != "error", (
                        f"{rel} cell {idx} has error output: {out.get('ename')}: {out.get('evalue')}"
                    )
                    if out.get("output_type") == "stream":
                        assert out.get("name") != "stderr", (
                            f"{rel} cell {idx} has stderr output: {''.join(out.get('text', []))[:200]}"
                        )
            elif ctype == "markdown":
                for target in LINK_RE.findall(src):
                    target = target.strip().split()[0].strip("<>")
                    if not target or target.startswith(("#", "http://", "https://", "mailto:")):
                        continue
                    rel_target = target.split("#", 1)[0]
                    if rel_target:
                        resolved = (path.parent / rel_target).resolve()
                        assert resolved.exists(), (
                            f"{rel} cell {idx} has broken relative link: {target}"
                        )
