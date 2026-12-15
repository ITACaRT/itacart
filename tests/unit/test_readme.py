"""The README's Quick Start runs as it is written.

The block is the first thing a reader copies, and it once held a polygon
written ``Polygon([...])``, which does not run. It is read out of the file
and executed here, so that it keeps running.
"""

from __future__ import annotations

import pathlib
import re
from typing import Any

import itacart

README = pathlib.Path(__file__).resolve().parents[2] / "README.md"


def _quick_start() -> str:
    """The first Python block after the Quick Start heading."""
    text = README.read_text(encoding="utf-8")
    _, _, section = text.partition("## Quick start")
    match = re.search(r"```python\n(.*?)```", section, re.DOTALL)
    assert match is not None, "the Quick Start lost its Python block"
    return match.group(1)


def test_the_quick_start_runs_as_written() -> None:
    namespace: dict[str, Any] = {}
    exec(compile(_quick_start(), str(README), "exec"), namespace)
    assert itacart.is_valid_cell(namespace["cell"])
    assert len(namespace["children"]) == 25
    assert namespace["area_m2"] > 25.0
    assert namespace["tokens"] == namespace["same"] > 0
