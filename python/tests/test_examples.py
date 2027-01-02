"""The code of the example notebooks (`python/examples/`) runs, here with few searches, and the
ways of searching that a notebook compares give equal reports."""

from __future__ import annotations

import json
import os
from pathlib import Path

NOTEBOOK = Path(__file__).resolve().parents[1] / "examples" / "repeated_searches.ipynb"


def test_repeated_searches(losat, capsys):
    small = {
        "SEARCHES": 12,
        "STEPS": 12,
        "FAMILIES": 30,
        "BLASTP": None,
        "LOSAT": os.environ["LOSAT_BIN"],
    }
    names: dict[str, object] = {}
    for cell in json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]:
        if cell["cell_type"] != "code":
            continue
        tags = cell["metadata"].get("tags", [])
        code = compile("".join(cell["source"]), f"{NOTEBOOK.name}:{cell['id']}", "exec")
        # The tests install no matplotlib.
        if "chart" not in tags:
            exec(code, names)
        if "parameters" in tags:
            assert small.keys() <= names.keys()
            names.update(small)
    printed = capsys.readouterr().out
    assert printed.count("All reports are equal: True") == 2
    for results in (names["independent"], names["stepwise"]):
        for report, _ in results.values():
            assert report.count(b"\n") >= 12
