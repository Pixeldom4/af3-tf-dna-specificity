#!/usr/bin/env python3
"""
Shared machinery for building the notebooks.

There is no jupyter in this environment, so this is a small stand-in for
`jupyter nbconvert --execute`: it assembles cells, runs the code cells in one
namespace in order, and stores stdout, DataFrames (HTML and text) and figures
(base64 PNG) as outputs in the .ipynb. The notebook then opens fully rendered
with no kernel, which is what makes it usable as the source for a writeup.

A cell that raises aborts the build, so a notebook that looks complete and is
not cannot be committed.
"""
import base64
import contextlib
import io
import json
import pathlib
import sys
import traceback


class Notebook:
    def __init__(self):
        self.cells = []

    def md(self, text):
        self.cells.append({"cell_type": "markdown", "metadata": {},
                           "source": _lines(text.strip("\n"))})

    def code(self, text):
        self.cells.append({"cell_type": "code", "execution_count": None,
                           "metadata": {}, "outputs": [],
                           "source": _lines(text.strip("\n"))})

    def write(self, path):
        nb = {"cells": self.cells,
              "metadata": {"kernelspec": {"display_name": "Python 3",
                                          "language": "python",
                                          "name": "python3"},
                           "language_info": {"name": "python",
                                             "version": "3.13"}},
              "nbformat": 4, "nbformat_minor": 5}
        p = pathlib.Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(nb, indent=1) + "\n")
        return p


def _lines(text):
    """Split for nbformat, keeping each newline. splitlines drops no content,
    so nothing may be trimmed: doing so silently loses the last row of every
    table."""
    return text.splitlines(keepends=True) or [text]


def execute(nb_path):
    import pandas as pd

    nb = json.loads(pathlib.Path(nb_path).read_text())
    captured = []

    class _Img:
        def __init__(self, filename=None, **kw):
            self.path = pathlib.Path(filename)

    def _display(*objs, **kw):
        for o in objs:
            if isinstance(o, _Img):
                if not o.path.exists():
                    raise FileNotFoundError(o.path)
                captured.append({
                    "output_type": "display_data",
                    "data": {"image/png":
                             base64.b64encode(o.path.read_bytes()).decode()},
                    "metadata": {}})
            elif isinstance(o, (pd.DataFrame, pd.Series)):
                df = o.to_frame() if isinstance(o, pd.Series) else o
                captured.append({
                    "output_type": "display_data",
                    "data": {"text/html": _lines(df.to_html(border=0,
                                                            justify="left")),
                             "text/plain": _lines(df.to_string())},
                    "metadata": {}})
            else:
                captured.append({"output_type": "display_data",
                                 "data": {"text/plain": _lines(str(o))},
                                 "metadata": {}})

    ns = {"__name__": "__main__", "Image": _Img, "display": _display}
    n = 0
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        n += 1
        captured.clear()
        src = "".join(cell["source"]).replace(
            "from IPython.display import Image, display", "")
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                exec(compile(src, f"cell{n}", "exec"), ns)
        except Exception as exc:                        # noqa: BLE001
            print(f"\ncell {n} FAILED:\n{traceback.format_exc()}",
                  file=sys.stderr)
            raise SystemExit(1) from exc
        outs = []
        if buf.getvalue():
            outs.append({"output_type": "stream", "name": "stdout",
                         "text": _lines(buf.getvalue())})
        outs.extend(list(captured))
        cell["outputs"] = outs
        cell["execution_count"] = n
    pathlib.Path(nb_path).write_text(json.dumps(nb, indent=1) + "\n")
    figs = sum(1 for c in nb["cells"] for o in c.get("outputs", [])
               if "image/png" in o.get("data", {}))
    size = pathlib.Path(nb_path).stat().st_size
    print(f"executed {n} cells, embedded {figs} figures, {size/1e6:.1f} MB")
