"""The documentation lists what the code offers."""

from __future__ import annotations

import inspect
import re
from pathlib import Path

import pytest

import seuratplot as srt

ROOT = Path(__file__).parent.parent
PLOTS = {
    "DimPlot": srt.dim_plot,
    "FeaturePlot": srt.feature_plot,
    "FeatureScatter": srt.feature_scatter,
    "ElbowPlot": srt.elbow_plot,
    "DotPlot": srt.dot_plot,
    "VlnPlot": srt.vln_plot,
    "RidgePlot": srt.ridge_plot,
    "DoHeatmap": srt.do_heatmap,
}


def section(name: str) -> str:
    text = (ROOT / "docs" / "arguments.md").read_text()
    return re.search(rf"## {name}\n(.*?)(?=\n## |\Z)", text, re.S).group(1)


@pytest.mark.parametrize("name", sorted(PLOTS))
def test_argument_table_lists_every_argument(name):
    table = section(name)
    for parameter in inspect.signature(PLOTS[name]).parameters:
        assert f"`{parameter}`" in table, f"{parameter} is missing from the {name} table"


@pytest.mark.parametrize("name", sorted(PLOTS))
def test_argument_table_shows_the_real_default(name):
    table = section(name)
    for parameter, spec in inspect.signature(PLOTS[name]).parameters.items():
        if spec.default is inspect.Parameter.empty or parameter == "adata":
            continue
        row = next(line for line in table.splitlines() if f"| `{parameter}` |" in line)
        shown = repr(spec.default).replace("'", '"')
        assert f"`{shown}`" in row, f"default of {parameter} in the {name} table"


@pytest.mark.parametrize("name", sorted(PLOTS))
def test_every_plot_has_its_seurat_name(name):
    assert getattr(srt, name) is PLOTS[name]
    assert f"`srt.{PLOTS[name].__name__}`" in (ROOT / "README.md").read_text()


def test_public_functions_have_docstrings_and_hints():
    for name in srt.__all__:
        item = getattr(srt, name)
        if not callable(item) or inspect.isclass(item):
            continue
        assert item.__doc__, f"{name} has no docstring"
        hints = [p for p in inspect.signature(item).parameters.values() if p.annotation is inspect.Parameter.empty]
        untyped = [
            p.name
            for p in hints
            if p.name
            not in (
                "adata",
                "ax",
                "fig",
                "features",
                "cells",
                "cols",
                "group_by",
                "idents",
                "group_colors",
                "min_cutoff",
                "max_cutoff",
                "cells_highlight",
                "cols_highlight",
                "order",
            )
        ]
        assert not untyped, f"{name} lacks type hints for {untyped}"


def test_documents_follow_the_writing_rules():
    for path in [ROOT / "README.md", ROOT / "CONTRIBUTING.md", ROOT / "CHANGELOG.md", *sorted((ROOT / "docs").glob("*.md"))]:
        prose = re.sub(r"```.*?```", "", path.read_text(), flags=re.S)
        assert "—" not in prose and "–" not in prose, f"dash in {path.name}"
        assert ";" not in re.sub(r"`[^`]*`", "", prose), f"semicolon in {path.name}"
