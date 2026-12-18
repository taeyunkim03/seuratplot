"""Turn the output of ``run_parity.py`` into the Markdown parity report.

Usage::

    python parity_report.py <log file> <report.md>

The log holds one section per R setup and suite. A section starts with a line
``== <setup> <suite>`` and continues with the rows ``run_parity.py`` prints.
"""

from __future__ import annotations

import re
import sys
from datetime import date
from pathlib import Path

import matplotlib
from matplotlib import ft2font

SETUPS = {
    "s551_gg40": "Seurat 5.5.1, ggplot2 4.0.5, R 4.5.3",
    "s551_gg35": "Seurat 5.5.1, ggplot2 3.5.2, R 4.5.3",
    "s510_gg35": "Seurat 5.1.0, ggplot2 3.5.2, R 4.4.3",
    "s440_gg35": "Seurat 4.4.0, ggplot2 3.5.2, R 4.3.3",
    "s601_gg40": "Seurat 6.0.1, ggplot2 4.0.5, R 4.5.3",
}
SUITES = {
    "easy": "Scatter plots",
    "easy_extra": "Scatter plots, more options",
    "medium": "Summary plots",
    "hard": "Heatmap, layouts, blend, stacked and raster violins",
}
LIMIT_POS, LIMIT_IMAGE = 0.15, 1.5

ROW = re.compile(
    r"^(?P<name>\S+)\s+panel\s+(?P<panel>\S+) png\s+(?P<png>\S+) pdf\s+(?P<pdf_panel>\S+)/\s*(?P<pdf_text>\S+)\s+"
    r"text (?P<text_n>\d+)/(?P<text_m>\d+) pos\s+(?P<text_pos>\S+) w\s+(?P<text_w>\S+)\s+"
    r"pts (?P<pts_n>\d+)/(?P<pts_m>\d+) pos\s+(?P<pts_pos>\S+) r\s+(?P<pts_r>\S+) lw\s+(?P<pts_lw>\S+) "
    r"col (?P<col>\d+)\s+img\s+(?P<img>\S+)\s+(?P<changed>\S+)%"
    r"(?:\s+poly (?P<poly_n>\d+)/(?P<poly_m>\d+)\s+(?P<poly>\S+))?"
    r"(?:\s+box (?P<box_n>\d+)/(?P<box_m>\d+)\s+(?P<box>\S+))?"
)


def number(text: str | None) -> float:
    try:
        return float(text)
    except (TypeError, ValueError):
        return float("nan")


def parse(log: str) -> tuple[list[dict], list[str]]:
    """Read every comparison row. Lines that report a problem are returned separately."""
    rows, problems, section = [], [], None
    for line in log.splitlines():
        if line.startswith("== "):
            parts = line[3:].replace(":", " ").split()
            section = (parts[0], parts[1])
            continue
        match = ROW.match(line)
        if match and section:
            row = {k: (v if k == "name" else number(v)) for k, v in match.groupdict().items()}
            row["setup"], row["suite"] = section
            rows.append(row)
        elif section and re.search(r"FAILED|unmatched|Traceback|Error", line):
            problems.append(f"{section[0]} {section[1]} {line.strip()}")
    return rows, problems


def clean(row: dict) -> bool:
    """A plot is clean when every position agrees, no colour differs and the images agree."""
    # The panel read from the SVG is left out. In a figure with several panels the two sides
    # do not always pick the same rectangle, so the panel is judged against R's layout table.
    positions = [row["png"], row["text_pos"], row["text_w"], row["pts_pos"], row["poly"], row["box"]]
    positions += [row["pdf_panel"], row["pdf_text"]]
    counts = [("text_n", "text_m"), ("pts_n", "pts_m"), ("poly_n", "poly_m"), ("box_n", "box_m")]
    return (
        all(not (v == v) or v < LIMIT_POS for v in positions)
        and all(not (row[a] == row[a]) or row[a] == row[b] for a, b in counts)
        and row["col"] == 0
        and row["img"] < LIMIT_IMAGE
    )


def worst(rows: list[dict], *keys: str, digits: int = 2) -> str:
    values = [r[k] for r in rows for k in keys if r[k] == r[k]]
    return f"{max(values):.{digits}f}" if values else "n/a"


def mean(rows: list[dict], key: str) -> str:
    values = [r[key] for r in rows if r[key] == r[key]]
    return f"{sum(values) / len(values):.2f}" if values else "n/a"


def cell(value: float, digits: int = 2) -> str:
    return f"{value:.{digits}f}" if value == value else ""


def repelled(row: dict) -> bool:
    """Plots whose labels were placed by the ggrepel simulation."""
    return "_repel" in row["name"]


def build(rows: list[dict], problems: list[str]) -> str:
    moved = [r for r in rows if repelled(r)]
    rows = [r for r in rows if not repelled(r)]
    n_clean = sum(clean(r) for r in rows)
    out = [
        "# Parity report",
        "",
        f"Date {date.today().isoformat()}. SeuratPlot was run with matplotlib {matplotlib.__version__} "
        f"and FreeType {ft2font.__freetype_version__}. The R references were rendered with FreeType 2.15.0.",
        "",
        "## How each plot is checked",
        "",
        "Every plot is drawn in R with real Seurat and again with SeuratPlot from the same data, the pbmc3k dataset. "
        "The two are then compared at four levels.",
        "",
        "1. Text, points and outlines against R's vector output from svglite. Positions are in points. "
        "One pixel at 100 dpi is 0.72 points.",
        "2. The plotting area against R's layout on the raster device and on `pdf()`, and the text of the PDF.",
        "3. The colour of every point against R.",
        "4. The rendered PNG against R's PNG from ragg, pixel by pixel, as a mean difference on a scale of 0 to 255.",
        "",
        f"A plot counts as clean when positions agree within {LIMIT_POS} points, no colour differs "
        f"and the mean image difference is under {LIMIT_IMAGE}.",
        "",
        "## Result",
        "",
        f"{len(rows)} comparisons over {len({r['setup'] for r in rows})} R setups. {n_clean} are clean.",
        "",
    ]
    if problems:
        out += ["Problems reported by the run.", "", *[f"- `{p}`" for p in problems], ""]
    out += [
        "The numbers in this table are the worst case of each group, except for the image mean.",
        "",
        "| Plots | R setup | Count | Clean | Text | Points | Outlines | Panel PNG | Panel PDF | PDF text "
        "| Colours | Image mean | Image worst |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for setup, setup_label in SETUPS.items():
        for suite, suite_label in SUITES.items():
            group = [r for r in rows if r["setup"] == setup and r["suite"] == suite]
            if not group:
                continue
            out.append(
                f"| {suite_label} | {setup_label} | {len(group)} | {sum(clean(r) for r in group)} "
                f"| {worst(group, 'text_pos', 'text_w')} | {worst(group, 'pts_pos')} | {worst(group, 'poly', 'box')} "
                f"| {worst(group, 'png')} | {worst(group, 'pdf_panel')} | {worst(group, 'pdf_text')} "
                f"| {int(sum(r['col'] for r in group))} | {mean(group, 'img')} | {worst(group, 'img')} |"
            )
    out += [
        "",
        "Text, Points and Outlines are position errors in points against the SVG. Outlines covers violin and ridge "
        "curves and legend key boxes. Colours counts points whose colour differs. Seurat 4.4.0 has one plot less "
        "because its `FeatureScatter` has no `split.by`. The second scatter group was only rendered for one setup.",
        "",
        "The plotting area is judged against R's layout table for the PNG and the PDF device. The rectangle read "
        "from the SVG is not used for the verdict, because in a figure with several panels the two sides do not "
        "always pick the same one. Letter shapes in the PNG follow the FreeType version, so the image numbers "
        "would be a little lower with the same FreeType on both sides.",
        "",
    ]
    if moved:
        offsets = sorted(r["text_pos"] for r in moved)
        out += [
            "## Labels placed with repel",
            "",
            f"{len(moved)} more comparisons have labels placed by ggrepel's simulation. That simulation magnifies "
            "differences of a thousandth of a point in the width of a text, so these labels land near R's "
            "positions and not always on them. They are listed apart and not counted above. In R the stream of "
            "random numbers was set with `set.seed` right before each plot.",
            "",
            f"The largest distance between a label and its place in R has a median of {offsets[len(offsets) // 2]:.2f} points "
            f"over these plots. {sum(o < 0.35 for o in offsets)} of {len(offsets)} stay under 0.35 points and the worst is "
            f"{offsets[-1]:.2f} points.",
            "",
            "| Plot | R setup | Texts | Largest label offset | PDF text | Points | Colours | Image |",
            "| --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
        for setup, setup_label in SETUPS.items():
            for r in moved:
                if r["setup"] == setup:
                    out.append(
                        f"| `{r['name']}` | {setup_label} | {int(r['text_n'])}/{int(r['text_m'])} | {cell(r['text_pos'])} "
                        f"| {cell(r['pdf_text'])} | {cell(r['pts_pos'])} | {int(r['col'])} | {cell(r['img'])} |"
                    )
        out.append("")
    out += [
        "## Every plot",
        "",
        "Columns are the same measures for a single plot. Empty cells mean the plot has no such element or no PDF reference.",
        "",
    ]
    for setup, setup_label in SETUPS.items():
        group = [r for r in rows if r["setup"] == setup]
        if not group:
            continue
        out += [
            f"### {setup_label}",
            "",
            "| Plot | Texts | Text | Points | Point pos | Outlines | Panel PNG | Panel PDF | PDF text | Colours | Image | Clean |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
        for r in group:
            outline = max([v for v in (r["poly"], r["box"]) if v == v], default=float("nan"))
            out.append(
                f"| `{r['name']}` | {int(r['text_n'])}/{int(r['text_m'])} | {cell(max(r['text_pos'], r['text_w']))} "
                f"| {int(r['pts_n'])}/{int(r['pts_m'])} | {cell(r['pts_pos'])} | {cell(outline)} | {cell(r['png'])} "
                f"| {cell(r['pdf_panel'])} | {cell(r['pdf_text'])} | {int(r['col'])} | {cell(r['img'])} "
                f"| {'yes' if clean(r) else 'no'} |"
            )
        out.append("")
    return "\n".join(out)


def main() -> None:
    log, target = Path(sys.argv[1]).read_text(), Path(sys.argv[2])
    rows, problems = parse(log)
    target.write_text(build(rows, problems))
    plain = [r for r in rows if not repelled(r)]
    print(
        f"{len(plain)} comparisons, {sum(clean(r) for r in plain)} clean, {len(rows) - len(plain)} with repel, {len(problems)} problem lines"
    )


if __name__ == "__main__":
    main()
