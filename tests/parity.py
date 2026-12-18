"""Compare a SeuratPlot figure with the R reference of the same plot.

Three levels are checked. Geometry compares where R put every text, point and
the panel (read from R's SVG output) with where SeuratPlot puts them. Colours
compare the point colours. The visual check renders both at the same size and
writes a side by side image with a difference panel.
"""

from __future__ import annotations

import html
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from matplotlib import colors as mcolors
from matplotlib.collections import PathCollection
from matplotlib.patches import FancyBboxPatch
from matplotlib.text import Text
from PIL import Image, ImageChops, ImageDraw

from seuratplot import _fonts
from seuratplot._ggplot import PlotNode

_TEXT_RE = re.compile(r"<text ([^>]*)>([^<]*)</text>")
_CIRCLE_RE = re.compile(r"<circle cx='([-\d.]+)' cy='([-\d.]+)' r='([-\d.]+)' style='([^']*)'")
_POLYGON_RE = re.compile(r"<polygon points='([^']*)' style='([^']*)'")
_BOX_RE = re.compile(r"<rect x='([-\d.]+)' y='([-\d.]+)' width='([-\d.]+)' height='([-\d.]+)' style='([^']*)'")
_RECT_RE = re.compile(r"<clipPath id='[^']*'>\s*<rect x='([-\d.]+)' y='([-\d.]+)' width='([-\d.]+)' height='([-\d.]+)'")


@dataclass
class SvgText:
    label: str
    x: float  # left end of the baseline
    y: float
    size: float
    bold: bool
    rotation: float
    width: float


def parse_svg(path: str | Path) -> dict:
    """Read texts, circles and the panel rectangle from an svglite file."""
    src = Path(path).read_text()
    texts = []
    for attrs, label in _TEXT_RE.findall(src):
        label = html.unescape(label)
        size = float(re.search(r"font-size: ([\d.]+)px", attrs).group(1))
        width = float(re.search(r"textLength='([\d.]+)px'", attrs).group(1))
        anchor = re.search(r"text-anchor='(\w+)'", attrs)
        shift = {"start": 0.0, "middle": 0.5, "end": 1.0}[anchor.group(1) if anchor else "start"]
        tr = re.search(r"translate\(([-\d.]+),([-\d.]+)\) rotate\(([-\d.]+)\)", attrs)
        if tr:
            x, y, rot = float(tr.group(1)), float(tr.group(2)), -float(tr.group(3))
            theta = np.deg2rad(rot)
            x, y = x - shift * width * np.cos(theta), y + shift * width * np.sin(theta)
        else:
            x = float(re.search(r"\bx='([-\d.]+)'", attrs).group(1)) - shift * width
            y = float(re.search(r"\by='([-\d.]+)'", attrs).group(1))
            rot = 0.0
        texts.append(SvgText(label, x, y, size, "font-weight: bold" in attrs, rot, width))
    circles = []
    for cx, cy, r, style in _CIRCLE_RE.findall(src):
        sw = re.search(r"stroke-width: ([\d.]+)", style)
        fill = re.search(r"fill: (#[0-9A-Fa-f]{6})", style)
        if fill is None:
            continue  # ggplot2 emits invisible keys for groups without a colour
        circles.append((float(cx), float(cy), float(r), float(sw.group(1)) if sw else 0.0, fill.group(1).upper()))
    polygons = []
    for points, style in _POLYGON_RE.findall(src):
        fill = re.search(r"fill: (#[0-9A-Fa-f]{6})", style)
        if fill is None:
            continue
        verts = np.array([[float(v) for v in pair.split(",")] for pair in points.split()])
        sw = re.search(r"stroke-width: ([\d.]+)", style)
        polygons.append((verts, fill.group(1).upper(), float(sw.group(1)) if sw else 0.0))
    boxes = []
    for x, y, w, h, style in _BOX_RE.findall(src):
        fill = re.search(r"fill: (#[0-9A-Fa-f]{6})", style)
        if fill is not None and "stroke: none" not in style and "stroke: #FFFFFF" not in style:
            boxes.append((float(x), float(y), float(w), float(h), fill.group(1).upper()))
    rects = [tuple(float(v) for v in m) for m in _RECT_RE.findall(src)]
    size = re.search(r"viewBox='0 0 ([\d.]+) ([\d.]+)'", src)
    page = (float(size.group(1)), float(size.group(2)))
    inner = [r for r in rects if not (abs(r[2] - page[0]) < 0.01 and abs(r[3] - page[1]) < 0.01)]

    # Patchwork adds clips around the page, every plot and the panel area. The panels are the
    # clips that hold no other clip. Facets also give one clip per strip, which is shorter.
    def holds(a, b):
        return (
            a != b
            and a[0] <= b[0] + 0.01
            and a[1] <= b[1] + 0.01
            and a[0] + a[2] >= b[0] + b[2] - 0.01
            and a[1] + a[3] >= b[1] + b[3] - 0.01
        )

    unique = list(set(inner))
    leaves = [r for r in unique if not any(holds(r, other) for other in unique)]
    panel = None
    if leaves:
        tall = max(r[3] for r in leaves)
        group = [r for r in leaves if abs(r[3] - tall) < 0.01]
        # Strips beside the panels are as tall as the panels. They form a last column that
        # touches the panels and has another width.
        lefts = sorted({round(r[0], 2) for r in group})
        if len(lefts) >= 2:
            last = [r for r in group if abs(r[0] - lefts[-1]) < 0.01]
            prev = [r for r in group if abs(r[0] - lefts[-2]) < 0.01]
            touching = abs(prev[0][0] + prev[0][2] - last[0][0]) < 0.02
            if touching and len(last) == len(prev) and abs(last[0][2] - prev[0][2]) > 0.5:
                group = [r for r in group if r not in last]
        left, top = min(r[0] for r in group), min(r[1] for r in group)
        panel = (left, top, max(r[0] + r[2] for r in group) - left, max(r[1] + r[3] for r in group) - top)
    return {"texts": texts, "circles": circles, "panel": panel, "page": page, "polygons": polygons, "boxes": boxes}


_PDF_TEXT_RE = re.compile(r"/F(\d+) 1 Tf ([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+) Tm (\(.*\) Tj|\[.*\] TJ)")
_PDF_STRING_RE = re.compile(r"\(((?:\\.|[^\\()])*)\)")


def parse_pdf(path: str | Path) -> dict:
    """Read text positions from an uncompressed PDF written by R's pdf() device."""
    src = Path(path).read_bytes().decode("latin-1")
    box = re.search(r"/MediaBox \[0 0 ([\d.]+) ([\d.]+)\]", src)
    page_h = float(box.group(2))
    bold_fonts = {m.group(1) for m in re.finditer(r"/Name /F(\d+) /BaseFont /Helvetica-Bold", src)}
    texts = []
    for font, a, b, _c, _d, x, y, shown in _PDF_TEXT_RE.findall(src):
        a, b = float(a), float(b)
        label = "".join(_PDF_STRING_RE.findall(shown))
        label = re.sub(r"\\(.)", r"\1", label)
        texts.append(
            SvgText(
                label,
                float(x),
                page_h - float(y),
                float(np.hypot(a, b)),
                font in bold_fonts,
                float(np.degrees(np.arctan2(b, a))),
                0.0,
            )
        )
    return {"texts": texts, "circles": [], "panel": None, "page": (float(box.group(1)), page_h)}


def figure_elements(fig, metrics: str = "true") -> dict:
    """Collect the same elements from a SeuratPlot figure, in page points from the top left.

    ``metrics`` picks how text is measured. R's SVG device uses the font's true
    metrics and R's pdf() device uses Adobe's Helvetica metrics ("afm").
    """
    from seuratplot._rtext import force_metrics

    force_metrics(metrics)
    try:
        fig.canvas.draw()
    finally:
        force_metrics(None)
    height = fig.get_figheight() * 72.0
    scale = 72.0 / fig.dpi
    texts, markers, points, polygons, boxes = [], [], [], [], []
    panel = None
    for ax in fig.axes:
        locator = ax.get_axes_locator()
        primary = isinstance(locator, PlotNode)
        node = locator if primary else getattr(locator, "node", None)
        if not isinstance(node, PlotNode):
            continue
        box = ax.get_window_extent()
        here = (box.x0 * scale, height - box.y1 * scale, box.width * scale, box.height * scale)
        if panel is None:
            panel = here
        else:
            left, top = min(panel[0], here[0]), min(panel[1], here[1])
            panel = (
                left,
                top,
                max(panel[0] + panel[2], here[0] + here[2]) - left,
                max(panel[1] + panel[3], here[1] + here[3]) - top,
            )
        painted = list(node.painter.artists) + [a for lp in node.layer_painters + node.axis_painters for a in lp.artists]
        for artist in painted if primary else []:
            if isinstance(artist, Text):
                x, y = artist.get_transform().transform(artist.get_position())
                prop = artist.get_fontproperties()
                bold = bool(getattr(artist, "_pt_bold", False))
                size = _fonts.device_size(prop.get_size_in_points()) if metrics == "afm" else prop.get_size_in_points()
                size = float(np.floor(size + 0.5)) if metrics == "afm" else size
                texts.append(
                    SvgText(
                        artist.get_text(),
                        x * scale,
                        height - y * scale,
                        size,
                        bold,
                        artist.get_rotation(),
                        _fonts.text_width(artist.get_text(), prop.get_size_in_points(), bold),
                    )
                )
            elif isinstance(artist, FancyBboxPatch):
                # Rounded label boxes, which R writes as polygons.
                shape = artist.get_transform().transform_path(artist.get_path())
                xy = np.vstack(shape.to_polygons(closed_only=False))
                verts = np.column_stack([xy[:, 0] * scale, height - xy[:, 1] * scale])
                polygons.append((verts, mcolors.to_hex(artist.get_facecolor()).upper(), artist.get_linewidth()))
            elif hasattr(artist, "seuratplot_box"):
                bx, by, bw, bh = artist.seuratplot_box
                boxes.append((bx, by, bw, bh, mcolors.to_hex(artist.get_facecolor()).upper()))
            elif hasattr(artist, "seuratplot_marker"):
                mx, my, radius, stroke = artist.seuratplot_marker
                x, y = node.painter.transform.transform([(mx, my)])[0]
                markers.append((x * scale, height - y * scale, radius, stroke, mcolors.to_hex(artist.get_facecolor()).upper()))
        for patch in sorted(ax.patches, key=lambda a: a.get_zorder()):
            if getattr(patch, "seuratplot_polygon", False):
                xy = ax.transData.transform(patch.get_xy())
                verts = np.column_stack([xy[:, 0] * scale, height - xy[:, 1] * scale])
                polygons.append((verts, mcolors.to_hex(patch.get_facecolor()).upper(), patch.get_linewidth()))
        for coll in ax.collections:
            if isinstance(coll, PathCollection):
                xy = ax.transData.transform(coll.get_offsets())
                radius = np.sqrt(coll.get_sizes()) / 2
                radius = np.broadcast_to(radius, (len(xy),))
                cols = [mcolors.to_hex(c).upper() for c in coll.get_facecolors()]
                cols = cols * len(xy) if len(cols) == 1 else cols
                lw = float(np.atleast_1d(coll.get_linewidths())[0])
                for (px, py), r, c in zip(xy, radius, cols, strict=False):
                    points.append((px * scale, height - py * scale, float(r), lw, c))
    return {"texts": texts, "circles": points + markers, "panel": panel, "polygons": polygons, "boxes": boxes}


def raster_panel(info: dict, key: str | None = None) -> tuple[float, float, float, float] | None:
    """Panel rectangle of R's output in points, from the gtable measured on that device.

    By default this is the raster device. Pass ``key="gtable_pdf"`` for R's pdf() device.
    """
    g = info.get(key) if key else (info.get("gtable_full") or info.get("gtable"))
    if not g:
        return None
    cells = [c for c in g["layout"] if c["name"] == "panel" or c["name"].startswith("panel-")]
    if not cells:
        return None
    cell = {
        "l": min(c["l"] for c in cells),
        "r": max(c["r"] for c in cells),
        "t": min(c["t"] for c in cells),
        "b": max(c["b"] for c in cells),
    }
    widths = [0.0 if w is None else w * 72 for w in g["widths_in"]]
    heights = [0.0 if h is None else h * 72 for h in g["heights_in"]]
    page_w, page_h = info["width"] * 72, info["height"] * 72
    x0, y0 = sum(widths[: cell["l"] - 1]), sum(heights[: cell["t"] - 1])
    x1, y1 = page_w - sum(widths[cell["r"] :]), page_h - sum(heights[cell["b"] :])
    return x0, y0, x1 - x0, y1 - y0


def figure_panel(fig) -> tuple[float, float, float, float]:
    """Panel rectangle of the figure as currently drawn, in points from the top left."""
    fig.canvas.draw()
    scale = 72.0 / fig.dpi
    height = fig.get_figheight() * 72.0
    boxes = [
        ax.get_window_extent()
        for ax in fig.axes
        if isinstance(ax.get_axes_locator(), PlotNode) or hasattr(ax.get_axes_locator(), "node")
    ]
    x0, x1 = min(b.x0 for b in boxes), max(b.x1 for b in boxes)
    y0, y1 = min(b.y0 for b in boxes), max(b.y1 for b in boxes)
    return x0 * scale, height - y1 * scale, (x1 - x0) * scale, (y1 - y0) * scale


@dataclass
class Report:
    name: str
    raster_panel_err: float = float("nan")
    pdf_panel_err: float = float("nan")
    pdf_text_err: float = float("nan")
    panel_err: float = float("nan")
    text_count: tuple[int, int] = (0, 0)
    text_pos_err: float = float("nan")
    text_width_err: float = float("nan")
    text_mismatch: list = field(default_factory=list)
    circle_count: tuple[int, int] = (0, 0)
    circle_pos_err: float = float("nan")
    circle_r_err: float = float("nan")
    circle_stroke_err: float = float("nan")
    color_mismatch: int = 0
    image_mean_diff: float = float("nan")
    image_changed: float = float("nan")
    polygon_count: tuple[int, int] = (0, 0)
    polygon_err: float = float("nan")
    box_count: tuple[int, int] = (0, 0)
    box_err: float = float("nan")

    def row(self) -> str:
        return (
            f"{self.name:34s} panel {self.panel_err:5.2f} png {self.raster_panel_err:5.2f} "
            f"pdf {self.pdf_panel_err:5.2f}/{self.pdf_text_err:5.2f}  text {self.text_count[0]}/{self.text_count[1]} "
            f"pos {self.text_pos_err:6.3f} w {self.text_width_err:6.3f}  pts {self.circle_count[0]}/{self.circle_count[1]} "
            f"pos {self.circle_pos_err:5.2f} r {self.circle_r_err:6.3f} lw {self.circle_stroke_err:6.3f} "
            f"col {self.color_mismatch}  img {self.image_mean_diff:5.2f} {self.image_changed * 100:5.2f}%"
            + (f"  poly {self.polygon_count[0]}/{self.polygon_count[1]} {self.polygon_err:5.2f}" if self.polygon_count[1] else "")
            + (f"  box {self.box_count[0]}/{self.box_count[1]} {self.box_err:5.2f}" if self.box_count[1] else "")
        )


def compare_geometry(name: str, ref: dict, mine: dict) -> Report:
    """Compare element positions. Errors are maximum absolute differences in points."""
    rep = Report(name)
    if ref["panel"] and mine["panel"]:
        a, b = np.array(ref["panel"]), np.array(mine["panel"])
        a_edges = np.array([a[0], a[1], a[0] + a[2], a[1] + a[3]])
        b_edges = np.array([b[0], b[1], b[0] + b[2], b[1] + b[3]])
        rep.panel_err = float(np.abs(a_edges - b_edges).max())
    rt, mt = ref["texts"], mine["texts"]
    rep.text_count = (len(mt), len(rt))
    pos, wid = [], []
    pool = list(mt)
    for t in rt:
        cands = [
            m
            for m in pool
            if m.label == t.label and abs((m.rotation - t.rotation + 180) % 360 - 180) < 1 and abs(m.size - t.size) < 0.05
        ]
        if not cands:
            rep.text_mismatch.append(t.label)
            continue
        best = min(cands, key=lambda m: abs(m.x - t.x) + abs(m.y - t.y))
        pool.remove(best)
        pos.append(max(abs(best.x - t.x), abs(best.y - t.y)))
        wid.append(abs(best.width - t.width))
    rep.text_mismatch += ["+" + m.label for m in pool]
    if pos:
        rep.text_pos_err, rep.text_width_err = float(max(pos)), float(max(wid))
    rc, mc = ref["circles"], mine["circles"]
    rep.circle_count = (len(mc), len(rc))
    if len(rc) == len(mc) and rc:
        ra = np.array([c[:4] for c in rc])
        ma = np.array([c[:4] for c in mc])
        rep.circle_pos_err = float(np.abs(ra[:, :2] - ma[:, :2]).max())
        rep.circle_r_err = float(np.abs(ra[:, 2] - ma[:, 2]).max())
        rep.circle_stroke_err = float(np.abs(ra[:, 3] - ma[:, 3]).max())
        rep.color_mismatch = int(sum(a[4] != b[4] for a, b in zip(rc, mc, strict=False)))
        if rep.circle_pos_err > 1.0:
            # Several panels are not always drawn in the same order. Pair every circle with the
            # nearest one of the same colour and size instead.
            from scipy.spatial import cKDTree

            def key(c):
                return (c[4], round(c[2], 2))

            worst, unmatched = 0.0, 0
            groups: dict = {}
            for c in mc:
                groups.setdefault(key(c), []).append(c[:2])
            wanted: dict = {}
            for c in rc:
                wanted.setdefault(key(c), []).append(c[:2])
            for k, pts in wanted.items():
                have = groups.get(k, [])
                if len(have) != len(pts):
                    unmatched += abs(len(have) - len(pts))
                    continue
                dist, idx = cKDTree(np.array(have)).query(np.array(pts))
                worst = max(worst, float(dist.max()))
                unmatched += len(pts) - len(set(idx.tolist())) if dist.max() > 0.5 else 0
            unmatched += sum(len(v) for k, v in groups.items() if k not in wanted)
            if unmatched == 0:
                rep.circle_pos_err, rep.circle_r_err, rep.color_mismatch = worst, 0.0, 0
    rp, mp = ref.get("polygons", []), mine.get("polygons", [])
    rep.polygon_count = (len(mp), len(rp))
    if rp and len(rp) == len(mp):
        worst, wrong = 0.0, 0
        for (rv, rfill, _), (mv, mfill, _) in zip(rp, mp, strict=True):
            worst = max(worst, _outline_distance(mv, rv), _outline_distance(rv, mv))
            wrong += rfill != mfill
        rep.polygon_err = worst
        rep.color_mismatch += wrong
    rb, mb = ref.get("boxes", []), mine.get("boxes", [])
    rep.box_count = (len(mb), len(rb))
    if rb and len(rb) == len(mb):
        ra = np.array([[b[0], b[1], b[0] + b[2], b[1] + b[3]] for b in rb])
        ma = np.array([[b[0], b[1], b[0] + b[2], b[1] + b[3]] for b in mb])
        rep.box_err = float(np.abs(ra - ma).max())
        rep.color_mismatch += int(sum(a[4] != b[4] for a, b in zip(rb, mb, strict=True)))
    return rep


def _outline_distance(points: np.ndarray, outline: np.ndarray) -> float:
    """Largest distance from any of ``points`` to the closed polyline ``outline``."""
    a = outline
    b = np.roll(outline, -1, axis=0)
    seg = b - a
    length = np.maximum((seg**2).sum(axis=1), 1e-18)
    worst = 0.0
    for start in range(0, len(points), 256):
        pts = points[start : start + 256]
        t = np.clip(((pts[:, None, :] - a[None]) * seg[None]).sum(axis=2) / length[None], 0, 1)
        near = a[None] + t[:, :, None] * seg[None]
        worst = max(worst, float(np.sqrt(((pts[:, None, :] - near) ** 2).sum(axis=2)).min(axis=1).max()))
    return worst


def compare_images(
    ref_png: str | Path, mine_png: str | Path, out_png: str | Path, rep: Report | None = None, third: str | Path | None = None
) -> None:
    """Write R, SeuratPlot and their difference side by side, and record difference metrics."""
    a = Image.open(ref_png).convert("RGB")
    b = Image.open(mine_png).convert("RGB")
    if a.size != b.size:
        b = b.resize(a.size)
    diff = ImageChops.difference(a, b)
    arr = np.asarray(diff).astype(float).max(axis=2)
    if rep is not None:
        rep.image_mean_diff = float(arr.mean())
        rep.image_changed = float((arr > 64).mean())
    vis = Image.fromarray((255 - np.clip(arr * 2, 0, 255)).astype(np.uint8)).convert("RGB")
    panels = [("Seurat (R)", a), ("SeuratPlot", b), ("difference", vis)]
    if third is not None:
        c = Image.open(third).convert("RGB")
        c = c.resize((int(c.width * a.height / c.height), a.height))
        panels.insert(2, ("scanpy default", c))
    pad, head = 8, 22
    width = sum(p.width for _, p in panels) + pad * (len(panels) + 1)
    sheet = Image.new("RGB", (width, a.height + head + pad), "white")
    draw = ImageDraw.Draw(sheet)
    x = pad
    for title, img in panels:
        draw.text((x + 4, 4), title, fill=(60, 60, 60))
        sheet.paste(img, (x, head))
        draw.rectangle([x - 1, head - 1, x + img.width, head + img.height], outline=(200, 200, 200))
        x += img.width + pad
    sheet.save(out_png)
