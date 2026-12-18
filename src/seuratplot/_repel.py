"""Labels pushed apart the way the ggrepel package does it.

Seurat's ``repel = TRUE`` hands the cluster labels to ``geom_text_repel`` or
``geom_label_repel``. ggrepel treats every label as a box and every labelled
position as a small circle and lets them push each other around until nothing
overlaps, starting from a tiny random offset. The routines below follow
ggrepel 0.9.8 step by step, in the same order of arithmetic, because the
result of such a simulation depends on its last digits.

All positions are fractions of the panel, with y pointing up.
"""

from __future__ import annotations

import math

import numpy as np

from ._rrandom import RRandom

_MIN_DISTANCE_SQUARED = 0.0004
_POINT_FORCE = 100.0
_VELOCITY_DECAY = 0.7


def _centroid(box, hjust: float, vjust: float) -> tuple[float, float]:
    return box[0] + (box[2] - box[0]) * hjust, box[1] + (box[3] - box[1]) * vjust


def _push(a, b, force: float) -> tuple[float, float]:
    """Force that drives ``a`` away from ``b``, stronger across the shorter side."""
    dx, dy = abs(a[0] - b[0]), abs(a[1] - b[1])
    d2 = max(dx * dx + dy * dy, _MIN_DISTANCE_SQUARED)
    root = math.sqrt(d2)
    fx = force * ((a[0] - b[0]) / root) / d2
    fy = force * ((a[1] - b[1]) / root) / d2
    if dx > dy:
        fy = fy * 2
    else:
        fx = fx * 2
    return fx, fy


def _pull(a, b, force: float) -> tuple[float, float]:
    return force * (a[0] - b[0]), force * (a[1] - b[1])


def _nearly(a: float, b: float) -> bool:
    return abs(b - a) < 2.220446049250313e-16 * 100


def _lines_cross(p1, q1, p2, q2) -> bool:
    """Whether the line from label 1 to its point crosses the line of label 2."""
    if q1[0] == q2[0] and q1[1] == q2[1]:
        return False
    if p1[0] == q1[0] and p1[1] == q1[1]:
        return False
    if p2[0] == q2[0] and p2[1] == q2[1]:
        return False
    dy1, dx1 = q1[1] - p1[1], q1[0] - p1[0]
    dy2, dx2 = q2[1] - p2[1], q2[0] - p2[0]
    slope1 = _divide(dy1, dx1)
    intercept1 = q1[1] - q1[0] * slope1
    slope2 = _divide(dy2, dx2)
    intercept2 = q2[1] - q2[0] * slope2
    if _nearly(dx1, 0.0):
        if _nearly(dx2, 0.0):
            return False
        x = p1[0]
        y = slope2 * x + intercept2
    elif _nearly(dx2, 0.0):
        x = p2[0]
        y = slope1 * x + intercept1
    else:
        if _nearly(slope1, slope2):
            return False
        x = (intercept2 - intercept1) / (slope1 - slope2)
        y = slope1 * x + intercept1
    return not (
        (x < p1[0] and x < q1[0])
        or (x > p1[0] and x > q1[0])
        or (y < p1[1] and y < q1[1])
        or (y > p1[1] and y > q1[1])
        or (x < p2[0] and x < q2[0])
        or (x > p2[0] and x > q2[0])
        or (y < p2[1] and y < q2[1])
        or (y > p2[1] and y > q2[1])
    )


def _divide(a: float, b: float) -> float:
    """Division that gives infinity or NaN for a zero divisor, as in C."""
    if b != 0:
        return a / b
    if a == 0 or a != a:
        return float("nan")
    return math.copysign(float("inf"), a) * math.copysign(1.0, b)


def _inside(box, xlim, ylim):
    """Move a box back into the panel."""
    x1, y1, x2, y2 = box
    width, height = abs(x1 - x2), abs(y1 - y2)
    if x1 < xlim[0]:
        x1 = xlim[0]
        x2 = x1 + width
    elif x2 > xlim[1]:
        x2 = xlim[1]
        x1 = x2 - width
    if y1 < ylim[0]:
        y1 = ylim[0]
        y2 = y1 + height
    elif y2 > ylim[1]:
        y2 = ylim[1]
        y1 = y2 - height
    return [x1, y1, x2, y2]


def repel_boxes(
    points,
    point_size,
    point_padding: float,
    boxes,
    noise,
    *,
    xlim=(0.0, 1.0),
    ylim=(0.0, 1.0),
    force_push: float = 1e-6,
    force_pull: float = 1e-2,
    max_iter: int = 10000,
    max_overlaps: float = 10,
):
    """ggrepel's ``repel_boxes2`` for labels centred on their boxes.

    ``points`` are the labelled positions, ``boxes`` the label boxes as (x1, y1, x2, y2)
    and ``noise`` one random offset per box. Returns the box centres and a flag for labels
    ggrepel gives up on because they overlap too many others.
    """
    points = [(float(p[0]), float(p[1])) for p in points]
    n_points, n_texts = len(points), len(boxes)
    radius = [float(point_size[i]) + (point_padding + point_padding) / 4.0 for i in range(n_points)]
    text = []
    widths = []
    for i in range(n_texts):
        x1, y1, x2, y2 = (float(v) for v in boxes[i])
        widths.append(abs(x2 - x1))
        shift = float(noise[i])
        text.append([x1 + shift, y1 + shift, x2 + shift, y2 + shift])
    start = [_centroid(b, 0.5, 0.5) for b in text]
    low, high = min(widths), max(widths)
    widths = [_divide(w - low, high) for w in widths]
    velocity = [(0.0, 0.0)] * n_texts
    total = [0.0] * n_texts
    skipped = [False] * n_texts
    no_point = point_padding == 0
    iteration, n_overlaps = 0, 1
    while n_overlaps and iteration < max_iter:
        iteration += 1
        n_overlaps = 0
        force_push *= 0.99999
        force_pull *= 0.9999
        for i in range(n_texts):
            if iteration == 2 and total[i] > max_overlaps:
                skipped[i] = True
            if skipped[i]:
                continue
            total[i] = 0
            hit = False
            fx = fy = 0.0
            ci = _centroid(text[i], 0.5, 0.5)
            own = point_size[i] * _POINT_FORCE * force_push
            # The box of this label does not move while its forces are added up, so the
            # numbers of the overlap tests that depend on it alone are taken once.
            bx1, by1, bx2, by2 = text[i]
            mid_x = (bx1 + bx2) / 2
            half_w = abs(bx1 - mid_x)
            mid_y = (by1 + by2) / 2
            half_h = abs(by1 - mid_y)
            for j in range(n_points):
                other = i != j and not (j < n_texts and skipped[j])
                if other and j < n_texts:
                    bj = text[j]
                    if bj[0] <= bx2 and bj[1] <= by2 and bj[2] >= bx1 and bj[3] >= by1:
                        n_overlaps += 1
                        hit = True
                        total[i] += 1
                        px, py = _push(ci, _centroid(bj, 0.5, 0.5), force_push)
                        fx, fy = fx + px, fy + py
                if point_size[j] == 0 and no_point:
                    continue
                # Does the circle around point j reach into the box?
                cx, cy = points[j]
                reach = radius[j]
                dx = abs(cx - mid_x)
                if dx > half_w + reach:
                    continue
                dy = abs(cy - mid_y)
                if dy > half_h + reach:
                    continue
                if not (dx <= half_w or dy <= half_h):
                    corner_x, corner_y = dx - half_w, dy - half_h
                    if corner_x * corner_x + corner_y * corner_y > reach * reach:
                        continue
                n_overlaps += 1
                hit = True
                total[i] += 1
                px, py = _push(ci, points[j], own)
                fx, fy = fx + px, fy + py
            if not hit:
                px, py = _pull(start[i], ci, force_pull)
                fx, fy = fx + px, fy + py
            boost = 1.0
            if total[i] > 10:
                boost += 0.5
            else:
                boost += 0.05 * total[i]
            scale = widths[i] + 1e-6
            vx = boost * velocity[i][0] * scale * _VELOCITY_DECAY + fx
            vy = boost * velocity[i][1] * scale * _VELOCITY_DECAY + fy
            velocity[i] = (vx, vy)
            b = text[i]
            text[i] = _inside([b[0] + vx, b[1] + vy, b[2] + vx, b[3] + vy], xlim, ylim)
            if n_overlaps == 0 or iteration % 5 == 0:
                for j in range(n_texts):
                    cj = _centroid(text[j], 0.5, 0.5)
                    ci = _centroid(text[i], 0.5, 0.5)
                    if i != j and _lines_cross(ci, points[i], cj, points[j]):
                        n_overlaps += 1
                        for strength in (1.0, 1.25):
                            mx, my = _pull(cj, ci, strength)
                            ox, oy = _pull(ci, cj, strength)
                            b = text[i]
                            text[i] = [b[0] + mx, b[1] + my, b[2] + mx, b[3] + my]
                            b = text[j]
                            text[j] = [b[0] + ox, b[1] + oy, b[2] + ox, b[3] + oy]
                            ci = _centroid(text[i], 0.5, 0.5)
                            cj = _centroid(text[j], 0.5, 0.5)
                            if not _lines_cross(ci, points[i], cj, points[j]):
                                break
    xs = [(b[0] + b[2]) / 2 for b in text]
    ys = [(b[1] + b[3]) / 2 for b in text]
    return xs, ys, skipped


def line_start(point, box) -> tuple[float, float]:
    """Where ggrepel lets the line to a point leave the label box."""
    px, py = point
    left = right = top = bottom = False
    if box[0] <= px <= box[2]:
        x = px
    elif px > box[2]:
        x, right = box[2], True
    else:
        x, left = box[0], True
    if box[1] <= py <= box[3]:
        y = py
    elif py > box[3]:
        y, top = box[3], True
    else:
        y, bottom = box[1], True
    mid_x, mid_y = (box[0] + box[2]) * 0.5, (box[3] + box[1]) * 0.5
    d = math.sqrt((px - x) ** 2 + (py - y) ** 2)
    across, along = (top or bottom), (left or right)
    if across and not along:
        other = math.sqrt((px - mid_x) ** 2 + (py - y) ** 2)
        x = x + (mid_x - x) * d / other
    elif along and not across:
        other = math.sqrt((px - x) ** 2 + (py - mid_y) ** 2)
        y = y + (mid_y - y) * d / other
    elif along and across:
        other1 = math.sqrt((px - mid_x) ** 2 + (py - y) ** 2)
        other2 = math.sqrt((px - x) ** 2 + (py - mid_y) ** 2)
        if other1 < other2:
            x = x + (mid_x - x) * d / other1
        else:
            y = y + (mid_y - y) * d / other2
    return x, y


def toward(start, point, distance: float) -> tuple[float, float]:
    """The spot ``distance`` away from ``point`` on the way to ``start``."""
    theta = math.atan2(start[1] - point[1], start[0] - point[0])
    return point[0] + distance * math.cos(theta), point[1] + distance * math.sin(theta)


def panel_point_size(width: float, height: float, lines: float) -> float:
    """Size ggrepel gives a point or its padding, as a fraction of the panel width.

    ``width`` and ``height`` are the panel size and ``lines`` the size in text lines,
    all in the same unit.
    """
    ratio = width / height
    if ratio > 1:
        ratio = ratio ** (1 / (1.15 * ratio))
    return ratio * (lines / width) / 13


def start_noise(stream: RRandom, count: int, force: float = 1.0) -> np.ndarray:
    """The random offsets ggrepel starts from.

    ggrepel takes a seed from R's random stream when the labels are drawn and makes
    its own offsets from that seed.
    """
    seed = stream.sample_int_max()
    return RRandom(seed).norm(count) * (force * 1e-6)
