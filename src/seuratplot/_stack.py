"""Stacked violins, one slim panel per feature, as ``VlnPlot(stack = TRUE)`` draws them."""

from __future__ import annotations

import dataclasses
import warnings

import numpy as np
import pandas as pd
from matplotlib import ticker as mticker
from matplotlib.patches import Polygon

from ._breaks import extended_breaks
from ._color import hue_pal, to_hex, to_rgba
from ._data import as_factor, default_group, fetch
from ._ggplot import set_discrete_axis
from ._guides import Key, Legend
from ._profile import get_profile
from ._rrandom import RRandom
from ._scatter import new_plot
from ._theme import COWPLOT
from ._units import line_width

OUTLINE = "#333333"


def as_character(value: float) -> str:
    """A number as R's ``as.character`` writes it, with up to 15 significant digits."""
    if value == 0:
        return "0"
    fixed = np.format_float_positional(float(f"{value:.15g}"), trim="-")
    mantissa, exponent = f"{value:.14e}".split("e")
    mantissa = mantissa.rstrip("0").rstrip(".")
    power = int(exponent)
    sci = f"{mantissa}e{'+' if power >= 0 else '-'}{abs(power):02d}"
    return fixed if len(fixed) <= len(sci) else sci


def sparse_labels(lo: float, hi: float) -> tuple[list[float], list[str]]:
    """Breaks of a stacked panel's value axis. Seurat labels only the second to last one.

    The label is picked before breaks outside the axis are dropped, so a panel can end
    up without any label, as it does in Seurat.
    """
    breaks = [float(b) for b in extended_breaks(lo, hi)]
    labels = ["" for _ in breaks]
    if len(breaks) >= 2:
        labels[-2] = as_character(breaks[-2])
    tol = abs(hi - lo) * 1e-10
    kept = [(b, s) for b, s in zip(breaks, labels, strict=True) if lo - tol <= b <= hi + tol]
    return [b for b, _ in kept], [s for _, s in kept]


def stacked_violins(
    adata,
    features,
    *,
    cols,
    idents,
    sort,
    group_by,
    split_by,
    split_plot,
    adjust,
    log,
    add_noise,
    same_y_lims,
    fill_by,
    flip,
    layer,
    use_raw,
    figsize,
    ax,
):
    """Draw the stacked form of a violin plot. See :func:`vln_plot`."""
    from ._exiplot import _group_ids, split_fill, ydensity

    profile = get_profile()
    fill_by = "feature" if fill_by is None else fill_by
    if fill_by not in ("feature", "ident"):
        raise ValueError("`fill_by` must be either 'feature' or 'ident'")
    if split_by is not None and split_plot and not flip:
        raise ValueError("Half violins in a stacked plot need flip=True. Seurat stops with an error for this combination too.")
    if sort:
        raise NotImplementedError("stack=True together with sort is not supported yet.")
    if log:
        raise NotImplementedError("stack=True together with log is not supported yet.")
    names = list(dict.fromkeys(features))
    group_name = group_by if group_by is not None else default_group(adata)
    if group_name not in adata.obs:
        raise KeyError(f"'{group_name}' was not found in adata.obs.")
    ident = as_factor(adata.obs[group_name])
    keep = np.asarray(ident.codes) >= 0
    if idents is not None:
        wanted = {str(v) for v in ([idents] if isinstance(idents, str) else idents)}
        keep &= np.isin(np.asarray(ident.astype(object), dtype=object).astype(str), list(wanted))
    codes = np.asarray(ident.codes)[keep]
    levels = [str(c) for c in ident.categories]
    used = [k for k in range(len(levels)) if np.any(codes == k)]
    shown = [levels[k] for k in used]
    position = {k: i + 1 for i, k in enumerate(used)}
    n = int(keep.sum())

    # Seurat draws the noise for all features in one go, feature after feature.
    noise = RRandom(42).norm(n * len(names)).reshape(len(names), n) / 1e5
    if not add_noise:
        noise = noise * 0
    values = []
    for i, name in enumerate(names):
        column = fetch(adata, name, layer=layer, use_raw=use_raw, profile=profile)[keep].astype(float)
        if column.size and np.all(column == column[0]):
            warnings.warn(f"All cells have the same value of {name}", stacklevel=3)
        else:
            column = column + noise[i]
        values.append(column)

    kept_ident = pd.Categorical(np.asarray(ident.astype(object))[keep], categories=levels)
    split, split_colors = split_fill(adata, keep, kept_ident, split_by, cols)
    half = False
    if split is not None:
        half = bool(split_plot)
        if half and len(split.categories) > 2:
            warnings.warn("Split violin is only supported for <3 groups, using multi-violin.", stacklevel=3)
            half = False
        fill = split_colors
        split_codes = np.asarray(split.codes)
        place = np.array([position.get(k, 0) for k in codes])
        # ggplot2 numbers groups by the discrete variables in the order Seurat maps them. Lying
        # violins have the identity first. Standing ones follow the rule of the single plot.
        groups = _group_ids(place, split_codes, profile.violin_fill_first if flip else False)
    else:
        fill_levels = names if fill_by == "feature" else shown
        if cols is None:
            colors = hue_pal(len(fill_levels))
        else:
            colors = [to_hex(c).upper() for c in ([cols] if isinstance(cols, str) else cols)]
            if len(colors) < len(fill_levels):
                raise ValueError(
                    f"Insufficient values in manual scale. {len(fill_levels)} needed but only {len(colors)} provided."
                )
        fill = dict(zip(fill_levels, colors, strict=False))

    theme = dataclasses.replace(COWPLOT, **{"axis_text_y_size" if flip else "axis_text_x_size": 7.0})
    fig, ax, node = new_plot(ax, figsize, wrapped=False, theme=theme)
    panels = node.wrap_panels(
        names, 1 if flip else len(names), strip="right" if flip else "turned", free="y" if flip else "x", gap=0.0, border=True
    )
    outline = line_width(profile.line_width())
    table, ranges, dropped = [], [], False

    def add(panel, verts, color, order):
        patch = Polygon(
            verts,
            closed=True,
            facecolor=to_rgba(color),
            edgecolor=OUTLINE,
            linewidth=outline,
            joinstyle="round",
            capstyle="butt",
            zorder=1 + order * 1e-4,
        )
        patch.set_snap(False)
        patch.seuratplot_polygon = True
        panel.add_patch(patch)

    for i, (name, panel) in enumerate(zip(names, panels, strict=True)):
        low, high = np.inf, -np.inf
        if split is None:
            for k in used:
                member = values[i][codes == k]
                if member.size < 2:
                    dropped = dropped or member.size > 0
                    continue
                at, _, scaled = ydensity(member, adjust, profile)
                low, high = min(low, float(at.min())), max(high, float(at.max()))
                centre = float(position[k])
                near, far = centre - 0.45 * scaled, centre + 0.45 * scaled
                along = np.r_[at, at[::-1], at[0]]
                across = np.r_[near, far[::-1], near[0]]
                color = fill[name] if fill_by == "feature" else fill[levels[k]]
                add(panel, np.column_stack([across, along] if flip else [along, across]), color, position[k])
                table.append(pd.DataFrame({"feature": name, "ident": levels[k], "expression": at, "violinwidth": scaled}))
        else:
            shapes, per_place = [], {}
            for g in np.unique(groups):
                member = groups == g
                if member.sum() < 2:
                    dropped = True
                    continue
                centre = float(place[member][0])
                per_place.setdefault(centre, []).append(int(g))
                at, _, scaled = ydensity(values[i][member], adjust, profile)
                low, high = min(low, float(at.min())), max(high, float(at.max()))
                shapes.append((int(g), centre, at, scaled, split.categories[int(split_codes[member][0])]))
            n_dodge = 1 if half else max((len(v) for v in per_place.values()), default=1)
            for g, centre, at, scaled, level in shapes:
                if half:
                    mid, half_width = centre, 0.45
                else:
                    index = per_place[centre].index(g) + 1
                    mid = centre + 0.9 * ((index - 0.5) / n_dodge - 0.5)
                    half_width = 0.9 / n_dodge / 2
                near, far = mid - scaled * half_width, mid + scaled * half_width
                if half:
                    # Seurat's half violins: odd groups take the left half, even groups the right one.
                    side, along = (near, at) if g % 2 == 1 else (far[::-1], at[::-1])
                    base = float(round(float(side[0])))
                    across = np.r_[base, side, base, base]
                    along = np.r_[along[0], along, along[-1], along[0]]
                else:
                    along = np.r_[at, at[::-1], at[0]]
                    across = np.r_[near, far[::-1], near[0]]
                add(panel, np.column_stack([across, along] if flip else [along, across]), fill[level], g)
                table.append(
                    pd.DataFrame(
                        {
                            "feature": name,
                            "ident": levels[used[int(centre) - 1]],
                            "split": level,
                            "expression": at,
                            "violinwidth": scaled,
                        }
                    )
                )
        ranges.append((low, high))
    if dropped:
        warnings.warn("Groups with fewer than two datapoints have been dropped.", stacklevel=3)
    finite = [r for r in ranges if np.isfinite(r[0])]
    if not finite:
        raise ValueError("Not enough cells to draw a violin.")
    if same_y_lims:
        shared = (min(r[0] for r in finite), max(r[1] for r in finite))
        ranges = [shared] * len(ranges)
    for (low, high), panel in zip(ranges, panels, strict=True):
        if not np.isfinite(low):
            low, high = 0.0, 1.0
        breaks, labels = sparse_labels(low, high)
        value_axis = panel.yaxis if flip else panel.xaxis
        set_discrete_axis(panel, "x" if flip else "y", shown)
        (panel.set_ylim if flip else panel.set_xlim)(low, high)
        value_axis.set_major_locator(mticker.FixedLocator(breaks))
        value_axis.set_major_formatter(mticker.FixedFormatter(labels))
    node.data = pd.concat(table, ignore_index=True) if table else None

    ax.set_xlabel("Identity" if flip else "Expression Level")
    ax.set_ylabel("Expression Level" if flip else "Identity")
    if flip:
        node.x_text_angle = 45.0
    if split is not None:
        present = [lv for k, lv in enumerate(split.categories) if np.any(split_codes == k)]
        seen_splits = list(dict.fromkeys(np.asarray(split.astype(object)).tolist()))
        if len(seen_splits) == 2:
            names_of = {lv: lv for lv in seen_splits}
        else:
            # Seurat turns "group.split" into "group: split" by plain text replacement.
            names_of = {}
            for pattern in dict.fromkeys(np.asarray(kept_ident.astype(object)).tolist()):
                for level in seen_splits:
                    changed = level.replace(f"{pattern}.", f"{pattern}: ")
                    if ": " in changed:
                        names_of.setdefault(level, changed)
        keys = [Key(names_of.get(lv, lv), OUTLINE, fill=fill[lv], kind="rect", linewidth=profile.line_width()) for lv in present]
    else:
        key_labels = list(fill_levels)
        if cols is not None and fill_by == "feature" and len(shown) >= len(names):
            # With its own colours Seurat labels the legend with the group names, even when
            # the colours stand for features. The plot is drawn the same way here.
            key_labels = shown[: len(names)]
        keys = [
            Key(label, OUTLINE, fill=fill[lv], kind="rect", linewidth=profile.line_width())
            for lv, label in zip(fill_levels, key_labels, strict=True)
        ]
    node.guides = [Legend(keys)]
    return fig
