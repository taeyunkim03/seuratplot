"""VlnPlot and RidgePlot.

Both go through the same preparation in Seurat (``ExIPlot`` and
``SingleExIPlot``). The values get a tiny amount of random noise from R's
generator seeded with 42, the density uses R's ``density`` with the Silverman
bandwidth, and the points are jittered with a seed drawn from the same random
stream. All of that is reproduced here so the shapes and the position of every
point agree with R.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd
from matplotlib import ticker as mticker
from matplotlib.patches import Polygon

from . import _rmath
from ._breaks import format_numbers, log_breaks
from ._color import hue_pal, to_hex, to_rgba
from ._data import as_factor, default_group, fetch, reduction_name
from ._ggplot import expand_limits, set_discrete_axis
from ._guides import Key, Legend
from ._patchwork import several
from ._profile import Profile, get_profile
from ._rlayer import PointImage
from ._rrandom import RRandom
from ._scatter import RASTER_THRESHOLD, draw_points, new_plot
from ._theme import RIDGES
from ._units import line_width

OUTLINE = "#333333"
# Position of the plot being drawn among the panels of one call. See ``Profile.jitter_seed_at_build``.
_panel_index = 0


def invert_hex(colors: Sequence[str]) -> list[str]:
    """Seurat's ``InvertHex``. Every hex digit d becomes 15 minus d."""
    table = {ch: f"{15 - int(ch, 16):X}" for ch in "0123456789ABCDEF"}
    out = []
    for color in colors:
        digits = to_hex(color).upper().lstrip("#")
        out.append("#" + "".join(table[ch] for ch in digits))
    return out


def _interleave(first: Sequence[str], second: Sequence[str]) -> list[str]:
    out = []
    for a, b in zip(first, second, strict=True):
        out.extend([a, b])
    return out


@dataclass
class Prepared:
    """One feature's values and grouping after Seurat's preparation steps."""

    feature: str
    values: np.ndarray  # one value per kept cell, noise included
    ident: pd.Categorical
    split: pd.Categorical | None
    fill_colors: dict[str, str]  # colour of each fill level
    fill_labels: dict[str, str]
    y_max: float
    y_min: float
    jitter_seed: int
    axis_label: str | None
    pt_size: float
    log: bool


def split_fill(adata, keep: np.ndarray, ident: pd.Categorical, split_by: str | None, cols):
    """The split of every cell and the colour of every split level, as ``ExIPlot`` sets them up."""
    if split_by is None:
        return None, {}
    if split_by not in adata.obs:
        raise KeyError(f"'{split_by}' was not found in adata.obs.")
    split_all = as_factor(adata.obs[split_by])
    split = pd.Categorical(np.asarray(split_all.astype(object))[keep], categories=[str(c) for c in split_all.categories])
    levels = list(split.categories)
    n_ident = len(ident.categories)
    if cols is None:
        colors = _interleave(hue_pal(n_ident), invert_hex(hue_pal(n_ident)))
    elif isinstance(cols, str) and cols == "interaction":
        combos = [f"{a}.{b}" for b in levels for a in ident.categories]
        joined = [f"{a}.{b}" for a, b in zip(ident.astype(str), split.astype(str), strict=True)]
        split = pd.Categorical(joined, categories=combos)
        levels = combos
        colors = hue_pal(n_ident)
    else:
        colors = [to_hex(c).upper() for c in ([cols] if isinstance(cols, str) else cols)]
    if len(colors) < len(levels):
        colors = _interleave(colors, invert_hex(colors))
    colors = [colors[i % len(colors)] for i in range(len(levels))]
    return split, dict(zip(levels, colors, strict=True))


def prepare(
    adata,
    feature: str,
    *,
    cols,
    pt_size,
    idents,
    sort,
    group_by,
    split_by,
    y_max,
    log: bool,
    add_noise: bool,
    layer,
    use_raw,
    profile: Profile,
    kind: str,
) -> Prepared:
    """Port of the data handling in ``ExIPlot`` and ``SingleExIPlot``."""
    if not isinstance(feature, str):
        feature = list(feature)
        if len(feature) != 1:
            raise NotImplementedError("Several features are drawn as separate panels, which is not available yet.")
        feature = feature[0]
    group_name = group_by if group_by is not None else default_group(adata)
    if group_name not in adata.obs:
        raise KeyError(f"'{group_name}' was not found in adata.obs.")
    ident = as_factor(adata.obs[group_name])
    keep = np.asarray(ident.codes) >= 0
    if idents is not None:
        wanted = {str(v) for v in ([idents] if isinstance(idents, str) else idents)}
        keep &= np.isin(np.asarray(ident.astype(object), dtype=object).astype(str), list(wanted))
    values = fetch(adata, feature, layer=layer, use_raw=use_raw, profile=profile)[keep].astype(float)
    ident = pd.Categorical(np.asarray(ident.astype(object))[keep], categories=[str(c) for c in ident.categories])
    if pt_size is None:
        pt_size = min(1583.0 / max(adata.n_vars, 1), 1.0)

    fill_labels: dict[str, str] = {}
    split, split_colors = split_fill(adata, keep, ident, split_by, cols)
    if split is not None:
        fill_colors = split_colors

    if sort:
        means = {}
        for k, level in enumerate(ident.categories):
            member = values[np.asarray(ident.codes) == k]
            if member.size:
                means[level] = _rmath.r_mean(member)
        decreasing = isinstance(sort, str) and "decreasing".startswith(sort.lower()) and len(sort) > 0
        ordered = sorted(means, key=lambda lv: means[lv], reverse=decreasing)
        ordered.reverse()
        ident = pd.Categorical(ident.astype(object), categories=ordered)

    rng = RRandom(42)
    noise = rng.norm(values.size)
    if log:
        noise = noise / 200
        values = values + 1
    else:
        noise = noise / 1e5
    if not add_noise:
        noise = noise * 0
    if values.size and np.all(values == values[0]):
        warnings.warn(f"All cells have the same value of {feature}.", stacklevel=3)
    else:
        values = values + noise
    finite = values[np.isfinite(values)]
    top = float(y_max) if y_max is not None else float(finite.max())
    jitter_seed = rng.sample_int_max()
    if split is None and profile.jitter_seed_at_build:
        for _ in range(_panel_index):
            jitter_seed = rng.sample_int_max()

    if split is None:
        present = [lv for k, lv in enumerate(ident.categories) if np.any(np.asarray(ident.codes) == k)]
        if cols is None:
            fill_colors = dict(zip(present, hue_pal(len(present)), strict=True))
        elif isinstance(cols, dict):
            fill_colors = {lv: to_hex(cols[lv]).upper() for lv in present if lv in cols}
        else:
            given = [to_hex(c).upper() for c in ([cols] if isinstance(cols, str) else cols)]
            if len(given) < len(present):
                raise ValueError(f"Insufficient values in manual scale. {len(present)} needed but only {len(given)} provided.")
            fill_colors = dict(zip(present, given, strict=False))
        fill_labels = {lv: lv for lv in present}
    else:
        present = [lv for k, lv in enumerate(split.categories) if np.any(np.asarray(split.codes) == k)]
        fill_labels = {lv: lv for lv in present}

    axis_label: str | None = "Expression Level"
    if feature in adata.obs:
        axis_label = None
    elif feature not in adata.var_names and (adata.raw is None or feature not in adata.raw.var_names):
        for key in adata.obsm.keys():
            if feature.lower().startswith(profile.reduction_key(reduction_name(key)).lower()):
                axis_label = "Embeddings Value"
    return Prepared(
        feature,
        values,
        ident,
        split,
        fill_colors,
        fill_labels,
        top,
        float(values.min()),
        jitter_seed,
        axis_label,
        float(pt_size),
        log,
    )


def _largest_value(adata, names, idents, group_by, layer, use_raw, profile) -> float:
    """Largest raw value among the features, which Seurat uses for ``same.y.lims``."""
    keep = np.ones(adata.n_obs, dtype=bool)
    if idents is not None:
        group = as_factor(adata.obs[group_by if group_by is not None else default_group(adata)])
        wanted = {str(v) for v in ([idents] if isinstance(idents, str) else idents)}
        keep = np.isin(np.asarray(group.astype(object), dtype=object).astype(str), list(wanted))
    return float(max(np.nanmax(fetch(adata, name, layer=layer, use_raw=use_raw, profile=profile)[keep]) for name in names))


def _group_ids(x_codes: np.ndarray, fill_codes: np.ndarray | None, fill_first: bool = True) -> np.ndarray:
    """Group numbers as ggplot2 assigns them.

    ``fill_first`` numbers all groups of the first fill level before those of the
    second. Otherwise the groups are numbered position by position.
    """
    if fill_codes is None:
        key = x_codes.astype(np.int64)
    elif fill_first:
        key = fill_codes.astype(np.int64) * (int(x_codes.max()) + 1) + x_codes
    else:
        key = x_codes.astype(np.int64) * (int(fill_codes.max()) + 1) + fill_codes
    uniq = np.unique(key)
    return np.searchsorted(uniq, key) + 1


def ydensity(values: np.ndarray, adjust: float, profile: Profile):
    """``stat_ydensity`` with ``trim = TRUE`` for one group. Returns y and the width scaled to one."""
    bw = _rmath.bw_nrd0(values)
    at, dens = _rmath.density(
        values, bw, float(values.min()), float(values.max()), n=512, adjust=adjust, old_coords=profile.density_old_coords
    )
    return at, dens, dens / dens.max()


def vln_plot(
    adata,
    features,
    *,
    cols=None,
    pt_size: float | None = None,
    alpha: float = 1,
    idents=None,
    sort: bool | str = False,
    group_by: str | None = None,
    split_by: str | None = None,
    adjust: float = 1,
    y_max: float | None = None,
    log: bool = False,
    split_plot: bool = False,
    add_noise: bool = True,
    ncol: int | None = None,
    same_y_lims: bool = False,
    combine: bool = True,
    stack: bool = False,
    flip: bool = False,
    fill_by: str | None = None,
    raster: bool | None = None,
    raster_dpi: float | None = None,
    layer: str | None = None,
    use_raw: bool | None = None,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Violin plot of one or more features across groups, like ``Seurat::VlnPlot``.

    Parameters
    ----------
    adata
        Annotated data matrix holding log-normalised values.
    features
        Genes, numeric ``adata.obs`` columns or embedding columns such as ``PC_1``. Several
        features give one panel each, without legends, as in Seurat.
    cols
        Fill colours, one per group in order, or a mapping from group to colour. The default
        is ggplot2's hue palette.
    pt_size
        Size of the jittered points. Zero hides them. The default follows Seurat,
        ``min(1583 / number of genes, 1)``.
    alpha
        Opacity of the points.
    idents
        Groups to include.
    sort
        Order the groups by their mean. ``True`` and ``"increasing"`` put the highest first
        and ``"decreasing"`` the lowest first, which is how Seurat behaves.
    group_by
        Column of ``adata.obs`` to group cells by. The default is the first of
        ``seurat_clusters``, ``leiden`` and ``louvain`` that exists.
    split_by
        Column of ``adata.obs`` to split each group by. Violins are drawn side by side.
    adjust
        Multiplier of the density bandwidth.
    y_max
        Upper limit of the y axis. Larger values are dropped, as in ggplot2.
    log
        Plot on a log10 axis. Seurat adds one to the values first.
    split_plot
        With two splits, draw half violins instead of side by side ones.
    add_noise
        Add Seurat's tiny random noise to the values, which keeps the density defined for
        groups where every cell has the same value.
    ncol
        Number of columns when several features are given. The default is up to three, or
        four for more than nine features.
    same_y_lims
        Give all panels the y limit of the largest value among the features.
    combine
        With several features, return one figure. ``False`` returns a list of figures.
    stack
        Draw several features as slim panels that share the group axis, with the violins
        lying on their side. ``ncol``, ``y_max`` and the points are not used then.
    flip
        With ``stack``, put the groups on the x axis and stack the features as rows.
    fill_by
        With ``stack``, colour the violins by ``"feature"``, the default, or by ``"ident"``.
    raster
        Draw the points as one image instead of single shapes. The default does so above
        100,000 cells, as Seurat does when the ggrastr package is installed. It keeps PDF
        files small.
    raster_dpi
        Resolution of that image. The default follows the Seurat version of the profile,
        300 since Seurat 5.3.0 and about 72 before.
    layer, use_raw
        Where to read expression from. The default is ``adata.raw`` if present, else ``adata.X``.
    figsize
        Figure size in inches when a new figure is made. The default is 7 by 7.
    ax
        Draw into this Axes instead of making a figure.

    Returns
    -------
    matplotlib.figure.Figure
    """
    profile = get_profile()
    names = [features] if isinstance(features, str) else list(features)
    if stack:
        if len(names) < 2:
            # Seurat falls back to the plain plot for a single feature.
            warnings.warn("Only one feature given, so stack is ignored.", stacklevel=2)
        else:
            from ._stack import stacked_violins

            if ncol is not None:
                warnings.warn("'ncol' is ignored with 'stack' is True", stacklevel=2)
            if y_max is not None:
                warnings.warn("'y_max' is ignored when 'stack' is True", stacklevel=2)
            return stacked_violins(
                adata,
                names,
                cols=cols,
                idents=idents,
                sort=sort,
                group_by=group_by,
                split_by=split_by,
                split_plot=split_plot,
                adjust=adjust,
                log=log,
                add_noise=add_noise,
                same_y_lims=same_y_lims,
                fill_by=fill_by,
                flip=flip,
                layer=layer,
                use_raw=use_raw,
                figsize=figsize,
                ax=ax,
            )
    if same_y_lims and y_max is None:
        y_max = _largest_value(adata, names, idents, group_by, layer, use_raw, profile)
    if len(names) > 1:

        def one(name, ax, figsize):
            global _panel_index
            _panel_index = names.index(name)
            try:
                return vln_plot(
                    adata,
                    name,
                    cols=cols,
                    pt_size=pt_size,
                    alpha=alpha,
                    idents=idents,
                    sort=sort,
                    group_by=group_by,
                    split_by=split_by,
                    adjust=adjust,
                    y_max=y_max,
                    log=log,
                    split_plot=split_plot,
                    add_noise=add_noise,
                    raster=raster,
                    raster_dpi=raster_dpi,
                    layer=layer,
                    use_raw=use_raw,
                    figsize=figsize,
                    ax=ax,
                )
            finally:
                _panel_index = 0

        count = len(names)
        return several(
            names, one, ncol=ncol or (4 if count > 9 else min(count, 3)), combine=combine, figsize=figsize, ax=ax, legend=False
        )
    prep = prepare(
        adata,
        names[0],
        cols=cols,
        pt_size=pt_size,
        idents=idents,
        sort=sort,
        group_by=group_by,
        split_by=split_by,
        y_max=y_max,
        log=log,
        add_noise=add_noise,
        layer=layer,
        use_raw=use_raw,
        profile=profile,
        kind="violin",
    )
    half = split_plot and prep.split is not None
    if half and len(prep.split.categories) > 2:
        warnings.warn("Split violin is only supported for <3 groups, using multi-violin.", stacklevel=2)
        half = False

    fig, ax, node = new_plot(ax, figsize, wrapped=True)
    values = prep.values
    plot_values = np.log10(values) if log else values
    if log:
        inside = np.isfinite(plot_values)
    else:
        inside = (values >= prep.y_min) & (values <= prep.y_max)
    ident_codes = np.asarray(prep.ident.codes)
    used = [k for k in range(len(prep.ident.categories)) if np.any(ident_codes == k)]
    position = {k: i + 1 for i, k in enumerate(used)}
    x_levels = [prep.ident.categories[k] for k in used]
    x_of = np.array([position.get(k, 0) for k in ident_codes], dtype=float)
    fill_codes = np.asarray(prep.split.codes) if prep.split is not None else None
    fill_levels = list(prep.split.categories) if prep.split is not None else list(prep.ident.categories)
    fill_of = fill_codes if fill_codes is not None else ident_codes
    groups = _group_ids(x_of.astype(int), fill_codes, profile.violin_fill_first)

    outline_w = profile.line_width()
    per_x: dict[float, list[int]] = {}
    shapes = []
    dropped = False
    for g in np.unique(groups):
        member = (groups == g) & inside
        if member.sum() < 2:
            dropped = dropped or member.sum() > 0 or np.any(groups == g)
            continue
        centre = float(x_of[groups == g][0])
        per_x.setdefault(centre, []).append(int(g))
        y, dens, scaled = ydensity(plot_values[member], adjust, profile)
        level = fill_levels[int(fill_of[groups == g][0])]
        shapes.append((int(g), centre, y, scaled, prep.fill_colors.get(level)))
    if dropped:
        warnings.warn("Groups with fewer than two datapoints have been dropped.", stacklevel=2)
    n_dodge = max((len(v) for v in per_x.values()), default=1) if prep.split is not None and not half else 1

    table = []
    for g, centre, y, scaled, color in shapes:
        if prep.split is not None and not half:
            index = per_x[centre].index(g) + 1
            x_mid = centre + 0.9 * ((index - 0.5) / n_dodge - 0.5)
            half_width = 0.9 / n_dodge / 2
        else:
            x_mid, half_width = centre, 0.45
        left = x_mid - scaled * half_width
        right = x_mid + scaled * half_width
        if half:
            if g % 2 == 1:
                xs, ys = left, y
            else:
                xs, ys = right[::-1], y[::-1]
            base = float(round(float(xs[0])))
            verts = np.column_stack([np.r_[base, xs, base, base], np.r_[ys[0], ys, ys[-1], ys[0]]])
        else:
            verts = np.column_stack([np.r_[left, right[::-1], left[0]], np.r_[y, y[::-1], y[0]]])
        if color is not None:
            patch = Polygon(
                verts,
                closed=True,
                facecolor=to_rgba(color),
                edgecolor=OUTLINE,
                linewidth=line_width(outline_w),
                joinstyle="round",
                capstyle="butt",
                zorder=1 + g * 1e-4,
            )
            patch.set_snap(False)
            patch.seuratplot_polygon = True
            ax.add_patch(patch)
        table.append(pd.DataFrame({"group": g, "x": x_mid, "y": y, "violinwidth": scaled, "width": 0.9}))
    node.data = pd.concat(table, ignore_index=True) if table else None

    if prep.pt_size > 0:
        rng = RRandom(prep.jitter_seed)
        if prep.split is None:
            jitter = -0.4 + 0.8 * rng.unif(values.size)
            px = x_of + jitter
        else:
            counts: dict[float, list[int]] = {}
            for g in np.unique(groups):
                counts.setdefault(float(x_of[groups == g][0]), []).append(int(g))
            n_pt = max(len(v) for v in counts.values())
            width = 0.4 / (n_pt + 2)
            index = np.array([counts[float(xv)].index(int(g)) + 1 for xv, g in zip(x_of, groups, strict=True)], dtype=float)
            dodged = x_of + 0.9 * ((index - 0.5) / n_pt - 0.5)
            px = dodged + (-width + 2 * width * rng.unif(values.size))
        show = inside
        as_image = raster if raster is not None else values.size > RASTER_THRESHOLD
        if show.any() and as_image:
            dots = PointImage(
                ax,
                px[show],
                plot_values[show],
                to_rgba("black", alpha),
                prep.pt_size,
                profile.point_stroke(),
                raster_dpi if raster_dpi is not None else profile.violin_raster_dpi,
                zorder=3,
            )
            ax.add_artist(dots)
            node.point_image = dots
        elif show.any():
            draw_points(
                ax,
                px[show],
                plot_values[show],
                ["black"] * int(show.sum()),
                np.full(int(show.sum()), prep.pt_size),
                profile.point_stroke(),
                alpha,
                zorder=3,
            )

    set_discrete_axis(ax, "x", x_levels)
    if log:
        finite = plot_values[inside]
        lo, hi = expand_limits(float(finite.min()), float(finite.max()))
        ax.set_ylim(lo, hi)
        breaks = log_breaks(10.0**lo, 10.0**hi)
        shown = [b for b in breaks if lo <= math.log10(b) <= hi]
        ax.yaxis.set_major_locator(mticker.FixedLocator(np.log10(shown)))
        ax.yaxis.set_major_formatter(mticker.FixedFormatter(format_numbers(shown)))
    else:
        ax.set_ylim(*expand_limits(prep.y_min, prep.y_max))
    ax.set_title(prep.feature)
    ax.set_xlabel("Identity")
    ax.set_ylabel(prep.axis_label or "")
    node.x_text_angle = 45.0
    node.title_hjust = 0.5

    drawn_levels = [lv for lv in prep.fill_labels if lv in prep.fill_colors]
    keys = [
        Key(prep.fill_labels[lv], OUTLINE, fill=prep.fill_colors[lv], kind="rect", linewidth=outline_w) for lv in drawn_levels
    ]
    node.guides = [Legend(keys)] if keys else []
    return fig


def ridge_plot(
    adata,
    features,
    *,
    cols=None,
    idents=None,
    sort: bool | str = False,
    group_by: str | None = None,
    y_max: float | None = None,
    log: bool = False,
    ncol: int | None = None,
    same_y_lims: bool = False,
    combine: bool = True,
    layer: str | None = None,
    use_raw: bool | None = None,
    figsize: tuple[float, float] | None = None,
    ax=None,
):
    """Ridge plot of one or more features across groups, like ``Seurat::RidgePlot``.

    Parameters
    ----------
    adata
        Annotated data matrix holding log-normalised values.
    features
        Genes, numeric ``adata.obs`` columns or embedding columns such as ``PC_1``. Several
        features give one panel each, without legends, as in Seurat.
    cols
        Fill colours, one per group in order, or a mapping from group to colour. The default
        is ggplot2's hue palette.
    idents
        Groups to include.
    sort
        Order the groups by their mean, as in ``vln_plot``.
    group_by
        Column of ``adata.obs`` to group cells by. The default is the first of
        ``seurat_clusters``, ``leiden`` and ``louvain`` that exists.
    y_max
        Upper limit of the x axis. Larger values are dropped. Seurat applies this from
        version 6 on and ignores it before, and so does this function.
    log
        Plot on a log10 axis. Seurat adds one to the values first.
    ncol, same_y_lims, combine
        As in ``vln_plot``.
    layer, use_raw
        Where to read expression from. The default is ``adata.raw`` if present, else ``adata.X``.
    figsize
        Figure size in inches when a new figure is made. The default is 7 by 7.
    ax
        Draw into this Axes instead of making a figure.

    Returns
    -------
    matplotlib.figure.Figure
    """
    profile = get_profile()
    names = [features] if isinstance(features, str) else list(features)
    if same_y_lims and y_max is None:
        y_max = _largest_value(adata, names, idents, group_by, layer, use_raw, profile)
    if len(names) > 1:

        def one(name, ax, figsize):
            return ridge_plot(
                adata,
                name,
                cols=cols,
                idents=idents,
                sort=sort,
                group_by=group_by,
                y_max=y_max,
                log=log,
                layer=layer,
                use_raw=use_raw,
                figsize=figsize,
                ax=ax,
            )

        count = len(names)
        return several(
            names, one, ncol=ncol or (4 if count > 9 else min(count, 3)), combine=combine, figsize=figsize, ax=ax, legend=False
        )
    features = names[0]
    prep = prepare(
        adata,
        features,
        cols=cols,
        pt_size=0,
        idents=idents,
        sort=sort,
        group_by=group_by,
        split_by=None,
        y_max=y_max,
        log=log,
        add_noise=True,
        layer=layer,
        use_raw=use_raw,
        profile=profile,
        kind="ridge",
    )
    fig, ax, node = new_plot(ax, figsize, wrapped=True, theme=RIDGES)
    values = np.log10(prep.values) if log else prep.values
    ok = np.isfinite(values)
    cap = None
    if y_max is not None and profile.ridge_uses_y_max:
        cap = math.log10(y_max) if log else float(y_max)
        ok &= values <= cap
    codes = np.asarray(prep.ident.codes)
    used = [k for k in range(len(prep.ident.categories)) if np.any(codes == k)]
    levels = [prep.ident.categories[k] for k in used]
    position = {k: i + 1 for i, k in enumerate(used)}

    members = {k: values[(codes == k) & ok] for k in used}
    widths = [_rmath.bw_nrd0(v) for v in members.values() if v.size > 1]
    if not widths:
        raise ValueError("Not enough cells to estimate a density.")
    bandwidth = _rmath.r_mean(widths)
    start = float(values[ok].min()) - 3 * bandwidth
    stop = float(values[ok].max()) + 3 * bandwidth
    curves = {}
    for k, member in members.items():
        if member.size < 3:
            continue
        curves[k] = _rmath.density(member, bandwidth, start, stop, n=512, old_coords=profile.density_old_coords)
    table = []
    top = 0.0
    if curves:
        ys = [position[k] for k in curves]
        h_max = max(float(d.max()) for _, d in curves.values())
        iscale = 1.0 if len(curves) < 2 else (max(ys) - min(ys)) / ((len(curves) - 1) * h_max)
        for k in sorted(curves, key=lambda key: -position[key]):
            x, dens = curves[k]
            if cap is not None:
                # The axis limit drops the part of the curve beyond it, as it does in ggplot2.
                x, dens = x[x <= cap], dens[x <= cap]
            base = float(position[k])
            crest = base + iscale * 4 * dens
            top = max(top, float(crest.max()))
            color = prep.fill_colors.get(prep.ident.categories[k])
            order = 2 + (len(levels) - position[k]) * 1e-3
            if color is not None:
                area = Polygon(
                    np.column_stack([np.r_[x, x[::-1]], np.r_[crest, np.full(x.size, base)]]),
                    closed=True,
                    facecolor=to_rgba(color),
                    edgecolor="none",
                    linewidth=0,
                    zorder=order,
                )
                area.set_snap(False)
                area.seuratplot_polygon = True
                ax.add_patch(area)
            (line,) = ax.plot(
                x,
                crest,
                color="black",
                linewidth=line_width(0.5),
                solid_joinstyle="round",
                solid_capstyle="butt",
                zorder=order + 5e-4,
                antialiased=True,
            )
            line.set_snap(False)
            table.append(pd.DataFrame({"group": position[k], "x": x, "density": dens, "ymin": base, "ymax": crest}))
    node.data = pd.concat(table[::-1], ignore_index=True) if table else None

    n = len(levels)
    set_discrete_axis(ax, "y", levels)
    pad = 0.01 * (n - 1) if n > 1 else 0.5
    ax.set_ylim(1 - pad, max(n + pad, top))
    ax.set_xlim(start, stop if cap is None else cap)
    if log:
        # Seurat's log scale replaces the unexpanded one, so the default five percent comes back.
        lo, hi = expand_limits(start, stop) if cap is None else (start, cap)
        ax.set_xlim(lo, hi)
        breaks = log_breaks(10.0**lo, 10.0**hi)
        shown = [b for b in breaks if lo <= math.log10(b) <= hi]
        ax.xaxis.set_major_locator(mticker.FixedLocator(np.log10(shown)))
        ax.xaxis.set_major_formatter(mticker.FixedFormatter(format_numbers(shown)))
    ax.set_title(prep.feature)
    ax.set_xlabel(prep.axis_label or "")
    ax.set_ylabel("Identity")
    node.title_hjust = 0.0
    keys = [
        Key(prep.fill_labels[lv], "black", fill=prep.fill_colors[lv], kind="rect", linewidth=0.5)
        for lv in prep.fill_labels
        if lv in prep.fill_colors
    ]
    node.guides = [Legend(keys)] if keys else []
    return fig
