"""Version profiles.

Seurat and ggplot2 changed a handful of plotting defaults over time. A profile
names one Seurat version and one ggplot2 version, and every default that
depends on either is derived here so the plotting code never checks versions
itself.
"""

from __future__ import annotations

import platform
from dataclasses import dataclass

_PINNED_STROKE = 0.600075815011372


def _parse(version: str | tuple[int, ...]) -> tuple[int, ...]:
    if isinstance(version, tuple):
        return version
    parts = []
    for piece in str(version).split("."):
        digits = "".join(ch for ch in piece if ch.isdigit())
        parts.append(int(digits) if digits else 0)
    while len(parts) < 3:
        parts.append(0)
    return tuple(parts[:3])


def _machine_arch() -> str:
    """The kind of CPU this Python runs on, in the two classes that matter for R's arithmetic."""
    return "arm64" if platform.machine().lower() in ("arm64", "aarch64") else "x86_64"


@dataclass(frozen=True)
class Profile:
    """Plotting defaults of one Seurat and ggplot2 version pair."""

    seurat: tuple[int, ...] = (5, 5, 1)
    ggplot2: tuple[int, ...] = (4, 0, 5)
    r: tuple[int, ...] = (4, 5, 3)
    rlang: tuple[int, ...] = (1, 3, 0)
    arch: str = "x86_64"
    ggrepel: tuple[int, ...] = (0, 9, 8)

    @property
    def long_double(self) -> bool:
        """R adds up ``sum`` and ``mean`` in 80 bit extended precision on Intel and AMD processors.

        On Apple Silicon R has no extended precision and adds in plain doubles. The two can
        differ in the last bit, which is enough to change the order of two legends.
        """
        return self.arch != "arm64"

    @property
    def density_old_coords(self) -> bool:
        """R before 4.4.0 laid out the kernel grid of ``density`` slightly differently."""
        return self.r < (4, 4, 0)

    @property
    def hash_walker(self) -> bool:
        """rlang 1.3.0 changed its hash, which ggplot2 uses to order legends."""
        return self.rlang >= (1, 3, 0)

    @property
    def gg4(self) -> bool:
        """ggplot2 4.0 and later scale default geom sizes with the theme's base size."""
        return self.ggplot2 >= (4, 0, 0)

    def point_stroke(self, base_size: float = 14) -> float:
        """Default outline of a point when the plot does not set one."""
        return base_size / 22 if self.gg4 else 0.5

    def point_size(self, base_size: float = 14) -> float:
        """Default size of ``geom_point``."""
        return 1.5 * base_size / 11 if self.gg4 else 1.5

    def line_width(self, base_size: float = 14) -> float:
        """Default line width of outlines such as violins."""
        return base_size / 22 if self.gg4 else 0.5

    def dimplot_stroke(self, base_size: float = 14) -> float:
        """Point outline used by DimPlot and FeaturePlot."""
        if self.seurat >= (5, 2, 0):
            return _PINNED_STROKE
        return self.point_stroke(base_size)

    @property
    def dotplot_log1p(self) -> bool:
        """Whether DotPlot applies log1p to the averages before scaling."""
        return self.seurat >= (5, 0, 0)

    @property
    def jitter_seed_at_build(self) -> bool:
        """ggplot2 3.5 and later draw the seed of ``position_jitter`` when a plot is built.

        Earlier versions drew it when the plot was made. With several panels the newer way
        gives every panel its own seed, taken from R's random stream one after another.
        """
        return self.ggplot2 >= (3, 5, 0)

    @property
    def blank_ticks_take_room(self) -> bool:
        """Before ggplot2 4.0 an axis keeps the room of its ticks when the theme blanks them."""
        return not self.gg4

    @property
    def scale_by_sum_of_squares(self) -> bool:
        """Seurat 6 scales data from a gene's sum and sum of squares and multiplies by the
        inverse of the standard deviation. Earlier versions sum squared deviations and divide."""
        return self.seurat >= (6, 0, 0)

    @property
    def feature_bins_follow_colors(self) -> bool:
        """Seurat 4 bins a feature into as many groups as there are colours when more than two
        colours are given. Seurat 5 always makes two groups."""
        return self.seurat < (5, 0, 0)

    @property
    def dotplot_split_by_identity(self) -> bool:
        """Seurat 4 finds the split of a DotPlot row by stripping the active identity from its name."""
        return self.seurat < (5, 0, 0)

    @property
    def violin_fill_first(self) -> bool:
        """Since Seurat 5.4.0 split violins are numbered split by split instead of group by group.

        The numbering decides the drawing order and, for ``split.plot``, which half each violin takes.
        """
        return self.seurat >= (5, 4, 0)

    @property
    def repel_line_in_cm(self) -> bool:
        """ggrepel 0.9.7 began to measure the end of the line from a label to its point on the page.

        Before that it measured it in panel fractions, which made the gap depend on the
        direction of the line.
        """
        return self.ggrepel >= (0, 9, 7)

    @property
    def violin_raster_dpi(self) -> float:
        """Resolution of the image that violin points become above 100,000 cells.

        Seurat 5.3.0 gave ``VlnPlot`` a ``raster.dpi`` of 300. Before that the image had the
        default resolution of ggrastr, which is 72.27 dots per inch.
        """
        return 300.0 if self.seurat >= (5, 3, 0) else 72.27

    @property
    def ridge_uses_y_max(self) -> bool:
        """Seurat 6 applies ``y.max`` to a RidgePlot. Earlier versions ignore it."""
        return self.seurat >= (6, 0, 0)

    def reduction_key(self, name: str) -> str:
        """Axis title prefix Seurat gives a reduction, for example ``umap_``."""
        low = name.lower()
        if low == "pca":
            return "PC_"
        if low == "tsne":
            return "tSNE_"
        if low == "umap":
            return "umap_" if self.seurat >= (5, 0, 0) else "UMAP_"
        return name if name.endswith("_") else name + "_"

    @property
    def label(self) -> str:
        """Short text naming the profile."""
        return "Seurat {} with ggplot2 {}".format(".".join(map(str, self.seurat)), ".".join(map(str, self.ggplot2)))


_current = Profile(arch=_machine_arch())


def set_profile(
    seurat: str | None = None,
    ggplot2: str | None = None,
    r: str | None = None,
    rlang: str | None = None,
    arch: str | None = None,
    ggrepel: str | None = None,
) -> Profile:
    """Choose which Seurat and ggplot2 versions the plots should match.

    Parameters
    ----------
    seurat
        Seurat version such as ``"5.5.1"`` or ``"4.4.0"``. ``None`` keeps the current one.
    ggplot2
        ggplot2 version such as ``"4.0.5"`` or ``"3.5.2"``. ``None`` keeps the current one.
    r
        R version such as ``"4.5.3"``. It only matters for the density curves of
        violin and ridge plots, which changed by about a tenth of a percent in R 4.4.0.
    rlang
        Version of the rlang package. ggplot2 orders the legends of a plot by a hash
        that rlang changed in 1.3.0, so the two legends of a dot plot can swap places
        between rlang versions.
    arch
        The kind of processor R ran on, ``"x86_64"`` for Intel and AMD or ``"arm64"`` for
        Apple Silicon. R adds numbers with more digits on Intel and AMD, and the last bit of
        an average decides the order of two legends. The default is the processor of this
        machine. Set it when the R figures you compare with were made on another kind of machine.
    ggrepel
        Version of the ggrepel package, which places labels for ``repel=True``. It only
        matters for the short lines from labels to their points, which changed in 0.9.7.

    Returns
    -------
    The profile now in use.
    """
    global _current
    if arch is not None and arch not in ("x86_64", "arm64"):
        raise ValueError('arch must be "x86_64" or "arm64".')
    _current = Profile(
        seurat=_parse(seurat) if seurat is not None else _current.seurat,
        ggplot2=_parse(ggplot2) if ggplot2 is not None else _current.ggplot2,
        r=_parse(r) if r is not None else _current.r,
        rlang=_parse(rlang) if rlang is not None else _current.rlang,
        arch=arch if arch is not None else _current.arch,
        ggrepel=_parse(ggrepel) if ggrepel is not None else _current.ggrepel,
    )
    return _current


def get_profile() -> Profile:
    """Return the profile in use."""
    return _current
