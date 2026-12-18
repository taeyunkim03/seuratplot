"""Images inside PDF and SVG output keep their orientation and their cells.

The parity checks on PDF files compare text and layout only, so these tests
read the stored image back and compare it with what was drawn.
"""

from __future__ import annotations

import base64
import io
import re

import matplotlib as mpl
import numpy as np
import pytest
from PIL import Image
from test_api import make_adata

import seuratplot as srt
from seuratplot._ggplot import node_of

GENES = ["gene0", "gene1", "gene2"]


def pdf_images(raw: bytes) -> list[tuple[np.ndarray, float]]:
    """Every image of a PDF written without compression, as RGB, with the sign of its height on the page."""
    names = dict(re.findall(rb"/(I\d+) (\d+) 0 R", raw))
    out = []
    for head in re.finditer(rb"(\d+) 0 obj\s*<<[^<>]*/Subtype /Image[^<>]*>>\s*stream\r?\n", raw):
        text = head.group(0)
        if b"/DeviceGray" in text:
            continue  # a transparency mask, not a picture
        assert b"/Filter" not in text and b"/DeviceRGB" in text
        width = int(re.search(rb"/Width (\d+)", text).group(1))
        height = int(re.search(rb"/Height (\d+)", text).group(1))
        data = raw[head.end() : head.end() + width * height * 3]
        pixels = np.frombuffer(data, dtype=np.uint8).reshape(height, width, 3)
        name = next(k for k, v in names.items() if int(v) == int(head.group(1)))
        matrix = re.search(rb"([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+[-\d.]+\s+[-\d.]+\s+cm\s*/%s Do" % name, raw)
        out.append((pixels, float(matrix.group(4))))
    return out


def as_drawn(pixels: np.ndarray, height_sign: float) -> np.ndarray:
    """Rows from top to bottom as they appear on the page."""
    return pixels if height_sign > 0 else pixels[::-1]


@pytest.fixture()
def adata():
    return make_adata()


def save(fig, fmt: str) -> bytes:
    buf = io.BytesIO()
    with mpl.rc_context({"pdf.compression": 0}):
        fig.savefig(buf, format=fmt)
    return buf.getvalue()


def test_heatmap_image_in_pdf_is_the_right_way_up(adata):
    fig = srt.do_heatmap(adata, GENES, slot="data", figsize=(5, 3))
    layer = node_of(fig).layers[0]
    images = pdf_images(save(fig, "pdf"))
    heat = next(as_drawn(p, s) for p, s in images if p.shape[:2] == layer.image.shape[:2])
    assert np.array_equal(heat, layer.image[:, :, :3]), "every cell is stored, first gene on top"
    bar = next(as_drawn(p, s) for p, s in images if p.shape[:2] == layer.bar.shape[:2])
    assert np.array_equal(bar, layer.bar[:, :, :3])


def test_heatmap_image_in_svg_is_the_right_way_up(adata):
    fig = srt.do_heatmap(adata, GENES, slot="data", figsize=(5, 3))
    layer = node_of(fig).layers[0]
    svg = save(fig, "svg").decode()
    rows, cols = layer.image.shape[:2]
    tag = re.search(rf'<image xlink:href="data:image/png;base64,([^"]+)"[^>]*width="{cols}" height="{rows}"[^>]*>', svg)
    assert tag is not None, "the image is stored at its own size"
    scale_y = float(re.search(r"matrix\(([-\d.e]+) ([-\d.e]+) ([-\d.e]+) ([-\d.e]+)", tag.group(0)).group(4))
    stored = np.asarray(Image.open(io.BytesIO(base64.b64decode(tag.group(1)))).convert("RGB"))
    assert np.array_equal(as_drawn(stored, scale_y), layer.image[:, :, :3])
    assert "pixelated" in tag.group(0), "cells stay sharp when the page is enlarged"


def test_blend_key_in_pdf_is_the_right_way_up(adata):
    fig = srt.feature_plot(adata, ["gene0", "gene1"], blend=True, figsize=(12, 3.5))
    key = fig.axes[3].get_axes_locator().layers[0].image
    images = pdf_images(save(fig, "pdf"))
    stored = next(as_drawn(p, s) for p, s in images if p.shape[:2] == (10, 10))
    assert np.array_equal(stored, key[:, :, :3])
    # The cell for no expression of either feature is at the bottom left.
    assert tuple(stored[9, 0]) == tuple(key[9, 0, :3])


def test_point_raster_in_pdf_is_the_right_way_up(tmp_path):
    big = make_adata(3000)
    big.obsm["X_umap"][:, 1] = np.abs(big.obsm["X_umap"][:, 1]) + np.linspace(0, 4, big.n_obs)
    fig = srt.dim_plot(big, raster=True, figsize=(5, 4))
    fig.savefig(tmp_path / "raster.png", dpi=100)
    shown = np.asarray(Image.open(tmp_path / "raster.png").convert("L"))
    images = pdf_images(save(fig, "pdf"))
    pixels, sign = max(images, key=lambda item: item[0].shape[0] * item[0].shape[1])
    stored = as_drawn(pixels, sign).astype(float).mean(axis=2)
    # Compare where the ink is. The PNG and the stored raster must both have their points in
    # the same half of the panel.
    ink_png = np.where(shown < 250)
    ink_pdf = np.where(stored < 250)
    top_share_png = np.mean(ink_png[0] < shown.shape[0] / 2)
    top_share_pdf = np.mean(ink_pdf[0] < stored.shape[0] / 2)
    assert abs(top_share_png - top_share_pdf) < 0.2
