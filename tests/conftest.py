from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import pytest  # noqa: E402
from matplotlib import font_manager  # noqa: E402

import seuratplot as srt  # noqa: E402

DATA = Path(__file__).parent / "data"
PROFILES = sorted(p.name for p in DATA.iterdir() if (p / "versions.json").exists())


def _has_font(name: str) -> bool:
    try:
        font_manager.findfont(font_manager.FontProperties(family=name), fallback_to_default=False)
        return True
    except ValueError:
        return False


HAS_REFERENCE_FONT = _has_font("Liberation Sans")
needs_reference_font = pytest.mark.skipif(
    not HAS_REFERENCE_FONT, reason="The R references were rendered with Liberation Sans, which is not installed."
)
# The dot plot references hold numbers that went through expm1 and log1p of the C library on
# Linux. Another system's library can round one of them the other way, so comparisons down to
# the last bit, and the legend order that follows from it, only run on Linux.
needs_reference_libm = pytest.mark.skipif(
    not sys.platform.startswith("linux"), reason="Bit level references were made with the C math library of Linux."
)


@pytest.fixture(autouse=True)
def _reset():
    srt.set_profile(seurat="5.5.1", ggplot2="4.0.5", r="4.5.3", rlang="1.3.0", arch="x86_64", ggrepel="0.9.8")
    srt.set_font("Liberation Sans" if HAS_REFERENCE_FONT else "DejaVu Sans")
    srt.set_text_rendering("r")
    yield
    plt.close("all")


@pytest.fixture(scope="session")
def small_objects():
    from cases import load_small

    return {name: load_small(DATA / name / "object") for name in PROFILES}


def profile_versions(name: str) -> dict:
    return json.load(open(DATA / name / "versions.json"))


def use_profile(name: str) -> dict:
    """Switch SeuratPlot to the versions a reference set was made with."""
    versions = profile_versions(name)
    srt.set_profile(
        seurat=versions["seurat"],
        ggplot2=versions["ggplot2"],
        r=versions["r_version"],
        rlang=versions["rlang"],
        arch="x86_64",
        ggrepel=versions.get("ggrepel", "0.9.8"),
    )
    return versions
