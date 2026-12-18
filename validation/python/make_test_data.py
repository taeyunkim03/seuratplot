"""Turn an R reference directory into the compact files the test suite reads.

Usage: python make_test_data.py <r_small_reference_dir> <tests/data/profile_dir>
"""

from __future__ import annotations

import json
import shutil
import sys
from dataclasses import asdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))

from parity import parse_pdf, parse_svg, raster_panel  # noqa: E402


def main(src: str, dst: str) -> None:
    src_dir, dst_dir = Path(src), Path(dst)
    (dst_dir / "expected").mkdir(parents=True, exist_ok=True)
    if (dst_dir / "object").exists():
        shutil.rmtree(dst_dir / "object")
    shutil.copytree(src_dir / "object", dst_dir / "object")
    shutil.copy(src_dir / "versions.json", dst_dir / "versions.json")
    for svg in sorted(src_dir.glob("*.svg")):
        name = svg.stem
        ref = parse_svg(svg)
        info = json.load(open(src_dir / f"{name}.json"))
        out = {
            "width": info["width"],
            "height": info["height"],
            "res": info["res"],
            "panel": ref["panel"],
            "raster_panel": raster_panel(info),
            "texts": [asdict(t) for t in ref["texts"]],
            "circles": [[round(v, 3) if isinstance(v, float) else v for v in c] for c in ref["circles"]],
            "polygons": [
                [[[round(float(x), 2), round(float(y), 2)] for x, y in verts], fill, width]
                for verts, fill, width in ref["polygons"]
            ],
            "boxes": [list(b) for b in ref["boxes"]],
            "guides": info.get("guides"),
        }
        pdf = src_dir / f"{name}.pdf"
        if pdf.exists() and info.get("gtable_pdf"):
            out["pdf_panel"] = raster_panel(info, "gtable_pdf")
            out["pdf_texts"] = [asdict(t) for t in parse_pdf(pdf)["texts"]]
        for extra in (f"{name}_calc.csv", f"{name}_calc.csv.gz", f"{name}_jitter.csv"):
            if (src_dir / extra).exists():
                shutil.copy(src_dir / extra, dst_dir / "expected" / extra)
        json.dump(out, open(dst_dir / "expected" / f"{name}.json", "w"), separators=(",", ":"))
        shutil.copy(src_dir / f"{name}.png", dst_dir / "expected" / f"{name}.png")
    print(dst_dir, len(list((dst_dir / "expected").glob("*.json"))), "plots")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
