"""Set physical vector page sizes and verify the three figure formats."""
from pathlib import Path
import csv
import sys

import numpy as np
from PIL import Image

from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
with Path(sys.argv[1]).open() as handle:
    pages_mm = {row["figure"]: np.array([float(row["width_mm"]), float(row["height_mm"])])
                for row in csv.DictReader(handle)}

def exact_page(path, size_mm):
    # Cairo reports integer points; extend the page box without scaling the artwork.
    reader = PdfReader(path)
    page = reader.pages[0]
    width, height = size_mm * 72 / 25.4
    dx, dy = width - float(page.mediabox.width), height - float(page.mediabox.height)
    assert len(reader.pages) == 1 and max(abs(dx), abs(dy)) < 1.01
    page.add_transformation(Transformation().translate(dx / 2, dy / 2))
    page.mediabox = RectangleObject([0, 0, width, height])
    page.cropbox = RectangleObject([0, 0, width, height])
    writer = PdfWriter()
    writer.add_page(page)
    target = path.with_suffix(".pdf.tmp")
    with target.open("wb") as stream:
        writer.write(stream)
    target.replace(path)

with (RESULTS / "figure_manifest.csv").open() as handle:
    figures = list(csv.DictReader(handle))
expected = {ROOT / figure[fmt] for figure in figures for fmt in ("pdf", "png", "tiff")}
actual = {path for path in (ROOT / "figures").iterdir() if not path.name.startswith(".")}
assert actual == expected, "Figure files differ from the manifest"
for figure in figures:
    if figure["figure"] in pages_mm:
        exact_page(ROOT / figure["pdf"], pages_mm[figure["figure"]])
    with Image.open(ROOT / figure["png"]) as png, Image.open(ROOT / figure["tiff"]) as tiff:
        png_dpi = png.info.get("dpi", (0, 0))
        tiff_dpi = tiff.info.get("dpi", (0, 0))
        same_size = png.size == tiff.size
        same_pixels = same_size and np.array_equal(np.asarray(png.convert("RGB")), np.asarray(tiff.convert("RGB")))
        lzw = int(tiff.tag_v2[259]) == 5
        resolution_ok = all(abs(float(value) - 600) < .1 for value in (*png_dpi, *tiff_dpi))
        pages = PdfReader(ROOT / figure["pdf"]).pages
        assert len(pages) == 1
        page = pages[0]
        page_mm = np.array([float(page.mediabox.width), float(page.mediabox.height)]) * 25.4 / 72
        raster_mm = np.asarray(png.size) * 25.4 / 600
        assert np.max(np.abs(page_mm - raster_mm)) < 0.05, (figure["pdf"], page_mm, raster_mm)
        assert (page.extract_text() or "").strip(), f"No searchable vector text: {figure['pdf']}"
        assert same_pixels and lzw and resolution_ok, f"Image verification failed: Figure {figure['figure']}"
print(f"All {len(figures)} PNG/TIFF pairs have identical pixels, 600 dpi metadata and LZW TIFF compression.")
