"""Place model and independent reference outputs side by side at the same exposure."""

import argparse
import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


def font(size, bold=False):
    names = [
        "Arial Bold.ttf" if bold else "Arial.ttf",
        "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf",
    ]
    for name in names:
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix")
    parser.add_argument("record", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    record = json.loads(args.record.read_text())
    w, h = record["width"], record["height"]
    panel = (2 * w, 2 * h)
    margin, gap = 24, 20
    width = 2 * panel[0] + gap + 2 * margin
    row1, row2 = 104, 104 + panel[1] + 44
    canvas = Image.new("RGB", (width, row2 + panel[1] + 52), "#171a1e")
    draw = ImageDraw.Draw(canvas)

    def label(x, y, text, size, color="#f0f2f4", bold=False):
        draw.text((x, y), text, fill=color, font=font(size, bold))

    label(
        margin,
        12,
        (
            "Aspect   /   Spatial RGB ceiling"
            if record["edits"].get("illumination") == "ceiling"
            else "Aspect   /   Studio room"
        ),
        26,
        bold=True,
    )
    label(margin, 55, "Whole-room research candidate" if "certificate" in record else "Physical lower bound", 18, bold=True)
    label(margin + panel[0] + gap, 55, "Independent path reference", 18, bold=True)
    for row, y, title in [
        (0, row1, "Direct and reflected"),
        (1, row2, "Reflected only"),
    ]:
        label(margin, y - 22, title, 14, "#c0c6ca")
        for col in range(2):
            with Image.open(f"{args.prefix}-{2 * row + col}.ppm") as img:
                if img.size != (w, h):
                    raise ValueError("Image dimensions differ from the measurement")
                canvas.paste(
                    img.resize(panel, Image.Resampling.NEAREST),
                    (margin + col * (panel[0] + gap), y),
                )
    label(
        margin,
        row2 + panel[1] + 13,
        f"{w} × {h} camera positions  ·  {record['paths']:,} paths per reference pixel  ·  Identical exposure and tone mapping",
        15,
        "#c0c6ca",
    )
    canvas.save(args.output)
