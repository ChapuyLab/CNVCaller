#!/usr/bin/env python3
"""Vertically combine the 2D purity/ploidy grid-search plot (top) and calibrated genome plot (bottom)."""

from __future__ import annotations

import argparse
from pathlib import Path

from PIL import Image, ImageDraw


def _load_rgb(path: Path) -> Image.Image:
    """Load an image and composite any alpha channel onto a clean white background."""
    with Image.open(path) as im:
        if im.mode in ("RGBA", "LA") or (im.mode == "P" and "transparency" in im.info):
            rgba = im.convert("RGBA")
            bg = Image.new("RGB", rgba.size, (255, 255, 255))
            bg.paste(rgba, mask=rgba.split()[3])
            return bg
        return im.convert("RGB")


def _resize_to_width(im: Image.Image, target_w: int) -> Image.Image:
    if im.width == target_w:
        return im
    target_h = max(1, int(round(im.height * (target_w / float(im.width)))))
    resample = getattr(Image, "Resampling", Image).LANCZOS
    return im.resize((target_w, target_h), resample=resample)


def combine_vertical(
    top_path: str | Path,
    bottom_path: str | Path,
    out_path: str | Path,
    padding: int = 24,
    divider_gap: int = 28,
) -> None:
    """Stack `top_path` above `bottom_path` at matched width with a subtle horizontal divider."""
    top_im = _load_rgb(Path(top_path))
    bot_im = _load_rgb(Path(bottom_path))

    target_w = max(top_im.width, bot_im.width)
    top_im = _resize_to_width(top_im, target_w)
    bot_im = _resize_to_width(bot_im, target_w)

    canvas_w = target_w + 2 * padding
    canvas_h = top_im.height + bot_im.height + divider_gap + 2 * padding
    canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))

    y_top = padding
    canvas.paste(top_im, (padding, y_top))

    # Subtle separator line between top (2D grid search) and bottom (calibrated genome plot)
    y_line = y_top + top_im.height + divider_gap // 2
    draw = ImageDraw.Draw(canvas)
    draw.line(
        [(padding + int(0.03 * target_w), y_line), (padding + int(0.97 * target_w), y_line)],
        fill=(203, 213, 225),
        width=2,
    )

    y_bot = y_top + top_im.height + divider_gap
    canvas.paste(bot_im, (padding, y_bot))

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_file, format="PNG", optimize=True)
    print(f"Combined summary plot saved: {out_file} ({canvas_w}x{canvas_h} px)")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Attach 2D grid-search PNG (top) and calibrated genome PNG (bottom) into one summary PNG."
    )
    parser.add_argument("--top", required=True, help="Top PNG path (2D grid-search plot)")
    parser.add_argument("--bottom", required=True, help="Bottom PNG path (calibrated genome plot)")
    parser.add_argument("--out", required=True, help="Output combined summary PNG path")
    args = parser.parse_args()
    combine_vertical(args.top, args.bottom, args.out)


if __name__ == "__main__":
    main()
