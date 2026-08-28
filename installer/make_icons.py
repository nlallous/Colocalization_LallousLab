#!/usr/bin/env python3
"""Generate the app icons (installer/icon.ico + icon.icns) with Pillow.

Two overlapping foci — green (GFP) and red (partner) — whose intersection
reads yellow: the colocalization this pipeline measures. Run at build time
(CI and local builds) so no binary icon blobs live in the repository.
"""

from __future__ import annotations

from pathlib import Path

from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
SIZE = 1024


def draw_icon() -> Image.Image:
    img = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)
    # Dark nucleus-like rounded field.
    margin = SIZE // 16
    draw.rounded_rectangle(
        [margin, margin, SIZE - margin, SIZE - margin],
        radius=SIZE // 5,
        fill=(24, 26, 34, 255),
        outline=(90, 96, 110, 255),
        width=SIZE // 64,
    )
    # Additive green + red foci; overlap drawn last as yellow.
    r = SIZE // 4
    green_c = (SIZE // 2 - r // 2 - SIZE // 24, SIZE // 2)
    red_c = (SIZE // 2 + r // 2 + SIZE // 24, SIZE // 2)
    green = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    ImageDraw.Draw(green).ellipse(
        [green_c[0] - r, green_c[1] - r, green_c[0] + r, green_c[1] + r],
        fill=(60, 220, 60, 235),
    )
    red = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    ImageDraw.Draw(red).ellipse(
        [red_c[0] - r, red_c[1] - r, red_c[0] + r, red_c[1] + r],
        fill=(235, 60, 60, 235),
    )
    img.alpha_composite(green)
    img.alpha_composite(red)
    overlap = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    odraw = ImageDraw.Draw(overlap)
    # The lens-shaped intersection approximated by clipping one circle to the other.
    mask_a = Image.new("L", (SIZE, SIZE), 0)
    ImageDraw.Draw(mask_a).ellipse(
        [green_c[0] - r, green_c[1] - r, green_c[0] + r, green_c[1] + r], fill=255
    )
    mask_b = Image.new("L", (SIZE, SIZE), 0)
    ImageDraw.Draw(mask_b).ellipse(
        [red_c[0] - r, red_c[1] - r, red_c[0] + r, red_c[1] + r], fill=255
    )
    from PIL import ImageChops

    lens = ImageChops.multiply(mask_a, mask_b)
    odraw.bitmap((0, 0), lens, fill=(250, 220, 70, 255))
    img.alpha_composite(overlap)
    return img


def main() -> None:
    img = draw_icon()
    ico_sizes = [(s, s) for s in (16, 24, 32, 48, 64, 128, 256)]
    img.save(HERE / "icon.ico", sizes=ico_sizes)
    img.save(HERE / "icon.icns")
    img.resize((256, 256)).save(HERE / "icon.png")
    print(f"wrote {HERE / 'icon.ico'}, {HERE / 'icon.icns'}, {HERE / 'icon.png'}")


if __name__ == "__main__":
    main()
