"""Digitize the published 393 K two-time XPCS map in Zhang et al., Fig. 3(a).

Run: python verify_fluctuation_data.py manuscript.pdf
Source: https://link.aps.org/accepted/10.1103/PhysRevLett.118.097601
Requires pypdf and Pillow. No raw detector frames are contained in the PDF.
"""

from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from statistics import mean, median

from pypdf import PdfReader


EXPECTED_HASH = "bc75c5bed0d61d75980a0f3b97e113408d04fb4891a35b41917b363128f05e1b"


def extract_coefficients(image, origin_x, origin_y, tick_width, half_bin):
    # The published vertical colorbar runs from 1 at the top to 0 at the bottom.
    palette = [image.getpixel((398, y)) for y in range(24, 316)]

    @lru_cache(maxsize=None)
    def coefficient(color):
        distances = [
            sum((observed - expected) ** 2 for observed, expected in zip(color, entry))
            for entry in palette
        ]
        best = min(distances)
        if best > 20**2:
            return None
        indices = [i for i, d in enumerate(distances) if d == best]
        return 1 - median(indices) / (len(palette) - 1)

    # The upper triangle avoids the lag-time illustration in the lower triangle.
    lags = (1000, 3000, 5000)
    pixels = {lag: [] for lag in lags}
    for y in range(28, 298):
        for x in range(94, 374):
            lag_seconds = ((origin_y - y) - (x - origin_x)) * 2000 / tick_width
            for lag in lags:
                if abs(lag_seconds - lag) <= half_bin:
                    value = coefficient(image.getpixel((x, y)))
                    if value is not None:
                        pixels[lag].append(value)
    return {lag: (len(values), mean(values)) for lag, values in pixels.items()}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    path = parser.parse_args().pdf
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != EXPECTED_HASH:
        raise ValueError(f"Different manuscript rendering. Check registration. SHA-256 {digest}")
    fig = PdfReader(path).pages[14].images[0].image.convert("RGB")
    assert fig.size == (478, 698)
    print(f"Accepted-manuscript SHA-256 {digest}")
    print(f"Published Fig. 3(a) from page 15, image {fig.width} x {fig.height} px")
    central = extract_coefficients(fig, 85, 316, 94, 125)
    # Check plausible one-pixel tick registration changes and lag widths.
    variants = [
        extract_coefficients(fig, x, y, dx, width)
        for x, y, dx in ((84, 315, 93), (85, 316, 94), (86, 317, 95))
        for width in (100, 150)
    ]
    for lag, (count, estimate) in central.items():
        estimates = [trial[lag][1] for trial in variants] + [estimate]
        print(f"lag {lag:4d} s: coefficient {estimate:.4f}, raster pixels {count}, "
              f"registration/bin variants [{min(estimates):.4f}, {max(estimates):.4f}]")
    assert all(trial[1000][1] > trial[3000][1] > trial[5000][1]
               for trial in variants + [central])
    print("All digitizations preserve decay. Pixels are not independent samples.")


if __name__ == "__main__":
    main()
