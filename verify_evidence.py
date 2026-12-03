"""Recalculate two published perovskite data sets from their figure coordinates."""

import argparse
import hashlib
import io
import itertools
import math
from pathlib import Path
import re
import statistics
import zlib
import zipfile
import xml.etree.ElementTree as ET


# Main Fig. 2c of the Zubko et al. accepted manuscript, page 15. Pixel centres
# of N/epsilon in the assembled 885 x 1167 image at n_STO=4,7,10.
PST_POINTS = {200: (420, 404, 386), 350: (431, 396.5, 363),
              400: (426, 380.5, 341), 450: (414, 357.5, 315)}
# Main Fig. 2e. Approximate temperatures, horizontal pixel and vertical
# extent of the published blue uncertainty band for the fitted inverse epsilon.
PTO_BANDS = [(600, 797, 1008, 1085), (625, 814, 998, 1079),
             (650, 830, 973, 1057)]
# Yuan et al. supplement, S7b,c (14 V, 10 kHz). X coordinate of zero bias,
# zero-P coordinate, median upper/lower ink, and envelope of branch separations.
HYSTERESIS = [('trilayer', 3028, 647.5, (515, 762.5, 237, 257)),
              ('superlattice', 1683, 1999.5, (1842, 2138.5, 289, 305))]


# Graf et al., publisher's source worksheet for Fig. 3. Each row has reported
# strain (%), P_x, mean absolute P_z, chi_zz, epsilon0/epsilon_FE, and A_DE.
GRAF = [(7, 'MULTI-OOP', (0.3, 0.00116926, 0.2315901184, 177.1633, -0.01416533, 2.261871)),
        (8, 'MONO-IP', (0.3, 0.26573721, 0.0549629705, 742.9, -0.02800243, 11.4155)),
        (11, 'MONO-IP', (0.5, 0.198679869401, 0.002985375859375, 522.3276, -0.02394027, 7.264303))]


# Direct summaries of zero-field local dipole vectors in Fig. 5 at +0.4%.
# count, mean |P_z|, max |P_z|, max in-plane range of P_z, min and max |P|.
VECTOR_SUMMARIES = {
    '5a': (384, 0.21623368997395834, 0.57561355, 1.15007135, 0.17834314527513917, 0.6696252576707775),
    '5b': (96, 0.009544375104166667, 0.01056805, 0.00005680, 0.1836900082328119, 0.6186085938192584),
}


def check_graf_vectors(data):
    groups = {}
    for line in data.decode().splitlines():
        if line.lstrip('# ').startswith('Fig. '):
            tag = line.split()[-1]
            groups[tag] = []
        elif line[:1].isdigit():
            groups[tag].append([float(v) for v in line.split()])
    for tag, rows in groups.items():
        abs_z = [abs(row[5]) for row in rows]
        norms = [math.sqrt(sum(v*v for v in row[3:6])) for row in rows]
        planes = [[r[5] for r in rows if r[2] == z] for z in range(6)]
        measurements = (len(rows), statistics.fmean(abs_z), max(abs_z),
                        max(max(p) - min(p) for p in planes), min(norms), max(norms))
        for value, expected in zip(measurements, VECTOR_SUMMARIES[tag]):
            assert math.isclose(value, expected, abs_tol=5e-9), (tag, value, expected)


def check_graf(data):
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        root = ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
        strings = ET.fromstring(book.read('xl/sharedStrings.xml'))
        records = [''.join(entry.itertext()) for entry in strings]
        for row, name, values in GRAF:
            record = root.find(f'.//{{*}}row[@r="{row}"]')
            cells = {c.attrib['r']: c.findtext('{*}v') for c in record}
            assert records[int(cells[f'K{row}'])] == name
            for col, expected in zip(('C', 'D', 'E', 'G', 'H', 'J'), values):
                assert math.isclose(float(cells[f'{col}{row}']), expected, rel_tol=1e-10)


def load_checked(path, expected):
    pdf = path.read_bytes()
    if hashlib.sha256(pdf).hexdigest() != expected:
        raise ValueError(f'Original PDF fingerprint mismatch: {path}')
    return pdf


def get_yuan_loop(pdf, center_x, zero_y):
    # The PDF version above has a single, losslessly compressed RGB raster for S7.
    header = re.search(rb'\b44 0 obj\s*<<(.*?)>>\s*stream\r?\n', pdf, re.DOTALL)
    length = int(re.search(rb'/Length\s+(\d+)', header[1])[1])
    data = zlib.decompress(pdf[header.end():header.end() + length])
    assert len(data) == 4500 * 2739 * 3
    min_gap, max_gap = math.inf, 0
    for x in range(center_x - 10, center_x + 11):
        upper, lower = [], []
        for y in range(int(zero_y) - 230, int(zero_y) + 230):
            index = 3 * (4500 * y + x)
            if data[index:index+3] == bytes((155, 147, 205)):
                (upper if y < zero_y else lower).append(y)
        min_gap = min(min_gap, min(lower) - max(upper))
        max_gap = max(max_gap, max(lower) - min(upper))
        if x == center_x:
            y1, y2 = statistics.median(upper), statistics.median(lower)
    return y1, y2, min_gap, max_gap


def check_zubko_bands(pdf):
    # Optional original-image check. Each source JPEG strip has a fixed height
    # of 73 pixels except the last. No PDF rendering or rescaling is involved.
    from PIL import Image
    page = Image.new('RGB', (885, 1167))
    offset = 0
    for number in range(59, 90, 2):
        obj = re.search(rb'\n' + str(number).encode() + rb' 0 obj\s*<<(.*?)>>\s*stream\r?\n', pdf, re.DOTALL)
        start = obj.end()
        stop = pdf.index(b'\xff\xd9', start) + 2
        with Image.open(io.BytesIO(pdf[start:stop])) as img:
            page.paste(img, (0, offset))
            offset += img.height
    assert offset == 1167
    for _, x, low, high in PTO_BANDS:
        blue = []
        for y in range(900, 1100):
            r, _, b = page.getpixel((x, y))
            if b - r > 28 and 90 < r < 195:
                blue.append(y)
        assert (min(blue), max(blue)) == (low, high)


def series_fit(pixels):
    # The frame calibration in 2c is zero at 466.5 px, +0.050 at 291.5 px.
    y = [(466.5 - p) * 0.05 / 175 for p in pixels]
    slope = (y[-1] - y[0]) / 6
    intercept = statistics.fmean(y) - 7 * slope
    return 1 / slope, intercept / 14


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--zubko-pdf', type=Path, help='UCL accepted MS, optional band check with Pillow')
    parser.add_argument('--yuan-pdf', type=Path, help='published Figshare supplement, optional pixel check')
    parser.add_argument('--graf-xlsx', type=Path, help='publisher source worksheet, Fig. 3')
    parser.add_argument('--graf-vectors', type=Path, help='publisher local dipoles for Fig. 5')
    args = parser.parse_args()
    if args.graf_vectors:
        check_graf_vectors(load_checked(args.graf_vectors, 'b83798c29dc200573c8573235faeda857a42dc4ce426abac2501167eb017cbdb'))
    if args.graf_xlsx:
        check_graf(load_checked(args.graf_xlsx, '4ffe839c73a6039368627b18b1e50c656a17e6766b4d5ed7b32d3e4612a7fb02'))
    if args.zubko_pdf:
        check_zubko_bands(load_checked(args.zubko_pdf, '10ec1407d09ad872f91055b558192415a2fde499553e81e89c7405581f33de74'))
    yuan = None
    if args.yuan_pdf:
        yuan = load_checked(args.yuan_pdf, 'f777932e83df56f246843a82f2f7b9d6896bb02399814093eb90858d5dfb7b9c')

    print('Zubko Figure 2c: T/K, epsilon_STO, 1000/epsilon_PST, +/-3 pixel sensitivity')
    for temperature, pixels in PST_POINTS.items():
        dielectric, stiffness = series_fit(pixels)
        values = [series_fit([v + d for v, d in zip(pixels, moves)])[1]
                  for moves in itertools.product((-3, 3), repeat=3)]
        print(f'{temperature:3} {dielectric:7.2f} {1000*stiffness:7.3f} [{1000*min(values):.3f}, {1000*max(values):.3f}]')

    print('\nZubko Figure 2e: T/K, midpoint and signed limits of 1000/epsilon_PTO')
    for temperature, _, top, bottom in PTO_BANDS:
        low, high = (853.5 - bottom) / 126.5, (853.5 - top) / 126.5
        print(f'{temperature:3} {(low+high)/2:7.3f} [{low:.3f}, {high:.3f}]')

    print('\nYuan S7: zero-bias separation and ink envelope, microcoulomb/cm^2')
    for sample, x, zero_y, coordinates in HYSTERESIS:
        if yuan:
            assert get_yuan_loop(yuan, x, zero_y) == coordinates
        upper, lower, min_gap, max_gap = coordinates
        scale = 50 / 944  # +25 to -25 microcoulomb/cm^2 in both panels
        print(f'{sample:13} {(lower-upper)*scale:6.2f} [{min_gap*scale:.2f}, {max_gap*scale:.2f}]')

    print('\nGraf 3/3 atomistic model: strain/%, phase, mean |Pz|, Axial FE gain, DE gain')
    for _, phase, (strain, _, abs_pz, chi, inverse, de_gain) in GRAF:
        fe_gain = 0.5 * (1 + chi) * inverse
        assert abs(1 - fe_gain - de_gain) < 0.0001
        print(f'{strain:.1f} {phase:9} {abs_pz:.5f} {fe_gain:.5f} {de_gain:.5f}')

    print('\nGraf 3/3 at 0.4%: Fig., cells, mean |Pz|, max |Pz|, largest planar Pz range, |P| range')
    for tag, (count, avg, peak, spread, low, high) in VECTOR_SUMMARIES.items():
        print(f'{tag} {count} {avg:.6f} {peak:.6f} {spread:.8f} [{low:.6f}, {high:.6f}]')

    print('\nIdeal equal-amplitude coherent SHG example: I/I_ref, positive domain fraction')
    for intensity in (0.31, 0.11):
        fraction = (1 + math.sqrt(intensity)) / 2
        assert math.isclose((2 * fraction - 1)**2, intensity)
        print(f'{intensity:.2f} {fraction:.4f}')


if __name__ == '__main__':
    main()
