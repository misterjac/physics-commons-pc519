"""Read the embedded figures in Cai et al., ACS Nano Letters 2026, SI (optional PDF)."""

import argparse
import csv
import hashlib
import io
import itertools
from pathlib import Path
import statistics
import zipfile


DIGEST = 'ddce508adcb31f3612087620c93a601bf8ab568646cbbb00b90609f6dcd45ee7'
# (minimum, median, maximum) coordinate of the colored trace in each small band.
READINGS = {
    '140 ns at -1': (1035, 1040, 1049), '120 ns at -1': (1134, 1144, 1151),
    '140 ns at -6': (1295, 1303, 1312), '120 ns at -6': (1231, 1240, 1247),
    'DE 10k': (348, 353, 358), 'DE 100k': (352, 357, 362),
    'stack 10k': (320, 326, 331), 'stack 100k': (348, 353.5, 359),
    'S3e endpoint': (952, 956, 959), 'S3c bottom': 341,
}


def measure(image, box, color, axis):
    pixels = image.load()
    hits = []
    x0, x1, y0, y1 = box
    for x, y in itertools.product(range(x0, x1), range(y0, y1)):
        r, g, b = pixels[x, y]
        if color == 'red':
            selected = r-g > 45 and r-b > 45
        elif color == 'blue':
            selected = b-r > 45 and b-g > 8
        elif color == 'dark blue':
            selected = b-r > 35 and b-g > 5
        elif color == 'light blue':
            selected = b-r > 30 and b-g > 8
        else:
            selected = max(r,g,b)-min(r,g,b) > 28
        if selected:
            hits.append(x if axis == 'x' else y)
    return min(hits), statistics.median(hits), max(hits)


def extract(path):
    from pypdf import PdfReader
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    doc = PdfReader(path)
    s3 = doc.pages[11].images[0].image.convert('RGB')
    s7 = doc.pages[15].images[0].image.convert('RGB')
    assert s3.size == (1429, 1099) and s7.size == (1429, 608)
    got = {}
    for name, row in [('-1', 735), ('-6', 882)]:
        for pulse, color in [('140 ns', 'red'), ('120 ns', 'blue')]:
            got[f'{pulse} at {name}'] = measure(s3, (1021,1358,row-4,row+5), color, 'x')
    for key, x, y0, y1, color in [('DE 10k',356,320,382,'dark blue'), ('DE 100k',572,320,382,'dark blue'),
                                  ('stack 10k',1024,250,379,'red'), ('stack 100k',1224,250,379,'red')]:
        got[key] = measure(s7, (x-3,x+4,y0,y1), color, 'y')
    got['S3c bottom'] = measure(s3, (1025,1351,270,381), 'any', 'y')[2]
    got['S3e endpoint'] = measure(s3, (555,560,930,990), 'light blue', 'y')
    assert got == READINGS, (got, READINGS)


def field(px):
    return (px-1207.5) * 0.4/(1358-1057)


def voltage_secant(delta_e, delta_p):
    # Field in MV/cm, polarization in microcoulomb/cm^2. The signed constant interface charge cancels.
    return 4*delta_e/(delta_p + 0.088541878128*delta_e)


def check_hafnia(path):
    # The uncorrected gate capacitance trace is distinct from the paper's oxide-EOT extraction.
    capacitance_reference = 3.9 * 8.8541878128e-12 / (8e-10) * 100
    exceedances = [(-1.78,4.370098741319448), (-1.78,4.39596245659722),
                   (-1.755,4.355482855902777), (-1.73,4.34101345486111)]
    if path:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == 'fa3e5ef0cc3f80223477c6e2d0638c76f561ab4e98cfa6ea671b78b2dc37e67b'
        with zipfile.ZipFile(path) as archive:
            source = archive.read('Data_MainFig/Fig2f (Capacitance).csv').decode()
        rows = list(csv.reader(io.StringIO(source)))
        assert rows[0] == ['Voltage [V]', 'Capacitance [uF/cm2]'] and len(rows[1:]) == 178
        hits = [(round(float(v),3),float(c)) for v,c in rows[1:] if float(c) > capacitance_reference]
        assert hits == exceedances
    print('Cheema et al., original MOS trace: 8.0 A geometric SiO2 reference '
          f'{capacitance_reference:.5f} microF/cm^2; above threshold 4 of 178 samples')
    for voltage, measured in exceedances:
        critical_eot = 8*capacitance_reference/measured
        print(f'V={voltage:.3f}: C={measured:.5f} microF/cm^2, fractional excess '
              f'{100*(measured/capacitance_reference-1):.3f}%, reference crossover {critical_eot:.4f} A')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf', type=Path, help='ACS Figshare file 67149062')
    parser.add_argument('--hafnia-zip', type=Path, help='Zenodo 5797031 Data_MainFig.zip')
    args = parser.parse_args()
    if args.pdf:
        extract(args.pdf)
    print('Cai et al., SI Figure S3f: E at P=-1 and -6 (MV/cm); secant (V per microC/cm^2)')
    for pulse in ('120 ns', '140 ns'):
        a, b = READINGS[f'{pulse} at -1'], READINGS[f'{pulse} at -6']
        centered = voltage_secant(field(a[1])-field(b[1]), 5)
        extrema = [voltage_secant(field(x)-field(y), dp) for x,y,dp in itertools.product(
            (a[0]-2, a[2]+2), (b[0]-2, b[2]+2), (5-0.42, 5+0.42))]
        assert max(extrema) < 0
        print(f'{pulse}: E(-1)={field(a[1]):.4f}, E(-6)={field(b[1]):.4f}, slope={centered:.4f}, envelope=[{min(extrema):.4f}, {max(extrema):.4f}]')
    separation = 4*(field(READINGS['120 ns at -1'][1])-field(READINGS['140 ns at -1'][1]))
    print(f'At P=-1 the reconstructed 40 nm layer-voltage difference is {separation:.3f} V')

    q_abs = (READINGS['S3c bottom']-100)*100/(444-100)
    density = (READINGS['S3e endpoint'][1]-639)*12/(972-639)
    q_implied = 0.01 * 759 * density
    print(f'S3c whole-trace maximum |Q|={q_abs:.2f} pC; S3e near -10 V: {density:.2f} microC/cm^2, or {q_implied:.2f} pC with 759 um^2')
    print(f'Implied common normalization for these two extrema: {q_abs/(0.01*density):.1f} um^2')
    assert q_implied-2 > q_abs+2

    print('S7 separate 55 nm flake: kHz, eps_DE, eps_stack, C_stack/C_DE, inferred eps_FE')
    for key in ('10k', '100k'):
        de = 15 + (504-READINGS[f'DE {key}'][1])*20/(504-69)
        stack = 10 + (506-READINGS[f'stack {key}'][1])*20/(506-72)
        ratio = (20/75)*stack/de
        fe = 55/(75/stack - 20/de)
        assert 0 < ratio < 1 and fe > 0
        print(f'{key}: {de:.3f}, {stack:.3f}, {ratio:.4f}, {fe:.3f}')
    check_hafnia(args.hafnia_zip)


if __name__ == '__main__':
    main()
