"""Reanalyse two published perovskite sources. Use --fetch or the two local files."""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
import struct
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
import zlib


ARCHIVE = 'Periodic polar vortices in BaTiO3-SrTiO3 superlattices monolithically grown on silicon.zip'
ZENODO = 'https://zenodo.org/records/21885835/files/' + urllib.parse.quote(ARCHIVE) + '?download=1'
WORKBOOK = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13013725.1/41467_2026_69440_MOESM6_ESM.xlsx'
MAP_SHA = 'c01a837f97fca296425451237cf4fe448e75e08a703ae4ea8a7e02e5c9ba57f8'
BOOK_SHA = '01cffcde653df0b0d9c14e6234513f18f04628d56e049aef1f236000c8015677'


def retrieve_sources():
    # Version 1 central directory gives the local header at 197070104 and 258910 compressed bytes.
    first, last = 197070104, 197329500
    req = urllib.request.Request(ZENODO, headers={'Range': f'bytes={first}-{last}'})
    with urllib.request.urlopen(req, timeout=60) as response:
        if response.status != 206 or not response.headers.get('Content-Range','').startswith(f'bytes {first}-{last}/'):
            raise RuntimeError('Expected a partial archive response; use the local text file instead.')
        block = response.read(last-first+1)
    header = struct.unpack_from('<4s5H3I2H', block)
    if header[0] != b'PK\x03\x04' or header[3] != 8:
        raise ValueError('Unexpected ZIP member')
    name = block[30:30+header[9]].decode()
    if not name.endswith('/Data_Fig_1/Data_Fig_1e.txt'):
        raise ValueError('Unexpected source filename')
    start = 30+header[9]+header[10]
    array = zlib.decompress(block[start:start+258910], -15)
    with urllib.request.urlopen(WORKBOOK, timeout=60) as response:
        book = response.read(400000)
    return array, book


def check_hash(data, expected):
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f'Unexpected SHA-256 {digest}')


def reciprocal_map(data):
    check_hash(data, MAP_SHA)
    table = {}
    for row in csv.DictReader(io.StringIO(data.decode())):
        table[float(row['qx']), float(row['qz'])] = float(row['Intensity'])
    xs, zs = (sorted({pt[i] for pt in table}) for i in (0,1))
    assert len(table) == len(xs)*len(zs) == 43940
    print(f'Hevelke Fig. 1e: {len(xs)} x {len(zs)} measured reciprocal-space grid points.')

    def peaks(z0, half_width, inner, outer):
        zwin = [z for z in zs if abs(z-z0)<half_width]
        positions = []
        for sign in (-1, 1):
            wing = [x for x in xs if inner<=sign*x<=outer]
            intensity = [sum(table[x,z] for z in zwin)/len(zwin) for x in wing]
            left, right = wing[0], wing[-1]
            residual = [y-intensity[0]-(intensity[-1]-intensity[0])*(x-left)/(right-left)
                        for x,y in zip(wing,intensity)]
            best = max(range(len(wing)), key=residual.__getitem__)
            assert 0<best<len(wing)-1 and residual[best]>0
            positions.append(wing[best])
        return positions, (4*math.pi/10)/(positions[1]-positions[0])

    for z in (3.066, 3.160):
        pos, spacing = peaks(z, .010, .077, .120)
        print(f'  qz={z:.3f}: satellites at {pos[0]:.5f}, {pos[1]:.5f} A^-1; period {spacing:.4f} nm.')
    periods = [peaks(z, hw, lo, hi)[1] for z in (3.066,3.160)
               for hw in (.006,.010,.014) for lo,hi in ((.073,.123),(.077,.120),(.080,.115))]
    print(f'  18 window choices: period {min(periods):.4f} to {max(periods):.4f} nm.')


def extract_sheet(archive, strings, number):
    root = ET.fromstring(archive.read(f'xl/worksheets/sheet{number}.xml'))
    result = []
    for row in root.findall('.//{*}row'):
        vals = {}
        for cell in row.findall('{*}c'):
            node = cell.find('{*}v')
            if node is None:
                continue
            col = ''.join(c for c in cell.attrib['r'] if c.isalpha())
            vals[col] = strings[int(node.text)] if cell.get('t')=='s' else float(node.text)
        result.append(vals)
    return result


def biased_scattering(data):
    check_hash(data, BOOK_SHA)
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        strings = [''.join(n.itertext()) for n in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        scattering = extract_sheet(book, strings, 3)
        charging = extract_sheet(book, strings, 2)
    assert scattering[2]['M']=='Satellite along y' and scattering[2]['O']=='Satellite along x'
    assert [scattering[3][k] for k in 'MNOP'] == ['On','Off','On','Off']
    experiment = [r for r in scattering[4:] if 'J' in r]
    assert [r['J'] for r in experiment] == list(range(0,101,10))
    print('Wang Fig. 3g: field history E, lateral satellite relative-intensity change (%)')
    print('  E (kV/cm)      y on       y off       x on       x off')
    for row in experiment:
        if row['J'] in (0,40,50,100):
            print(f"  {row['J']:9.0f}" + ''.join(f"{100*row[k]:11.3f}" for k in 'MNOP'))
    last = experiment[-1]
    print(f"  off/on contrast retained at 100 kV/cm: y {last['N']/last['M']:.4f}, "
          f"x {last['P']/last['O']:.4f}.")
    loop = [r for r in charging[3:] if 'A' in r and 'B' in r]
    assert charging[1]['A']=='n = 12'
    print(f"  Fig. 2a n=12, {len(loop)} electrical samples; "
          f"applied E from {min(r['A'] for r in loop):.3f} to {max(r['A'] for r in loop):.3f} kV/cm, "
          f"line charge from {min(r['B'] for r in loop):.4f} to {max(r['B'] for r in loop):.4f} nC/cm.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true',help='Read the two versioned public sources into memory.')
    parser.add_argument('--map',type=Path,help='Hevelke Data_Fig_1e.txt, extracted unchanged.')
    parser.add_argument('--workbook',type=Path,help='Wang Source Data workbook, MOESM6.')
    args = parser.parse_args()
    if args.fetch and not (args.map or args.workbook):
        array, book = retrieve_sources()
    elif not args.fetch and args.map and args.workbook:
        array, book = args.map.read_bytes(), args.workbook.read_bytes()
    else:
        parser.error('Choose --fetch or supply both --map and --workbook.')
    reciprocal_map(array)
    biased_scattering(book)


if __name__ == '__main__':
    main()
