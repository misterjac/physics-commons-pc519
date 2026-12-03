"""Reproduce the fixed-geometry 3/3 PBEsol electrostatic-potential readout.

prepare writes local QE inputs beside an existing pp/ directory holding the
four published PAW datasets. collect reads completed scf and pp outputs.
replay recalculates the reported voltages from the archived planar means.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import math
import re
import shutil

import numpy as np

LATERAL = 3.920
CELL = 3.940
PERIOD = 6 * CELL
RY_V = 13.60569312299
NAMES = ("Pb", "Sr", "Ti", "O")
UPF = {
    "Pb": ("Pb.pbesol-dn-kjpaw_psl.1.0.0.UPF", "ce08737dcd1d232c12d5ab619f6d503b4b383c51b14c38efd639246acc979dd5"),
    "Sr": ("Sr.pbesol-spn-kjpaw_psl.1.0.0.UPF", "a93f25e93fb97460641396255b83bc3fb1ce527c74ae3087c0c7d9172e1db769"),
    "Ti": ("Ti.pbesol-spn-kjpaw_psl.1.0.0.UPF", "50cca9582c997b4ecb195ba58013d508838af967c2bdd07435d46a45217ec296"),
    "O": ("O.pbesol-n-kjpaw_psl.1.0.0.UPF", "349b278ea8dc894e0adbe17aa07ba5c94ad4406a50d9505cdb4b1bc2f71be430"),
}
# Columns are central z (angstrom) and the inversion-odd DP normal mode
# component. The generation and translation convention are given in the note.
MODE = np.array([
    (-0.0158166741, +0.9136146484), (+1.9573051174, +0.6100923077),
    (+1.9632518212, -0.2492662828), (+1.9632518212, -0.2492662828),
    (-0.0215489680, -0.0680638911), (+3.9400000000, +1.0000000000),
    (+5.9226948826, +0.6100923077), (+5.9167481788, -0.2492662828),
    (+5.9167481788, -0.2492662828), (+3.9400000000, -0.1066958669),
    (+7.8958166741, +0.9136146484), (+9.8927599811, +0.6137028553),
    (+9.9065809854, -0.1527682952), (+9.9065809854, -0.1527682952),
    (+7.9015489680, -0.0680638911), (+11.8290601695, +0.7524877390),
    (+13.8035156289, +0.6997646481), (+13.7949372445, -0.0194076150),
    (+13.7949372445, -0.0194076150), (+11.8431181601, -0.0071394769),
    (+15.7600000000, +0.7399783821), (+17.7164843711, +0.6997646481),
    (+17.7250627555, -0.0194076150), (+17.7250627555, -0.0194076150),
    (+15.7600000000, +0.0565815731), (+19.6909398305, +0.7524877390),
    (+21.6272400189, +0.6137028553), (+21.6134190146, -0.1527682952),
    (+21.6134190146, -0.1527682952), (+19.6768818399, -0.0071394769),
])
SITES = ((0, 0), (.5, .5), (0, .5), (.5, 0), (.5, .5))
WEIGHTS = (207.2, 87.62, 47.867, 15.999)

@dataclass(frozen=True)
class Case:
    amplitude: float
    mesh: int
    cut: int
    rho: int
    register_after: bool = False

CASES = {
    "basep": Case(+.012, 2, 54, 580, True),
    "basem": Case(-.012, 2, 54, 580, True),
    "densepw": Case(+.012, 4, 54, 580),
    "halfp2": Case(+.006, 2, 54, 580),
    "cutp2": Case(+.012, 2, 65, 700),
}

PP_INPUT = """&INPUTPP
  prefix='psto', outdir='./scratch', filplot='electrostatic.plot', plot_num=11,
/
&PLOT
  nfile=1, filepp(1)='electrostatic.plot', weight(1)=1.0,
  iflag=3, output_format=6, fileout='electrostatic.cube',
/
"""

def inputs(root, name):
    case = CASES[name]
    pp_dir = (root / "pp").resolve()
    for file, fingerprint in UPF.values():
        if sha256((pp_dir / file).read_bytes()).hexdigest() != fingerprint:
            raise ValueError(f"Unexpected pseudopotential: {file}")
    work = root / name
    work.mkdir(parents=True, exist_ok=True)
    symbols = [atom for j in range(6) for atom in ("Pb" if j < 3 else "Sr", "Ti", "O", "O", "O")]
    z0, mode = MODE.T
    dz = mode if case.register_after else mode - mode.mean()
    z = (z0 + case.amplitude * dz) % PERIOD
    sites = []
    for i, atom in enumerate(symbols):
        fx, fy = SITES[i % 5]
        sites.append(f"{atom} {LATERAL*fx:.10f} {LATERAL*fy:.10f} {z[i]:.10f}")
    bands = "" if case.register_after else "nbnd=130,"
    mix = "mixing_beta=.45"
    if not case.register_after:
        seed = root / "basep" / "scratch" / "psto.save"
        target = work / "scratch" / "psto.save"
        target.mkdir(parents=True, exist_ok=True)
        for file in ("data-file-schema.xml", "paw.txt", "charge-density.hdf5"):
            shutil.copyfile(seed / file, target / file)
        mix = "startingpot='file', startingwfc='atomic+random', mixing_mode='plain', mixing_beta=.35"
    control = f"""&CONTROL
 calculation='scf', prefix='psto', pseudo_dir='{pp_dir}', outdir='./scratch', disk_io='low',
/
&SYSTEM
 ibrav=0, nat=30, ntyp=4, ecutwfc={case.cut}, ecutrho={case.rho},
 occupations='fixed', {bands}
/
&ELECTRONS
 conv_thr=1.0d-9, {mix}, electron_maxstep=130,
/
ATOMIC_SPECIES
"""
    species = [f"{atom} {mass} {UPF[atom][0]}" for atom, mass in zip(NAMES, WEIGHTS)]
    geometry = ["CELL_PARAMETERS angstrom", f"{LATERAL} 0 0", f"0 {LATERAL} 0", f"0 0 {PERIOD}",
                "ATOMIC_POSITIONS angstrom", *sites, "K_POINTS automatic", f"{case.mesh} {case.mesh} 1 0 0 0"]
    (work / "scf.in").write_text(control + "\n".join(species + geometry) + "\n")
    (work / "pp.in").write_text(PP_INPUT)

def fourier(values, points, width=0.0, sigma=0.0, repetitions=1):
    freq = np.fft.fftfreq(len(values), PERIOD / len(values))
    factor = np.sinc(freq * width)**repetitions * np.exp(-2 * (np.pi * freq * sigma)**2)
    return (np.exp(2j * np.pi * np.outer(points, freq)) @ (np.fft.fft(values) / len(values) * factor)).real

def native_profile(path):
    with path.open("rb") as f:
        f.readline()  # title
        header = list(map(int, f.readline().split()))
        dims = tuple(header[:3])
        assert header[:3] == header[3:6] and header[6:] == [30, 4]
        alat = float(f.readline().split()[1]) * .529177210903
        lattice = np.array([list(map(float, f.readline().split())) for _ in range(3)]) * alat
        assert np.allclose(lattice, np.diag([LATERAL, LATERAL, PERIOD]), atol=.0001)
        assert int(f.readline().split()[-1]) == 11
        for _ in range(4+30):
            f.readline()
        values = np.fromstring(f.read(), sep=" ")
    assert len(values) == np.prod(dims)
    # Native QE filplot writes Fortran array order, first lattice coordinate fastest.
    return values.reshape(dims[::-1]).mean(axis=(1, 2)), dims

def odd_response(plus, minus, case):
    z = np.arange(len(plus)) * PERIOD / len(plus)
    shift = case.amplitude * MODE[:,1].mean() if case.register_after else 0
    p = fourier(plus, z + shift)
    if minus is None:
        m = fourier(plus, 2 * CELL - z + shift)
    else:
        m = fourier(minus, z - shift)
    # The potential energy of an electron is -e phi. Remove arbitrary constants.
    return -.5 * RY_V * ((p-p.mean()) - (m-m.mean()))

def drops(response, width=0.0, sigma=0.0, repeats=1, independent=False):
    phase = CELL * np.array([-.10, 0, .10])
    left = fourier(response, -.5 * CELL + phase, width, sigma, repeats)
    right = fourier(response, 2.5 * CELL + phase, width, sigma, repeats)
    if independent:
        pairs = 1000 * (left[:, None] - right[None, :])
        return pairs.min(), pairs.max()
    return 1000 * (left - right)

def born_comparison(amplitude):
    dr = (amplitude * (MODE[:,1]-MODE[:,1].mean())).reshape(6,5)
    b = np.zeros((2,6,5))
    for j in range(6):
        label = int(j >= 3)
        qa, qt = [(3.45,5.21),(2.56,7.40)][label]
        qo = -(qa+qt)/3
        b[label, j, [0,4]] += [qa,qo]
        for plane in [j,(j-1)%6]:
            b[label, plane, 1:4] += np.array([qt,qo,qo])/2
    moment = b.reshape(2,-1)@dr.ravel()
    cage = sum(dr[j,1]-(2*dr[j,2]+2*dr[j,3]+dr[j,4]+dr[(j+1)%6,4])/6 for j in (2,5))
    charge_unit = 1.602176634e-19/(1e-10*8.8541878188e-12)
    return [(lam, -1000*charge_unit*(moment[0]-moment[1]+2*lam*cage)/(2*5*LATERAL**2)) for lam in (-.5,0,.5)]

def analyze(profiles):
    test_z = np.arange(120) * PERIOD / 120
    test_phi = np.sin(2*np.pi*(test_z-CELL)/PERIOD)
    assert abs(drops(test_phi,CELL)[1] + 2000*np.sinc(CELL/PERIOD)) < 1e-8
    normalized = {}
    for name in CASES:
        if name not in profiles or name=="basem":
            continue
        case=CASES[name]
        minus = profiles.get("basem") if name=="basep" else None
        plus = profiles[name]
        response = odd_response(plus, minus, case)
        normalized[name] = drops(response, CELL)[1] / case.amplitude
        print(f"{name} nominal A={case.amplitude:.3f}, mesh={case.mesh}x{case.mesh}x1, Ry={case.cut}/{case.rho}, "
              f"z bins={len(response)}, negative-sign source={'explicit' if minus is not None else 'inversion'}")
        print("filter | common interface offsets -0.10c, 0, +0.10c [mV] | min,max over independent choices")
        for label,width,sigma,repeats in [
                ("none",0,0,1), ("box 0.9c",.9*CELL,0,1), ("box c",CELL,0,1),
                ("box 1.1c",1.1*CELL,0,1), ("triangle, box c twice",CELL,0,2),
                ("Gaussian, FWHM c",0,CELL/math.sqrt(8*math.log(2)),1),
                ("Gaussian, sigma c/sqrt(12)",0,CELL/math.sqrt(12),1)]:
            vals = drops(response, width, sigma, repeats)
            extrema = drops(response, width, sigma, repeats, independent=True)
            print(f"  {label:27s} "+" ".join(f"{v:11.5f}" for v in (*vals, *extrema)))
        if minus is not None:
            mirror = odd_response(plus, None, case)
            diff = response-mirror
            print(f"  explicit vs mirrored {name}, z-profile RMS {1e3*np.sqrt(np.mean(diff**2)):.5f} mV, "
                  f"central box-c difference {drops(diff,CELL)[1]:.5f} mV")
        print()
    if "basep" in normalized:
        for name, value in normalized.items():
            if name != "basep":
                print(f"{name}, normalized central box-c relative change: {100*(value/normalized['basep']-1):+.4f}%")
    print("Bulk-charge/local-background illustration, e_F=e_S=5, nominal 0.012 A")
    for lam, mv in born_comparison(.012):
        print(f"  interface reassignment {lam:+.1f} e: induced PTO drop = {mv:+.5f} mV")

def collect(root, names):
    profiles={}
    for name in names:
        work = root / name
        scf = (work/"log").read_text()
        pp = (work/"pp.log").read_text()
        assert "JOB DONE." in scf and "convergence has been achieved" in scf and "JOB DONE." in pp
        profile, dims = native_profile(work/"electrostatic.plot")
        energy = re.findall(r"!\s+total energy\s+=\s*([-\d.]+)\s+Ry",scf)[-1]
        accuracy = re.findall(r"estimated scf accuracy\s+<\s*([0-9.Ee+-]+|[0-9.]+)",scf)[-1]
        print(f"SCF {name}: {energy} Ry, accuracy {accuracy} Ry, filplot {dims}, "
              f"sha256={sha256((work/'electrostatic.plot').read_bytes()).hexdigest()}")
        gap=re.findall(r"highest occupied, lowest unoccupied level \(ev\):\s*([-\d.]+)\s+([-\d.]+)",scf,re.I)
        if gap:
            top,bottom=map(float,gap[-1]);print(f"  sampled KS gap {bottom-top:.4f} eV")
        avgdat = work / "avg.dat"
        if avgdat.exists():
            reference = np.loadtxt(avgdat)[:, 1]
            diff = np.max(np.abs(reference - profile))
            if diff > 1e-8:
                raise ValueError(f"{name}: QE average.x plane averages disagree")
            print(f"  QE average.x independent check, maximum planar discrepancy {diff:.3g} Ry")
        profiles[name]=profile
    analyze(profiles)
    print("\nArchived plane averages of electronic potential energy (Ry), consecutive z planes")
    for name, vec in profiles.items():
        rows = [" ".join(f"{v:.11f}" for v in vec[start:start + 6]) for start in range(0, len(vec), 6)]
        body = "\n".join(rows) + "\n"
        print(f"profile-sha256 {name} {sha256(body.encode()).hexdigest()}")
        print(f"BEGIN {name} {len(vec)}")
        print(body, end="")
        print("END")


def replay(path):
    archived = path.read_text()
    hashes = dict(re.findall(r"^profile-sha256 (\w+) ([a-f0-9]{64})$", archived, re.M))
    blocks = re.findall(r"^BEGIN (\w+) (\d+)\n([\s\S]*?)^END$", archived, re.M)
    if not blocks:
        raise ValueError("No archived potential profiles found")
    profiles = {}
    for name, n, numbers in blocks:
        if hashes.get(name) != sha256(numbers.encode()).hexdigest():
            raise ValueError(f"{name}: archived plane averages changed")
        values = np.fromstring(numbers, sep=" ")
        if len(values) != int(n) or not np.isfinite(values).all():
            raise ValueError(f"{name}: invalid plane-average array")
        profiles[name] = values
    analyze(profiles)

def main():
    parser=ArgumentParser(description=__doc__)
    modes=parser.add_subparsers(dest="action",required=True)
    for action in ("prepare","collect"):
        p=modes.add_parser(action);p.add_argument("work",type=Path);p.add_argument("case",nargs="+",choices=CASES.keys())
    p=modes.add_parser("replay");p.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.action=="prepare":
        for name in args.case: inputs(args.work,name)
    elif args.action=="collect": collect(args.work,args.case)
    else: replay(args.output)

if __name__=="__main__":
    main()
