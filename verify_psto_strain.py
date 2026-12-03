"""Static epitaxial scan in the public Pb/Sr titanate potential, with fixed axial period."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
from verify_psto import A, C, CHI_UNIT, DIGEST, Crystal, DeepPot, lowest


def seeds(crystal):
    rng = np.random.default_rng(4519)
    cations = np.arange(len(crystal.ref)) % 5 < 2
    for name, shift in [("mixed", [.075,.075,.075]), ("out", [0,0,.12]),
                        ("plane", [.10,.10,0]), ("random", [0,0,0])]:
        x = crystal.ref.copy()
        x[cations] += shift
        x += rng.normal(0, .07 if name=="random" else .02, x.shape)
        yield name, x


def local_field_tangent(crystal, x, field):
    p = crystal.relax(x, field)[0]
    m = crystal.relax(x, -field)[0]
    b = crystal.b.reshape(2,-1)
    slope = (CHI_UNIT/np.prod(crystal.lengths)
             * np.einsum("ij,j->i", b, (p-m).ravel()) / field)
    return slope, (slope[0]-slope[1])/2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    opt = parser.parse_args()
    with opt.model.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==DIGEST
    potential = DeepPot(str(opt.model))
    print("Fixed c/6=3.940 A; 2x2x6, 120 atoms; four seeded minimizations per substrate spacing.")
    print("a/A, basin energy range (meV/atom), optical floor (eV/A²),"
          " max Ti offset (A), chi_PTO, chi_STO, critical dielectric background, change on halving field")
    for a in [3.84,3.87,3.90,A,3.94,3.96,3.99,4.02]:
        crystal = Crystal(potential, 2, a=a, c=C)
        relaxed = [crystal.relax(x) for _,x in seeds(crystal)]
        pos,energy,_ = min(relaxed,key=lambda item:item[1])
        energy_spread = 1000*(max(t[1] for t in relaxed)-energy) / len(pos)
        stiffness = crystal.force_columns(pos,pos.size,2e-4)
        spectrum, _ = lowest(stiffness, True)
        offset,_ = crystal.metrics(pos)
        slope,e1 = local_field_tangent(crystal,pos,1e-4)
        _,e2 = local_field_tangent(crystal,pos,5e-5)
        assert np.isfinite(slope).all()
        print(f"{a:.3f} {energy_spread:8.5f} {spectrum[0]:9.5f} {offset:.5f} "
              f"{slope[0]:11.4f} {slope[1]:11.4f} {e1:9.4f} {e2-e1:+.4f}",flush=True)


if __name__ == "__main__":
    main()
