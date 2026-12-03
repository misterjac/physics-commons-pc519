"""Static all-atom tests on a clamped, periodic 3/3 PbTiO3/SrTiO3 superlattice."""
import argparse
import hashlib
import os
from pathlib import Path

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
os.environ.setdefault("DP_INTRA_OP_PARALLELISM_THREADS", "2")
os.environ.setdefault("DP_INTER_OP_PARALLELISM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "2")

import numpy as np
from deepmd.infer import DeepPot
from scipy.constants import elementary_charge, epsilon_0
from scipy.linalg import null_space
from scipy.optimize import minimize

DIGEST = "3fe39bbd1083ef71ef6060500bda02bb518787b9b692c2ce876b3e5bbd78f09a"
A, C = 3.920, 3.940
SITE = np.array([[0, 0, 0], [.5, .5, .5], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
BASIS = np.concatenate([(SITE + [0, 0, j]) * [A, A, C] for j in range(6)])
CHI_UNIT = elementary_charge / (1e-10 * epsilon_0)


def layer_charges():
    """Axial Born charges from Table I with exact neutrality and A-centred sharing."""
    weights = np.zeros((2, 6, 5))
    for j in range(6):
        label = int(j >= 3)
        qa, qt = [(3.45, 5.21), (2.56, 7.40)][label]
        qo = -(qa + qt) / 3
        weights[label, j, [0, 4]] += [qa, qo]
        for plane in [j, (j - 1) % 6]:
            weights[label, plane, 1:4] += np.array([qt, qo, qo]) / 2
    assert np.max(np.abs(weights.sum(axis=(1, 2)))) < 1e-13
    return weights.reshape(2, 30)


def shifts(n, a=A):
    return np.array([[i*a, j*a, 0] for i in range(n) for j in range(n)])


class Crystal:
    def __init__(self, potential, n, a=A, c=C):
        self.potential = potential
        self.n = n
        basis = BASIS * [a/A, a/A, c/C]
        self.ref = np.concatenate([basis + shift for shift in shifts(n, a)])
        self.lengths = np.array([n*a, n*a, 6*c])
        self.box = np.diag(self.lengths).reshape(1, 9)
        names = [name for j in range(6) for name in ("Pb" if j < 3 else "Sr", "Ti", "O", "O", "O")]
        self.types = [potential.get_type_map().index(name) for name in names] * n**2
        self.b = np.zeros((2, len(self.ref), 3))
        self.b[:, :, 2] = np.tile(layer_charges(), (1, n**2))

    def eval(self, x):
        frames = (x.reshape(-1, len(self.ref), 3) + [.4, .3, .35]) % self.lengths
        e, f, _ = self.potential.eval(frames, np.repeat(self.box, len(frames), axis=0), self.types)
        return e.ravel(), f

    def relax(self, x, field=0):
        b = self.b.sum(axis=0)
        e0 = self.eval(x)[0][0]
        def energy(d):
            du = d.reshape(-1, 3)
            e, f = self.eval(x + du)
            return e[0] - e0 - field*np.sum(b*du), -(f[0] + field*b).ravel()
        opt = minimize(energy, np.zeros(x.size), jac=True, method="L-BFGS-B",
                       options={"ftol": 1e-15, "gtol": 2e-7, "maxiter": 950, "maxcor": 20, "maxls": 45})
        pos = x + opt.x.reshape(-1, 3)
        e, f = self.eval(pos)
        residual = np.max(np.abs(f[0] + field*b))
        assert residual < 5e-6, (opt.message, residual)
        return pos, e[0], residual

    def force_columns(self, x, ndof, h):
        """Central force-difference columns, keeping all forces in the enlarged cell."""
        out = np.empty((ndof, x.size))
        for first in range(0, ndof, 8):
            idx = np.arange(first, min(first + 8, ndof))
            frames = np.repeat(x[None, :, :], 2*len(idx), axis=0)
            flat = frames.reshape(len(frames), -1)
            flat[2*np.arange(len(idx)), idx] += h
            flat[2*np.arange(len(idx)) + 1, idx] -= h
            forces = self.eval(frames)[1].reshape(len(frames), -1)
            out[idx] = -(forces[::2] - forces[1::2]) / (2*h)
        return out.T

    def metrics(self, x):
        disp = (x-self.ref).reshape(self.n,self.n,6,5,3)
        ox, oy, oz = (disp[:,:,:,i] for i in (2,3,4))
        oxygen = ox+np.roll(ox,-1,0)+oy+np.roll(oy,-1,1)+oz+np.roll(oz,-1,2)
        off = disp[:,:,:,1] - oxygen/6
        texture = np.sqrt(np.mean((off-off.mean(axis=(0,1),keepdims=True))**2,axis=(0,1,2)))
        return np.max(np.linalg.norm(off,axis=-1)), texture


def optical_basis(natoms):
    return null_space(np.tile(np.eye(3), (natoms, 1)).T)


def restricted_hessian(matrix, basis):
    left = np.einsum("ia,ij->aj", basis, matrix)
    return np.einsum("aj,jb->ab", left, basis)


def lowest(hessian, is_gamma):
    h = (hessian + hessian.T) / 2
    q = optical_basis(len(h)//3) if is_gamma else np.eye(len(h))
    values, vecs = np.linalg.eigh(restricted_hessian(h, q))
    return values, np.einsum("ij,j->i", q, vecs[:,0])


def phonons(cell, x, h):
    # A displacement in the first copy suffices for all Fourier blocks of a periodic primitive.
    df = cell.force_columns(x, 90, h).reshape(4,90,90)
    result = []
    for nx,ny in [(0,0),(1,0),(0,1),(1,1)]:
        signs = np.array([(-1)**(nx*i+ny*j) for i in range(2) for j in range(2)])
        matrix = np.einsum("i,ijk->jk", signs, df)
        eig, mode = lowest(matrix, nx==ny==0)
        direction = np.outer(signs,mode).reshape(-1,3)/2
        probe = 1e-3
        f = cell.eval(np.array([x+probe*direction, x-probe*direction]))[1]
        measured = -np.sum((f[0]-f[1])*direction)/(2*probe)
        assert abs(measured-eig[0]) < 0.00015
        result.append((eig[0],direction, np.sum(eig < -1e-4)))
    return result


def repeat_primitive(x):
    return np.concatenate([x+r for r in shifts(2)])


def polarized_start(inplane, normal):
    x = BASIS.copy()
    x[np.arange(30)%5 < 2] += [inplane,inplane,normal]
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    args = parser.parse_args()
    with args.model.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == DIGEST
    dp = DeepPot(str(args.model))
    one, two = Crystal(dp,1), Crystal(dp,2)
    assert np.isclose(dp.get_rcut(), 6.)
    print("Clamped 3/3 PbTiO3/SrTiO3, a=3.920 A, period=23.640 A; fixed E=0.")
    print("Primitive seeds: energy eV/30 atoms; lowest stiffness eV/A^2 at G,X,Y,M; negative optical modes.")
    starts = []
    for name,p,z in [("symmetric",0,0),("in_plane",.11,0),("normal",0,.11),("mixed",.075,.075)]:
        x,e,_ = one.relax(polarized_start(p,z))
        tiled = repeat_primitive(x)
        spectra = phonons(two,tiled,2e-4)
        print(f"{name:10s} {e:.8f}   " + " ".join(f"{r[0]: .5f}" for r in spectra)
              + "    "+ " ".join(str(r[2]) for r in spectra),flush=True)
        for tag,(lam,v,_) in zip("GXYM",spectra):
            if lam < -1e-3:
                starts.append((name+"_"+tag,tiled + .12*v/np.max(abs(v))))
        if name == "mixed":
            primitive_tangent(one,x)
    # Symmetry-pure unstable modes can lead to saddles. Break all point symmetries with
    # a deterministic small displacement, then relax the lowest candidate on later iterations.
    rng = np.random.default_rng(519)
    starts.append(("random",two.ref+rng.normal(0,.09,two.ref.shape)))
    best = None
    print("2x2 symmetry-broken relaxations: energy eV/30 atoms.")
    for name,x in starts:
        relaxed,e,_=two.relax(x+rng.normal(0,.002,x.shape))
        print(f"{name:15s} {e/4:.8f}",flush=True)
        if best is None or e < best[0]:
            best=(e,relaxed,name)
    e,x,name=best
    h=two.force_columns(x,x.size,2e-4)
    eig,_=lowest(h,True)
    print(f"lowest tested state {name}: {e/4:.8f} eV/30 atoms; optical floor {eig[0]:.6f} eV/A^2")
    maxoff,texture=two.metrics(x)
    print(f"max Ti-O6 centre displacement {maxoff:.5f} A; layer-wise lateral RMS x,y,z ="
          +" ".join(f" {t:.5f}" for t in texture)+" A")
    assert eig[0]>1e-4
    report_tangent(two,x,h,"2x2 relaxed")


def primitive_tangent(cell,x):
    h=cell.force_columns(x,x.size,2e-4)
    report_tangent(cell,x,h,"mixed primitive (constrained translations)",finite_bias=False)


def report_tangent(cell,x,h,label,finite_bias=True):
    # For equal slab thicknesses Pavg=(Pf+Pd)/2. chi uses only axial ionic dipoles.
    q=optical_basis(len(x))
    restricted=restricted_hessian((h+h.T)/2, q)
    b=cell.b.reshape(2,-1)
    reduced_force = np.einsum("ia,i->a", q, b.sum(axis=0))
    du = np.einsum("ia,a->i", q, np.linalg.solve(restricted,reduced_force))
    scale=2*CHI_UNIT/np.prod(cell.lengths)
    chi=scale*np.einsum("ij,j->i", b, du)
    excess=(chi[0]-chi[1])/2
    print(f"{label}: chi_ionic(PTO,STO)=({chi[0]:.4f},{chi[1]:.4f}),"
          f" critical common background (chi_PTO-chi_average)={excess:.4f}")
    if finite_bias:
        print("Symmetric finite-field secants: |E| V/A, chi(PTO), chi(STO), excess.")
        for field in [2e-4,5e-4,1e-3]:
            plus=cell.relax(x,field)[0]
            minus=cell.relax(x,-field)[0]
            slope=scale*np.einsum("ij,j->i",b,(plus-minus).ravel())/(2*field)
            sec_excess=(slope[0]-slope[1])/2
            print(f"{field:.5f}  {slope[0]:.4f}  {slope[1]:.4f}  {sec_excess:.4f}")
            if field == 2e-4:
                assert np.max(abs(slope-chi)) < 0.03*max(abs(chi))


if __name__ == "__main__":
    main()
