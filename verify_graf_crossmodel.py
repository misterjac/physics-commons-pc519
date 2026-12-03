"""Reevaluate the Graf Fig. 2 coordinates with the independent Yang-Liu potential."""
import argparse
import hashlib
import os
from pathlib import Path
import tempfile

for variable, val in {
    "DP_INTRA_OP_PARALLELISM_THREADS": "2",
    "DP_INTER_OP_PARALLELISM_THREADS": "1",
    "TF_NUM_INTRAOP_THREADS": "2",
    "TF_NUM_INTEROP_THREADS": "1",
    "OMP_NUM_THREADS": "2",
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "TF_CPP_MIN_LOG_LEVEL": "3",
    "CUDA_VISIBLE_DEVICES": "",
}.items():
    os.environ[variable] = val
os.environ["MPLCONFIGDIR"] = str(Path(tempfile.gettempdir()) / "pc519-graf-mpl")

import numpy as np
from ase.geometry import cellpar_to_cell
from deepmd.infer import DeepPot
from scipy.optimize import minimize

COORD_SHA = "5ffa665a217453f9df57ffff75c6c60b18d0d1dda839d2f9ef48d7ff0220cb8a"
MODEL_SHA = "3fe39bbd1083ef71ef6060500bda02bb518787b9b692c2ce876b3e5bbd78f09a"
FOLD = {"a": (8, 2), "b": (2, 2), "c": (2, 8), "d": (2, 8)}


def digest(path):
    hash_object = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            hash_object.update(chunk)
    return hash_object.hexdigest()


def cartesian(fractional, cell):
    return np.einsum("ni,ij->nj", fractional, cell)


def structures(path, type_map):
    for block in path.read_text().split("# Fig. 2")[1:]:
        label = block[0]
        lines = [text.split() for text in block.splitlines() if text.strip()]
        geometry = next(row for row in lines if row[0] == "CELL")
        box = cellpar_to_cell([float(s) for s in geometry[2:]])
        sites = [row for row in lines if row[0] in type_map]
        frac = np.array([[float(s) for s in row[2:5]] for row in sites])
        ids = np.array([type_map.index(row[0]) for row in sites])
        counts = np.array([2 if label == "d" else 8, 8, 12])
        assert len(frac) == 5 * counts.prod()
        yield label, counts, frac, ids, box


def fold_coordinates(fractional, types, box, counts, period):
    # Every site is labeled by its ideal half-perovskite lattice coordinate.
    # Average Cartesian offsets from the ideal site across translated copies.
    ideal = np.rint(fractional * (2 * counts)).astype(int)
    offsets = cartesian(fractional - ideal / (2 * counts), box)
    assert np.abs(offsets).max() < 0.6
    new_counts = np.array([*period, 12])
    grouped, inverse = np.unique(ideal % (2 * new_counts), axis=0, return_inverse=True)
    number = np.bincount(inverse)
    assert len(grouped) == 5 * new_counts.prod()
    assert np.all(number == counts.prod() // new_counts.prod())
    reduced_types = np.empty(len(grouped), dtype=int)
    reduced_types[inverse] = types
    assert np.all(reduced_types[inverse] == types)
    averaged = np.zeros_like(grouped, dtype=float)
    np.add.at(averaged, inverse, offsets)
    averaged /= number[:, None]
    error = np.linalg.norm(offsets - averaged[inverse], axis=1)
    reduced_box = box * (new_counts / counts)[:, None]
    reduced_fractional = grouped / (2 * new_counts) + cartesian(averaged, np.linalg.inv(reduced_box))
    return new_counts, reduced_fractional, reduced_types, reduced_box, grouped, error.max()


def energy_force(potential, xyz, types, box):
    energy, forces, _ = potential.eval(xyz.reshape(1, -1), box.reshape(1, 9), types)
    return float(energy.item()), forces[0]


def force_stats(forces):
    magnitudes = np.linalg.norm(forces, axis=1)
    return np.sqrt(np.mean(magnitudes**2)), magnitudes.max()


def distortions(xyz, box, counts, keys, ids, type_map):
    """Ti minus center of its six oxygen neighbors. Lengths in angstrom."""
    lookup = {tuple(key): i for i, key in enumerate(keys)}
    ti = np.flatnonzero(ids == type_map.index("Ti"))
    fractional = cartesian(xyz, np.linalg.inv(box))
    cage = np.zeros((len(ti),3))
    for sign in (-1, 1):
        for axis in np.eye(3, dtype=int):
            neigh = [lookup[tuple((key + sign*axis) % (2*counts))] for key in keys[ti]]
            assert np.all(ids[neigh] == type_map.index("O"))
            diff = fractional[ti] - fractional[neigh]
            cage += cartesian(diff-np.rint(diff), box)/6
    axial = cage[:, 2]
    means = {k: axial[keys[ti, 2] == k].mean() for k in set(keys[ti, 2])}
    lateral_deviation = axial - [means[k] for k in keys[ti, 2]]
    return np.sqrt(np.mean(lateral_deviation**2)), np.sqrt(np.mean(np.sum(cage[:, :2]**2, axis=1)))


def relax(potential, xyz0, types, cell, steps):
    energy0, _ = energy_force(potential, xyz0, types, cell)
    def value_and_gradient(x):
        energy, forces = energy_force(potential, x.reshape(-1, 3), types, cell)
        return energy-energy0, -forces.ravel()
    result = minimize(value_and_gradient, xyz0.ravel(), jac=True, method="L-BFGS-B",
                      options={"gtol": 0.0007, "ftol": 2e-15, "maxiter": steps,
                               "maxcor": 12, "maxls": 30})
    if not result.success:
        raise RuntimeError(f"Fixed-cell relaxation failed after {result.nit} steps: {result.message}")
    final = result.x.reshape(-1,3)
    energy, forces = energy_force(potential, final, types, cell)
    assert energy <= energy0+1e-8
    return final, energy, forces, result.nit


def axial_relaxation(potential, xyz0, types, reference_cell, steps):
    """Ionic relaxation at fixed square in-plane lattice and zero normal stress."""
    n = len(types)
    scale = 4*np.sqrt(n)
    x0 = np.r_[xyz0.ravel(), 0.]
    e0, _ = energy_force(potential, xyz0, types, reference_cell)
    def unpack(x):
        stretch = np.array([1., 1., np.exp(x[-1]/scale)])
        return x[:-1].reshape(-1, 3)*stretch, reference_cell*stretch, stretch

    def objective(x):
        xyz, cell, stretch = unpack(x)
        energy, force, virial = potential.eval(xyz.reshape(1, -1), cell.reshape(1, 9), types)
        gradient = np.r_[(-force[0]*stretch).ravel(), -virial[0,8]/scale]
        return energy.item()-e0, gradient

    # Check the model virial against an independent fixed-fractional-cell difference.
    delta = scale*1.e-5
    xp, xm = x0.copy(), x0.copy()
    xp[-1], xm[-1] = delta, -delta
    fd = (objective(xp)[0]-objective(xm)[0])/(2*delta)
    assert abs(fd-objective(x0)[1][-1]) < 2.e-6
    result = minimize(objective, x0, jac=True, method="L-BFGS-B",
                      options={"gtol": 0.00015, "ftol": 1.e-15, "maxiter": steps,
                               "maxcor": 12, "maxls": 30})
    if not result.success:
        raise RuntimeError(f"Normal-stress relaxation failed after {result.nit} steps: {result.message}")
    xyz, cell, _ = unpack(result.x)
    energy, force, virial = potential.eval(xyz.reshape(1,-1), cell.reshape(1,9), types)
    stress = -virial[0,8]/np.linalg.det(cell)*160.2176634
    return xyz, cell, energy.item(), force[0], stress, result.nit


def check_replica(potential, xyz, types, box, period, energy, forces):
    """Check energy and unrestricted atomic forces in the same 8-by-8 geometry."""
    rx, ry = 8//period[0], 8//period[1]
    copies = [xyz+i*box[0]+j*box[1] for i in range(rx) for j in range(ry)]
    full_box = box.copy()
    full_box[0] *= rx
    full_box[1] *= ry
    full_xyz = np.concatenate(copies)
    full_energy, full_force = energy_force(potential, full_xyz, np.tile(types,rx*ry), full_box)
    delta_e = abs(full_energy/len(full_xyz) - energy/len(types))
    delta_f = np.linalg.norm(full_force-np.tile(forces,(rx*ry,1)),axis=1).max()
    assert delta_e < 1.e-9 and delta_f < 1.e-7
    return delta_e, delta_f


def period_eight_test(potential, base_xyz, types, cell):
    """A finite energy witness in a period-8 sector of the period-2 b endpoint."""
    from scipy.sparse.linalg import LinearOperator, eigsh
    # Four repeats of the original 2x2 cell along x. Restrict infinitesimal
    # displacements to (u,v,-u,-v): the linear gradient vanishes by translation.
    base = np.concatenate([base_xyz+j*cell[0] for j in range(4)])
    big_box = cell.copy()
    big_box[0] *= 4
    labels = np.tile(types,4)
    baseline, _ = energy_force(potential,base,labels,big_box)
    n = len(types)
    def expand(vector):
        half = vector.reshape(2*n, 3)
        return np.concatenate([half, -half])

    def apply_hessian(vector):
        perturb = expand(vector)
        step = 0.00015/np.linalg.norm(perturb,axis=1).max()
        _, force = energy_force(potential,base+step*perturb,labels,big_box)
        # Translation by 4 primitive periods interchanges + and -.
        return (-(force[:2*n]-force[2*n:])/(2*step)).ravel()

    dimension = 6*n
    operator = LinearOperator((dimension,dimension),matvec=apply_hessian,dtype=float)
    start = np.random.default_rng(42).standard_normal(dimension)
    values,vectors = eigsh(operator,k=1,which="SA",tol=0.005,maxiter=250,v0=start)
    mode = expand(vectors[:,0])
    mode /= np.linalg.norm(mode,axis=1).max()
    print(f"  b period-8 candidate Hessian eigenvalue {values[0]:.7f} eV/A^2; finite direct energy differences:",flush=True)
    for length in (.005,.015,.04):
        plus,_ = energy_force(potential,base+length*mode,labels,big_box)
        minus,_ = energy_force(potential,base-length*mode,labels,big_box)
        print(f"    max |displacement| {length:.3f} A, delta E (+,-) {(plus-baseline)*1000/len(base):+.8f}, {(minus-baseline)*1000/len(base):+.8f} meV/atom",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coordinates", type=Path, required=True)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--labels", default="abcd")
    parser.add_argument("--max-steps", type=int, default=400)
    parser.add_argument("--a", type=float, default=3.915)
    parser.add_argument("--c", type=float, default=47.4)
    parser.add_argument("--raw-only", action="store_true")
    parser.add_argument("--mode-test", action="store_true", help="probe period-8 perturbations of the b endpoint")
    args = parser.parse_args()
    assert digest(args.coordinates) == COORD_SHA and digest(args.model) == MODEL_SHA
    model = DeepPot(str(args.model), auto_batch_size=False)
    mapping = model.get_type_map()
    print(f"Deep Potential cutoff {model.get_rcut():.1f} A, types {mapping}. Full native input first.", flush=True)
    for label, counts, frac, ids, box in structures(args.coordinates, mapping):
        if label not in args.labels:
            continue
        energy, force = energy_force(model, cartesian(frac, box), ids, box)
        rms, peak = force_stats(force)
        print(f"{label} native {len(ids)} atoms, E/N {energy/len(ids):.9f} eV; RMS |F| {rms:.6f}, max {peak:.6f} eV/A", flush=True)
        reduced, sf, rt, rbox, keys, motion = fold_coordinates(frac, ids, box, counts, FOLD[label])
        e_fold, _ = energy_force(model, cartesian(sf, rbox), rt, rbox)
        print(f"  folded {len(rt)} atoms, max coordinate change {motion:.8f} A, energy change {1000*(e_fold/len(rt)-energy/len(ids)):+.8f} meV/atom", flush=True)
        if args.raw_only:
            continue
        cell = np.diag([reduced[0]*args.a, reduced[1]*args.a, args.c])
        xyz = cartesian(sf, cell)
        ein, _ = energy_force(model, xyz, rt, cell)
        before = distortions(xyz, cell, reduced, keys, rt, mapping)
        final, eout, fout, iterations = relax(model, xyz, rt, cell, args.max_steps)
        after = distortions(final, cell, reduced, keys, rt, mapping)
        rms, peak = force_stats(fout)
        print(f"  fixed a={args.a:g}, c={args.c:g} A; E/N initial {ein/len(rt):.9f}, relaxed {eout/len(rt):.9f} eV; {iterations} steps, RMS |F| {rms:.7f}, max {peak:.7f} eV/A", flush=True)
        print(f"  Ti-O6 RMS lateral variation of axial offset {before[0]:.6f} -> {after[0]:.6f}; RMS in-plane offset {before[1]:.6f} -> {after[1]:.6f} A", flush=True)
        free_xyz, free_cell, free_e, free_f, normal_stress, ncalls = axial_relaxation(model, final, rt, cell, args.max_steps)
        free_dist = distortions(free_xyz, free_cell, reduced, keys, rt, mapping)
        free_rms, free_peak = force_stats(free_f)
        print(f"  zero normal stress: c={free_cell[2,2]:.7f} A, E/N {free_e/len(rt):.9f} eV; {ncalls} steps, RMS |F| {free_rms:.7f}, max {free_peak:.7f} eV/A, sigma_zz={normal_stress:+.7f} GPa", flush=True)
        print(f"  released-c Ti-O6 axial lateral RMS {free_dist[0]:.6f}, in-plane RMS {free_dist[1]:.6f} A",flush=True)
        fixed_check = check_replica(model, final, rt, cell, reduced, eout, fout)
        released_check = check_replica(model, free_xyz, rt, free_cell, reduced, free_e, free_f)
        errors = np.maximum(fixed_check, released_check)
        print(f"  common 8x8, 3840-atom direct repeat check (both endpoints): max |delta E/N| {errors[0]:.2e} eV, max force difference {errors[1]:.2e} eV/A",flush=True)
        if args.mode_test and label == "b":
            period_eight_test(model, free_xyz, rt, free_cell)



if __name__ == "__main__":
    main()
