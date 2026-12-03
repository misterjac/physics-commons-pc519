"""Reversible HMC of a clamped, classical PTO/STO periodic cell."""
import argparse
import hashlib
import os
import sys
from pathlib import Path

for variable in ("DP_INTRA_OP_PARALLELISM_THREADS", "DP_INTER_OP_PARALLELISM_THREADS",
                 "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS", "OMP_NUM_THREADS",
                 "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")

import numpy as np

def test_taper_identity():
    """Independent quadrature for the hard-wall score and its biased derivative."""
    node, weight = np.polynomial.legendre.leggauss(40)
    grid, jac = [], []
    for lo, hi in ((-.8,-.5),(-.5,.5),(.5,.8)):
        grid.append((lo+hi)/2+(hi-lo)*node/2)
        jac.append((hi-lo)*weight/2)
    x, j = np.concatenate(grid), np.concatenate(jac)
    target = np.exp(-2*x**2-.3*x**4)
    prob = j*target/np.sum(j*target)
    p, score = .7*x, -4*x-1.2*x**3
    angle = np.pi*np.clip((np.abs(x)-.5)/.3, 0, 1)
    w = (1+np.cos(angle))/2
    dw = -np.pi*np.sin(angle)*np.sign(x)/.6
    u0, u1 = .7*w, dw+w*score
    h = .48
    co, si = np.cosh(h*p), np.sinh(h*p)
    terms = [u0+p*u1, h*co*u0+si*u1, (co+h*p*si)*u0+p*co*u1]
    residual = max(abs(np.sum(prob*term)) for term in terms)
    bare = np.sum(prob*(.7+p*score))
    if residual > 1e-10 or abs(bare) < .02:
        raise ArithmeticError("Hard-wall stress test failed")
    return residual, bare


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("weights", nargs="?", type=Path)
parser.add_argument("--boundary-only", action="store_true", help="Run the independent bounded quadrature check and exit")
parser.add_argument("--lateral", type=int, choices=(1, 2), default=1)
parser.add_argument("--temperature", type=float, default=300)
parser.add_argument("--warmup", type=int, default=16)
parser.add_argument("--draws", type=int, default=48)
parser.add_argument("--step", type=float, default=0.25)
parser.add_argument("--seed", type=int, default=519)
parser.add_argument("--preconditioner-cache", type=Path)
controls_option = parser.add_mutually_exclusive_group()
controls_option.add_argument("--fit-control", type=Path, help="Calibration output, trained on this run only")
controls_option.add_argument("--use-control", type=Path, help="Frozen coefficients from an independent calibration")
args = parser.parse_args()
if args.boundary_only:
    residual, bare = test_taper_identity()
    print(f"maximum bounded-control residual {residual:.3e}; untapered boundary term {bare:.6f}")
    sys.exit(0)
if args.weights is None:
    parser.error("Provide the compressed DP model path")
if args.draws % 4 or args.draws < 16 or args.temperature <= 0 or args.step <= 0 or args.warmup < 0:
    parser.error("Use positive temperature and step, nonnegative warmup, and draws divisible by four and at least 16.")

kb = 8.617333262145e-5  # eV/K
eps = 8.8541878128e-12
ev = 1.602176634e-19
kt = kb * args.temperature
a, c = 3.920, 3.940
nxy = args.lateral**2
atoms = 30*nxy
dim = 3*atoms
internal_dim = dim-3
length = np.array([args.lateral*a, args.lateral*a, 6*c])
box = np.diag(length).reshape(1, 9)
unit = np.array([[0, 0, 0], [.5, .5, .5], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
ref = np.concatenate([(unit+[x, y, j])*[a, a, c] for x in range(args.lateral)
                      for y in range(args.lateral) for j in range(6)])
from deepmd.infer import DeepPot
model = DeepPot(str(args.weights))
types = nxy*[model.get_type_map().index(symbol) for j in range(6)
         for symbol in ("Pb" if j < 3 else "Sr", "Ti", "O", "O", "O")]
with args.weights.open("rb") as stream:
    fingerprint = hashlib.file_digest(stream, "sha256").hexdigest()
print(f"active PID={os.getpid()}", file=sys.stderr, flush=True)
print(f"model SHA256 {fingerprint}; seed={args.seed} T={args.temperature} K; lateral={args.lateral}; warmup={args.warmup} draws/chain={args.draws} step={args.step}", flush=True)

def evaluate(displacement):
    x = displacement.reshape(-1, atoms, 3)
    coords = (ref + x + [0.4, 0.3, 0.35]) % length
    energy, force, _ = model.eval(coords, np.repeat(box, len(x), axis=0), types)
    if not (np.all(np.isfinite(energy)) and np.all(np.isfinite(force))):
        raise FloatingPointError("Nonfinite DP evaluation")
    return energy.ravel(), force.reshape(-1, dim)

def mobility():
    # Build a mass metric from the centrosymmetric reference; all internal
    # Cartesian modes remain variable. Eigenvalue clipping changes sampling
    # efficiency only. No proposal is restricted to eigenmodes of one minimum.
    translations = np.tile(np.eye(3), (atoms, 1))
    internal = np.linalg.qr(translations, mode="complete")[0][:, 3:]
    h = 0.002
    hessian = np.empty((internal_dim, internal_dim))
    for j in range(0, internal_dim, 5):
        perturb = h * internal[:, j:j+5].T
        n = len(perturb)
        _, forces = evaluate(np.concatenate((perturb, -perturb)))
        hessian[:, j:j+n] = -internal.T @ (forces[:n]-forces[n:]).T/(2*h)
    values, vectors = np.linalg.eigh((hessian+hessian.T)/2)
    matrix = internal @ vectors
    return matrix / np.sqrt(np.maximum(np.abs(values), .6))

# Cache only the fixed geometry's temperature-independent kinetic metric.
cache = args.preconditioner_cache
if cache is not None and cache.exists():
    with np.load(cache) as data:
        if str(data["model"]) != fingerprint or data["matrix"].shape != (dim, internal_dim):
            raise ValueError("Mass-metric cache was generated for other weights")
        transform = data["matrix"]
else:
    transform = mobility()
    if cache is not None:
        np.savez(cache, matrix=transform, model=fingerprint)
if not np.isfinite(transform).all() or np.linalg.matrix_rank(transform) != internal_dim:
    raise ArithmeticError("Invalid kinetic metric")
scale = np.sqrt(kt)*transform

def cartesian(q):
    return np.einsum("ni,di->nd", q, scale, optimize=False)

def potential(q):
    energy, force = evaluate(cartesian(q))
    return energy, np.einsum("nd,di->ni", force, scale, optimize=False)/kt

def layer_dipoles(u, axis=2):
    # A-centered cells; each neighboring BO2 plane contributes half.
    z = u.reshape(-1, nxy, 6, 5, 3)[:, :, :, :, axis].mean(axis=1)
    ca = np.array(([3.45] if axis == 2 else [3.74])*3 + [2.56]*3)
    ct = np.array(([5.21] if axis == 2 else [6.17])*3 + [7.40]*3)
    co = -(ca+ct)/3  # restore neutral sum after two-decimal rounding
    mid = (z + np.roll(z, 1, axis=1))/2
    dip = ca*z[:, :, 0] + ct*mid[:, :, 1] + co*(mid[:, :, 2]+mid[:, :, 3]+z[:, :, 4])
    return np.column_stack((dip[:, :3].mean(axis=1), dip[:, 3:].mean(axis=1)))*ev*1e20/(a*a*c)

def integrated_time(series):
    x = series-series.mean()
    c0 = np.mean(x*x)
    if c0 == 0:
        return np.nan
    # Heuristic positive-pair truncation using lags (1,2), (3,4), ... .
    total = 1.
    for lag in range(1, len(x)//2-1, 2):
        pair = sum(np.sum(x[:-k]*x[k:])/(len(x)*c0) for k in (lag, lag+1))
        if pair <= 0:
            break
        total += 2*pair
    return total

# Verify the layer-preserving axial reflection about the middle Pb plane j=1.
mirrored = ref.copy()
mirrored[:, 2] = (2*c - mirrored[:, 2]) % length[2]
delta = (mirrored[:, None, :] - ref[None, :, :] + length/2) % length-length/2
mirror = np.argmin(np.max(np.abs(delta), axis=2), axis=1)
assert np.allclose(delta[np.arange(atoms), mirror], 0.) and np.array_equal(np.take(types, mirror), types)
probe = np.random.default_rng(42).normal(0., .05, size=(1, atoms, 3))
probe -= probe.mean(axis=1, keepdims=True)
reflected = probe[:, mirror]*[1., 1., -1.]
energy_mirror = abs(np.diff(evaluate(np.concatenate((probe, reflected)))[0])[0])
dipole_mirror = np.max(abs(layer_dipoles(probe)+layer_dipoles(reflected)))
print(f"reflection probe: |delta U|={energy_mirror:.2e} eV; max |P+Pmirror|={dipole_mirror:.2e} C/m2", flush=True)
if energy_mirror > 1e-5 or dipole_mirror > 1e-12:
    raise ArithmeticError("Axial mirror verification failed")

# Exact zero-mean Stein control term for the clamped crystalline ensemble.
# The vector vanishes on the hard boundary, including the term from its taper.
basis_dipoles = layer_dipoles(scale.T)
polar_grad = np.mean(basis_dipoles, axis=1)
contrast_grad = (basis_dipoles[:, 1]-basis_dipoles[:, 0])/2
direction_x = np.einsum("di,i->d", scale, contrast_grad)
divergence = np.dot(polar_grad, contrast_grad)
def score_control(u, f, layers):
    m_index = np.argmax(abs(u), axis=1)
    selected = u[np.arange(len(u)), m_index]
    m = np.abs(selected)
    w = np.ones_like(m)
    dw = np.zeros_like(m)
    taper = m > .50
    angle = np.pi*(m[taper]-.50)/.30
    w[taper] = (1+np.cos(angle))/2
    dw[taper] = -np.pi*np.sin(angle)/.60 * np.sign(selected[taper])*direction_x[m_index[taper]]
    return w*divergence + layers.mean(axis=1)*(dw+w*np.einsum("ni,i->n", f, contrast_grad))

# Candidate directions for an additional externally calibrated control. They
# move axial ionic sublattices coherently across each plane, average symmetry
# partners and remove their translation. No stochastic fit is made on test chains.
if args.fit_control or args.use_control:
    patterns = np.zeros((atoms, 3, 24))
    for k in range(atoms):
        j, site = (k % 30)//5, k % 5
        group = (0, 1, 2, 2, 3)[site]
        patterns[k, 2, 4*j+group] = 1/nxy
    patterns = (patterns+patterns[mirror])/2
    projection = np.einsum("di,dk->ik", scale, patterns.reshape(dim, 24), optimize=False)
    left, singular_values, _ = np.linalg.svd(projection, full_matrices=False)
    probe_directions = left[:, singular_values > singular_values[0]*1e-10]
    basis_id = hashlib.sha256(np.round(probe_directions, 12).tobytes()).hexdigest()
    if args.use_control:
        with np.load(args.use_control) as data:
            if str(data["basis"]) != basis_id or str(data["model"]) != fingerprint:
                raise ValueError("Frozen control uses a different metric/basis or potential")
            trained = data["parameters"]
    dcart = np.einsum("di,ik->dk", scale, probe_directions, optimize=False)
    tgrad = np.einsum("i,ik->k", polar_grad, probe_directions, optimize=False)

def pooled_control_features(u, f, layers):
    rows = np.arange(len(u))
    k = np.argmax(abs(u), axis=1)
    z = u[rows, k]
    m = np.abs(z)
    angle = np.pi*np.clip((m-.50)/.30, 0., 1.)
    w = (1+np.cos(angle))/2
    dw = (-np.pi/.60*np.sin(angle)*np.sign(z))[:, None]*dcart[k]
    fs = np.einsum("ni,ik->nk", f, probe_directions, optimize=False)
    terms0 = w[:, None]*tgrad
    terms1 = dw+w[:, None]*fs
    return terms0 + layers.mean(axis=1)[:, None]*terms1, terms0, terms1

n_chains = 4
rng = np.random.default_rng(args.seed)
raw = np.zeros((n_chains, atoms, 3))
for j, direction in enumerate(([0, 0, .12], [0, 0, -.12], [.12, .12, 0], [0, 0, 0])):
    raw[j, np.arange(atoms)%5 < 2] += direction
if args.lateral == 2:
    # Fourth start has alternating in-plane oxygen rotations (M-point pattern).
    oxy = raw[3].reshape(2, 2, 6, 5, 3)
    for x in range(2):
        for y in range(2):
            stagger = .08*(-1)**(x+y)
            oxy[x, y, :, 2, 1] = -stagger
            oxy[x, y, :, 3, 0] = stagger
raw -= raw.mean(axis=1, keepdims=True)
q = np.linalg.lstsq(scale, raw.reshape(n_chains, dim).T, rcond=None)[0].T
energy, force = potential(q)
samples, energy_series, accepts = [], [], np.zeros(n_chains, dtype=int)
controls = []
structures = []
control_features = []
reweight_control = []
wall_rejections = 0
max_displacement = 0.
for iteration in range(args.warmup+args.draws):
    start_p = rng.normal(size=q.shape)
    p = start_p.copy()
    candidate = q.copy()
    f = force.copy()
    # Independent random step sizes avoid resonances; each fixed-size
    # leapfrog map is reversible after reversing the momentum.
    dt = args.step * rng.uniform(.8, 1.2, size=(n_chains, 1))
    for substep in range(6):
        p += .5*dt*f
        candidate += dt*p
        e, f = potential(candidate)
        p += .5*dt*f
    logratio = (energy-e)/kt + .5*np.sum(start_p**2-p**2, axis=1)
    # An inversion-symmetric crystalline basin gives unwrapped dipoles a
    # single-valued definition, excluding atomic exchange and ionic diffusion.
    allowed = np.max(np.abs(cartesian(candidate)), axis=1) < .80
    wall_rejections += np.count_nonzero(~allowed)
    accept = allowed & (np.log(rng.uniform(size=n_chains)) < logratio)
    q[accept], energy[accept], force[accept] = candidate[accept], e[accept], f[accept]
    max_displacement = max(max_displacement, float(np.max(np.abs(cartesian(q)))))
    if iteration == args.warmup-1:
        print("warmup completed", flush=True)
    if iteration >= args.warmup:
        u = cartesian(q)
        layers = layer_dipoles(u)
        samples.append(layers)
        controls.append(score_control(u, force, layers))
        if args.fit_control or args.use_control:
            features, cv0, cv1 = pooled_control_features(u, force, layers)
            control_features.append(features)
            if args.use_control:
                reweight_control.append(np.column_stack((cv0 @ trained, cv1 @ trained)))
        structures.append(np.column_stack((q, q**2, layer_dipoles(u, 0).mean(axis=1),
                                           layer_dipoles(u, 1).mean(axis=1), layers.mean(axis=1), energy)))
        energy_series.append(energy.copy())
        accepts += accept
        if args.use_control and len(samples) % 512 == 0:
            current = np.asarray(samples)
            hfac = (nxy*a*a*6*c*1e-30)/(eps*kt*ev)
            score_now = current.mean(axis=-1)*(current[..., 1]-current[..., 0])/2
            check = -hfac*(score_now + np.einsum("nck,k->nc", np.array(control_features), trained))
            print("scheduled progress; retained per chain", len(samples), "calibrated e*",
                  np.round(check.mean(axis=0), 3), flush=True)

samples = np.asarray(samples)  # iteration, chain, slab
volume = nxy*a*a*6*c*1e-30
fac = volume/(eps*kt*ev)
def response(s, symmetric):
    total = s.mean(axis=-1)
    contrast = (s[..., 1]-s[..., 0])/2
    if not symmetric:
        total = total-total.mean()
        contrast = contrast-contrast.mean()
    chi = fac*np.mean(total**2)
    slope = 1+fac*np.mean(total*contrast)
    return chi, slope, 2-slope

print(f"basin-wall proposal rejections incl. warmup={wall_rejections}; max accepted |u_ia|={max_displacement:.4f} A")
print("chain acceptance mean_U_eV mean_Ptot_C/m2 sign_flips tau_Ptot tau_contrast_product chi_sym A_PTO_twice_sym conventional_A_PTO_twice")
for j in range(n_chains):
    s = samples[:, j]
    tot = s.mean(axis=-1)
    score = tot*(s[:, 1]-s[:, 0])/2
    chi, slope, _ = response(s, True)
    print(j, f"{accepts[j]/args.draws:.4f} {np.mean(energy_series,axis=0)[j]:.6f} {tot.mean():+.5f}",
          np.count_nonzero(tot[1:]*tot[:-1]<0), f"{integrated_time(tot):.2f} {integrated_time(score):.2f}",
          f"{chi:.3f} {slope:+.3f} {response(s,False)[1]:+.3f}")
all_flat = samples.reshape(-1, 2)
print("pooled [chi, 2*dV_PTO/dV, 2*dV_STO/dV] symmetry", np.round(response(all_flat, True), 4))
print("pooled centered", np.round(response(all_flat, False), 4))
print("RMS stack-average P_z [C/m2]", round(np.sqrt(np.mean(all_flat.mean(axis=-1)**2)), 5))
print("per-chain quarter-block symmetry 2*dV_PTO/dV:")
for j in range(n_chains):
    print(j, np.round([response(s, True)[1] for s in np.split(samples[:, j], 4)], 3))

means = np.array([response(samples[:, j], True)[1] for j in range(n_chains)])
print("four independent chain means: sd / sqrt(4) for 2*dV_PTO/dV =", round(means.std(ddof=1)/2, 4))

def reweight(s, field):
    """Reflection-paired reweighting by the uniform axial field in V/m."""
    total = s.mean(axis=-1)
    contrast = (s[..., 1]-s[..., 0])/2
    x = field*volume*total/(kt*ev)
    # The common scale cancels in expectations and the overlap diagnostic.
    shift = np.max(np.abs(x))
    wplus = np.exp(x-shift)
    wminus = np.exp(-x-shift)
    even, odd = (wplus+wminus)/2, (wplus-wminus)/2
    z = np.mean(even)
    mt = np.mean(total*odd)/z
    mc = np.mean(contrast*odd)/z
    secant = 1+mc/(eps*field)
    tangent = 1+fac*(np.mean(total*contrast*even)/z-mc*mt)
    # Importance overlap of the two reflected weights, ignoring autocorrelation.
    kish_fraction = z*z/np.mean((wplus**2+wminus**2)/2)
    return np.array([secant, tangent, kish_fraction])

print("field_MV/m pooled secant_2A_PTO tangent_2A_PTO signed_weight_Kish_fraction; chain_se_secant tangent")
for field in (5e6, 20e6):
    estimates = np.stack([reweight(samples[:, j], field) for j in range(n_chains)])
    print(field/1e6, np.round(reweight(all_flat, field), 4), np.round(estimates[:, :2].std(axis=0, ddof=1)/2, 4))

controls = np.asarray(controls)
raw_score = 1+fac*samples.mean(axis=-1)*(samples[:, :, 1]-samples[:, :, 0])/2
adjusted = raw_score+fac*controls
print("exact zero-mean integration-by-parts control, fixed coefficient +1")
print("2*dV_PTO/dV adjusted; chain SE; four chain means:",
      round(adjusted.mean(), 4), round(adjusted.mean(axis=0).std(ddof=1)/2, 4), np.round(adjusted.mean(axis=0), 4))
print("mean zero-control x thermal prefactor; unadjusted/adjusted pointwise SD:",
      round(fac*controls.mean(), 4), np.round([raw_score.std(), adjusted.std()], 4))
print("per-chain quarter-block adjusted 2*dV_PTO/dV:")
for j in range(n_chains):
    print(j, np.round([part.mean() for part in np.split(adjusted[:, j], 4)], 3))

print("inferred ionic susceptibilities (raw) and differential layer excess")
tot = samples.mean(axis=-1)
chi_by_chain = fac*np.mean(tot**2, axis=0)
e_raw = 1-raw_score.mean(axis=0)
e_ctrl = 1-adjusted.mean(axis=0)
for label, vals in (("chi_PTO", chi_by_chain+e_raw), ("chi_STO", chi_by_chain-e_raw),
                    ("e_star_raw", e_raw), ("e_star_control", e_ctrl)):
    print(label, "pooled/chain_SE", round(vals.mean(), 4), round(vals.std(ddof=1)/2, 4))
for bg in (1, 6):
    vals = 1-e_ctrl/bg
    print("common eps_b", bg, "2A_PTO control/chain_SE", round(vals.mean(), 4), round(vals.std(ddof=1)/2, 4))

def split_rhat(array):
    m = (len(array)//2)
    split = np.concatenate((array[:m], array[-m:]), axis=1)
    within = np.var(split, axis=0, ddof=1).mean(axis=0)
    between_over_m = np.var(split.mean(axis=0), axis=0, ddof=1)
    return np.sqrt((m-1)/m + between_over_m/within)

Z = np.asarray(structures)
names = ([f"q{i}" for i in range(internal_dim)]+[f"q{i}^2" for i in range(internal_dim)]
         +["Ptot_x","Ptot_y","Ptot_z","energy"])
rh = split_rhat(Z)
j = np.argmax(rh)
print(f"largest ordinary split-Rhat among {internal_dim} modes, their squares, P and energy", names[j], round(rh[j], 3))
print("split-Rhat P_x,P_y,P_z,energy", np.round(rh[-4:], 3))
for j in range(n_chains):
    taus = np.array([integrated_time(series) for series in Z[:, j, :].T])
    h = np.nanargmax(taus)
    print("chain", j, "largest inspected IAT", names[h], round(taus[h], 2),
          "P_x,P_y,P_z U", np.round(taus[-4:], 2))

if args.fit_control:
    features = np.asarray(control_features).reshape(-1, probe_directions.shape[1])
    target = (raw_score.ravel()-1)/fac
    centered = features-features.mean(axis=0)
    width = np.sqrt(np.mean(centered**2, axis=0))
    standard = centered/width
    gram = np.einsum("ni,nj->ij", standard, standard)/len(standard)
    rhs = np.mean(standard*(target-target.mean())[:, None], axis=0)
    trained = -np.linalg.solve(gram+.005*np.eye(len(gram)), rhs)/width
    np.savez(args.fit_control, basis=basis_id, model=fingerprint, parameters=trained)
    in_sample = raw_score.ravel()+fac*np.einsum("ni,i->n", features, trained)
    print("calibration only; number of directions", len(trained), "raw/fitted in-sample pointwise SD",
          np.round([raw_score.std(), in_sample.std()], 3))
if args.use_control:
    trained_score = raw_score+fac*np.einsum("nck,k->nc", np.array(control_features), trained)
    chain_estimates = 1-trained_score.mean(axis=0)
    print("independently calibrated e_star mean and chain_SE",
          round(chain_estimates.mean(), 4), round(chain_estimates.std(ddof=1)/2, 4),
          "chain means", np.round(chain_estimates, 4))
    print("calibrated pointwise SD", round(trained_score.std(), 4), "quarter-block e_star by chain")
    for j in range(n_chains):
        print(j, np.round([1-part.mean() for part in np.split(trained_score[:, j], 4)], 4))
    # Separate long-chain replication and (non-overlapping) within-chain batch
    # errors. Quarter-blocks are diagnostics, including when mixing is poor.
    blocks = np.array([[1-block.mean() for block in np.split(trained_score[:, j], 4)]
                       for j in range(n_chains)])
    block_se = np.sqrt(np.mean(np.var(blocks, axis=1, ddof=1))/blocks.size)
    se = chain_estimates.std(ddof=1)/np.sqrt(n_chains)
    print("e_star within-chain batch SE", round(block_se, 4), "four-chain approximate 95% t interval",
          np.round(chain_estimates.mean()+np.array([-1, 1])*3.182446305*se, 4))
    for bg in (1, 6):
        result = 1-chain_estimates/bg
        print("common eps_b", bg, "2A_PTO calibrated/chain_SE", round(result.mean(), 4), round(result.std(ddof=1)/2, 4))

    def reweight_trained(s, vterms, field):
        p = s.mean(axis=-1)
        c_local = (s[..., 1]-s[..., 0])/2
        h = field*volume/(kt*ev)
        x = h*p
        scale_log = np.abs(x).max()
        weights_pos, weights_neg = np.exp(x-scale_log), np.exp(-x-scale_log)
        even, odd = (weights_pos+weights_neg)/2, (weights_pos-weights_neg)/2
        z = even.mean()
        u0, u1 = vterms[..., 0], vterms[..., 1]
        num = np.mean(c_local*odd+h*u0*even+u1*odd)
        deriv = np.mean(c_local*p*even+u0*(even+x*odd)+u1*p*even)
        return -fac*np.array([num/(h*z), deriv/z-num*np.mean(p*odd)/z**2])
    terms = np.asarray(reweight_control)
    for field in (5e6, 20e6):
        ests = np.stack([reweight_trained(samples[:, j], terms[:, j], field) for j in range(n_chains)])
        print("field_MV/m calibrated e* secant,tangent pooled and chain_SE", field/1e6,
              np.round(reweight_trained(samples.reshape(-1, 2), terms.reshape(-1, 2), field), 4),
              np.round(ests.std(axis=0, ddof=1)/2, 4))
