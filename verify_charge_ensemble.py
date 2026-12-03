"""Finite-volume field and charge ensembles for the clamped 1x1 3/3 cell."""
import argparse
import contextlib
import hashlib
import io
import os
from pathlib import Path
import runpy
import sys

for env_var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                "MKL_NUM_THREADS", "DP_INTRA_OP_PARALLELISM_THREADS", "DP_INTER_OP_PARALLELISM_THREADS",
                "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS"):
    os.environ[env_var] = "1"
import numpy as np


MODEL_SHA = "3fe39bbd1083ef71ef6060500bda02bb518787b9b692c2ce876b3e5bbd78f09a"
EPS0 = 8.8541878128e-12
BACKGROUND = 6.
TARGET = .020
LENGTH = 6 * 3.94e-10
VOLUME = (3.92e-10)**2 * LENGTH
KT = 8.617333262145e-5 * 300 * 1.602176634e-19
S2 = EPS0 * BACKGROUND * KT / VOLUME
T_CRIT = 3.182446305  # 0.975 quantile for 3 degrees of freedom


def load_samples(args):
    if args.samples is not None:
        with np.load(args.samples) as f:
            assert str(f["fingerprint"]) == MODEL_SHA and int(f["seed"]) == 525
            assert np.isclose(float(f["volume"])/VOLUME, 1)
            assert np.isclose(1.602176634e-19*float(f["kt_ev"])/KT, 1)
            log = args.sampler_log.read_text() if args.sampler_log else ""
            return f["samples"], log
    if args.weights is None:
        raise ValueError("Provide the original model weights or the 525 replicate sample cache")
    with args.weights.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == MODEL_SHA
    source = str(Path(__file__).with_name("verify_finite_temperature.py"))
    argv = sys.argv
    sys.argv = [source, str(args.weights), "--temperature", "300", "--lateral", "1",
                "--warmup", "144", "--draws", "1024", "--step", ".25", "--seed", "525"]
    if args.metric:
        sys.argv.extend(("--preconditioner-cache", str(args.metric)))
    try:
        # Keep the new report independent of the source sampler's diagnostic formatting.
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            result = runpy.run_path(source, run_name="__main__")
    finally:
        sys.argv = argv
    return result["samples"], log.getvalue()


def moments(samples, positive, negative):
    # The reflected state has the opposite polarization for each slab.
    pf = samples[:, 0]
    p = samples.mean(axis=1)
    even = (positive+negative)/2
    odd = (positive-negative)/2
    z = even.mean()
    mp, mf = np.mean(p*odd)/z, np.mean(pf*odd)/z
    var = np.mean((positive*(p-mp)**2+negative*(-p-mp)**2)/2)/z
    cov_terms = (positive*(pf-mf)*(p-mp)+negative*(-pf-mf)*(-p-mp))/2
    cov = cov_terms.mean()/z
    return mp, mf, var, cov, even, (cov_terms-even*cov)/z


def charge(samples, d):
    p = samples.mean(axis=1)
    lp, ln = -(p-d)**2/(2*S2), -(-p-d)**2/(2*S2)
    shift = max(lp.max(), ln.max())
    pos, neg = np.exp(lp-shift), np.exp(ln-shift)
    mp, mf, var, cov, weight, inf = moments(samples, pos, neg)
    # g = epsilon0*b*d<E_i>/dD; field increments are represented as epsilon0*b*E.
    slopes = np.array([1-var/S2, 1-cov/S2])
    field = np.array([d-mp, d-mf])
    kish = weight.sum()**2 / np.sum(weight**2)
    return slopes, field, kish, -inf/S2


def field_at_displacement(samples, d):
    p = samples.mean(axis=1)
    lo, hi = sorted((0., d/S2))
    def calc(h):
        x = h*p
        shift = max(np.abs(x))
        return moments(samples, np.exp(x-shift), np.exp(-x-shift))
    for _ in range(50):
        mid = (lo+hi)/2
        if S2*mid+calc(mid)[0] < d:
            lo = mid
        else:
            hi = mid
    h = (lo+hi)/2
    mp, mf, var, cov, _, _ = calc(h)
    assert abs(S2*h+mp-d) < 1e-12
    return np.array([S2/(S2+var), 1-cov/(S2+var)]), np.array([d-mp, d-mf])


def values(samples):
    fixed_zero, _, _, _ = charge(samples, 0)
    fixed_edge, fields, _, _ = charge(samples, TARGET)
    e_zero, _ = field_at_displacement(samples, 0)
    e_edge, matched_fields = field_at_displacement(samples, TARGET)
    return np.stack((fixed_zero, fixed_edge, fields/TARGET, e_zero, e_edge, matched_fields/TARGET))


def split_rhat(array):
    half = len(array)//2
    chains = np.concatenate((array[:half], array[-half:]), axis=1)
    within = chains.var(axis=0, ddof=1).mean()
    return np.sqrt((half-1)/half+chains.mean(axis=0).var(ddof=1)/within)


def ips_time(x):
    # Initial positive autocovariance pair sums (0,1), (2,3), ...
    x = x-x.mean()
    n = len(x)
    rho = np.correlate(x, x, "full")[n-1:] / np.sum(x*x)
    total = 0.
    for i in range(0, n//2-1, 2):
        pair = rho[i]+rho[i+1]
        if pair <= 0:
            break
        total += pair
    return max(1e-9, 2*total-1)


def report(samples, sampler_log):
    n, m, dims = samples.shape
    assert (n, m, dims) == (1024, 4, 2)
    flat = samples.reshape(-1, 2)
    pooled = values(flat)
    chains = np.stack([values(samples[:, j]) for j in range(m)])
    print(f"Yang-Liu 3/3 1x1 300 K; model SHA256 {MODEL_SHA}")
    print("1024 draws x 4 chains; seed 525, warmup 144, step .25; b=6")
    if sampler_log:
        assert MODEL_SHA in sampler_log and "seed=525" in sampler_log
        for line in sampler_log.splitlines():
            if line.startswith(("basin-wall proposal", "largest ordinary split-Rhat", "split-Rhat P_x")):
                print("Sampler:", line)
    print(f"sigma_charge={np.sqrt(S2):.7f} C/m^2; D targets 0, +/-{TARGET:.3f} C/m^2")
    print("g = epsilon0*b*d<E>/dD, listed stack then PTO. +/- denotes approximate chain SE.")
    print("t3 intervals use arithmetic means of the four chain estimates.")
    labels = ["Q tangent at 0", "Q tangent at +D", "Q secant -D to +D",
              "E tangent at mean D=0", "E tangent at mean D=+D", "E secant matched +/-D"]
    for k, label in enumerate(labels):
        ests = chains[:, k, :]
        mean = ests.mean(axis=0)
        se = ests.std(axis=0, ddof=1)/np.sqrt(m)
        inter = np.stack((mean-T_CRIT*se, mean+T_CRIT*se), axis=-1)
        print(f"{label}: pooled={pooled[k]} chain_SE={se}; approx 95% t3={inter.ravel()}")
        print("  chain means stack:", ests[:, 0], "PTO:", ests[:, 1])

    print("Paired comparisons Q minus E for the same underlying chain, stack then PTO.")
    for k in range(3):
        diff = chains[:, k, :] - chains[:, k+3, :]
        width = T_CRIT * diff.std(axis=0, ddof=1)/np.sqrt(m)
        inter = np.stack((diff.mean(axis=0)-width, diff.mean(axis=0)+width), axis=-1)
        print(f"  {labels[k]}: pooled diff {pooled[k]-pooled[k+3]}, chain approx 95% t3 {inter.ravel()}")
    print("Fixed-Q overlap and serial diagnostics (each independent HMC chain has 1024 draws).")
    for d in (0., TARGET):
        _, _, kish, influence = charge(flat, d)
        per_chain = [charge(samples[:, j], d)[2] for j in range(m)]
        influence = influence.reshape(n, m)
        tau = np.array([ips_time(influence[:, j]) for j in range(m)])
        batch_var = [np.var(influence[:, j].reshape(4,-1).mean(axis=1), ddof=1) for j in range(m)]
        print(f"  D={d:.3f}: paired-weight Kish n={kish:.1f}/{n*m}, per chain {np.array(per_chain)}")
        print(f"  PTO tangent influence split-Rhat {split_rhat(influence):.4f}, IPS IAT {tau}, "
              f"quarter-batch SE {np.sqrt(np.mean(batch_var)/(4*m)):.5f}")
    # Reweighting is reflection-paired. Check +/-D symmetry and tangent vs direct finite differences.
    for d in (0., TARGET):
        slope, fld, _, _ = charge(flat, d)
        _, rev, _, _ = charge(flat, -d)
        assert np.allclose(fld, -rev, rtol=1e-12, atol=1e-12)
        delta = 1e-6
        numeric = (charge(flat, d+delta)[1]-charge(flat, d-delta)[1])/(2*delta)
        assert np.allclose(slope, numeric, atol=2e-7)
    dv = pooled[[2, 5]] * (2*TARGET/(EPS0*BACKGROUND)) * np.array([LENGTH,LENGTH/2]) * 1000
    print("Field-integral delta V between +/-D, mV [stack, PTO]; Q then E:", dv.ravel())
    print("Raw zero-field RMS stack polarization C/m^2:", round(np.sqrt(np.mean(flat.mean(axis=1)**2)), 5))
    # At zero the two isoenergetic states ±p0 stay equiprobable in both ensembles.
    # Their derivatives differ analytically because fixed D reweights the states.
    p0 = .10
    pair = np.array([[p0, p0], [-p0, -p0]])
    assert np.allclose(charge(pair, 0)[0], 1-p0**2/S2)
    assert np.allclose(field_at_displacement(pair, 0)[0], S2/(p0**2+S2))
    exact_p = p0*np.tanh(TARGET*p0/S2)
    assert np.allclose(charge(pair, TARGET)[1], TARGET-exact_p)
    print("Symmetry, directly differentiated fixed-D voltages, and the exact two-state test passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights", type=Path, nargs="?")
    parser.add_argument("--metric", type=Path, help="Optional compatible HMC preconditioner")
    parser.add_argument("--samples", type=Path, help="Reuse a matching local field-zero sample cache")
    parser.add_argument("--sampler-log", type=Path, help="Original source sampler stdout for a cached run")
    np.set_printoptions(precision=5, suppress=True)
    report(*load_samples(parser.parse_args()))
