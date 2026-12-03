"""Bounds for periodic spatial averaging of signed DFT planar potential profiles."""
import argparse
import math
import re
from pathlib import Path

import numpy as np


PERIOD = 6.0  # distances in units of one nominal 3.940-A layer
C_ANGSTROM = 3.940
RY_MV = 13605.69312299
MODE_MEAN = .23443377
OFFSET = .10
NUMERICAL_PAD = .001  # mV, on top of the explicit between-grid bound


def read_profiles(path):
    blocks = re.findall(r"^BEGIN (\w+) (\d+)\n([\s\S]*?)^END$", path.read_text(), re.M)
    profiles = {}
    for key, size, data in blocks:
        profile = np.fromstring(data, sep=" ")
        if len(profile) != int(size) or not np.isfinite(profile).all():
            raise ValueError(f"Bad profile block {key}")
        profiles[key] = profile
    return profiles


def coefficients(plus, minus, amplitude, registration):
    # Positive harmonics in Re sum H_n exp(i lambda_n z); real Nyquist
    # after registration on the archived grid. The constant cancels.
    n = len(plus)
    modes = np.arange(1, n//2+1)
    wave = 2*np.pi*modes/PERIOD
    pos = np.fft.rfft(plus)[1:]/n
    shift = amplitude*MODE_MEAN/C_ANGSTROM if registration else 0
    pos = pos*np.exp(1j*wave*shift)
    if minus is None:
        neg = pos.conjugate()*np.exp(-2j*wave)
    else:
        if len(minus) != n:
            raise ValueError("Incompatible positive and negative grids")
        neg = np.fft.rfft(minus)[1:]/n*np.exp(-1j*wave*shift)
    amplitudes = -RY_MV*(pos-neg)
    if n%2 == 0:
        amplitudes[-1] = amplitudes[-1].real/2
    return wave, amplitudes


def extrema(wave, amplitude, widths, offsets):
    window = np.sinc(np.outer(widths, wave)/(2*np.pi))
    def plane(z):
        phases = np.exp(1j*np.outer(z+offsets, wave))*amplitude
        return np.einsum("nk,mk->nm", window, phases.real, optimize=False)
    left, right = plane(-.5), plane(2.5)
    common = left-right
    separate_min = left.min(axis=1)-right.max(axis=1)
    separate_max = left.max(axis=1)-right.min(axis=1)
    return common, separate_min, separate_max


def enclosure(wave, amplitude, w0, w1, bound=OFFSET):
    # Tensor linear interpolation is a convex combination of grid values.
    # A single second derivative in each coordinate suffices for its error.
    widths = np.linspace(w0, w1, math.ceil((w1-w0)/.005)+1)
    offsets = np.linspace(-bound, bound, 101)
    common, low, high = extrema(wave, amplitude, widths, offsets)
    dw, ds = widths[1]-widths[0], offsets[1]-offsets[0]
    curvature = np.abs(amplitude)*wave**2
    sinc_cap = 1 if w0 == 0 else np.minimum(1, 2/(wave*w0))
    budget = 2*(np.sum(curvature)*dw**2/12 + np.sum(curvature*sinc_cap)*ds**2)/8
    budget += NUMERICAL_PAD
    return common.min()-budget, common.max()+budget, low.min()-budget, high.max()+budget, budget


def audit(wave, amplitude, label, base=False):
    print(label)
    # Complement on an independently chosen non-grid-point interval, with
    # antiderivatives evaluated directly rather than using sinc interpolation.
    def direct(width, lo, ro):
        result = 0.
        for center, sign in ((-.5+lo, 1), (2.5+ro, -1)):
            ends = np.exp(1j*wave*(center+width/2))-np.exp(1j*wave*(center-width/2))
            result += sign*np.sum(amplitude*ends/(1j*wave*width)).real
        return result
    t, l, r = .72791, -.06321, .04456
    lhs = direct(PERIOD-t, l, r)
    rhs = t/(PERIOD-t)*direct(t, r, l)
    if abs(lhs-rhs) > 1e-8:
        raise ArithmeticError("Complement test failed")
    print(f"  complement cross-check: {abs(lhs-rhs):.3e} mV")
    print("full box widths / c; enclosed common and independent ranges [mV]; numerical/grid padding [mV]")
    results = {}
    for lo, hi in ((0,3),(.2,3),(.8,1.2)):
        values = enclosure(wave, amplitude, lo, hi)
        results[(lo,hi)] = values
        print(f"  [{lo:.1f}, {hi:.1f}]", " ".join(f"{x:+.5f}" for x in values))
    # For completely arbitrary nonnegative kernels supported within half a
    # cell, a common offset merely expands the sampled raw interval to ±0.6c.
    scan = np.linspace(-.60, .60, 1201)
    point = extrema(wave, amplitude, np.array([0.]), scan)[0][0]
    lip2 = 2*np.sum(np.abs(amplitude)*wave**2)
    point_error = (scan[1]-scan[0])**2*lip2/8+NUMERICAL_PAD
    print("  all raw common offsets up to 0.60c, enclosed mV",
          f"[{point.min()-point_error:+.5f}, {point.max()+point_error:+.5f}]")
    if base and point.max()+point_error >= 0:
        raise ArithmeticError("Base local-support bound changed")

    # Positive even C-infinity periodized Gaussian at two preselected narrow
    # readouts. Sigma = 0.015c. Exchanging only the boundary offsets can flip
    # the sign despite leaving this window and the ionic cell unchanged.
    k = amplitude*np.exp(-.5*(.015*wave)**2)
    for left, right in ((0,0),(-.07,.07)):
        resp = (k*(np.exp(1j*wave*(-.5+left))-np.exp(1j*wave*(2.5+right)))).sum().real
        print(f"  narrow Gaussian at offsets {left:+.2f}, {right:+.2f}: {resp:+.5f} mV")
    # An even, positive smooth window with two peaks near the nominal plane
    # can reverse the response without moving either interface.
    bimodal = amplitude*np.exp(-.5*(.05*wave)**2)*np.cos(.9*wave)
    nominal = (bimodal*(np.exp(-.5j*wave)-np.exp(2.5j*wave))).sum().real
    print(f"  Gaussian pair at ±0.9c (sigma 0.05c), unshifted planes: {nominal:+.5f} mV")
    print("  central box-c reference", f"{extrema(wave, amplitude, np.array([1.]), np.array([0.]))[0][0,0]:+.5f} mV")
    if base and max(results[(0,3)][1], results[(.2,3)][3], results[(.8,1.2)][3]) >= 0:
        raise ArithmeticError("Base window sign bounds changed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path, default=Path(__file__).with_name("dft_voltage_output.txt"))
    args = parser.parse_args()
    p = read_profiles(args.archive)
    if not {"basep","basem"} <= p.keys():
        raise ValueError("Both separately converged signs are required")
    # Explicit paired computation first. Refined profiles use the validated inversion.
    audit(*coefficients(p["basep"], p["basem"], .012, True), "basep/basem, explicit two-sign difference", base=True)
    for name in ("densep", "densepw", "densep3", "halfp", "halfp2", "cutp", "cutp2"):
        if name in p:
            audit(*coefficients(p[name], None, .006 if name=="halfp2" else .012, False),
                  f"{name}, inversion-generated second sign")


if __name__ == "__main__":
    main()
