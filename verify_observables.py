"""Reproduce equilibrium fluctuations, mimicking switching models and image bounds."""

import math

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh


CB = 0.8
CD = 1.2
CS = CB + CD
C0 = CB * CD / CS
KAPPA = CD / CS
A = 0.15
B = 0.015


def moments(voltage, highest):
    def moment(j):
        def integrand(x):
            return x**j * math.exp(-A*x*x/2 - B*x**4/4 + KAPPA*voltage*x)
        return quad(integrand, -np.inf, np.inf, epsabs=1e-12, epsrel=3e-13)[0]

    return np.array([moment(j) for j in range(highest + 1)]) / moment(0)


def differential(variance):
    c_total = C0 + KAPPA**2 * variance
    return c_total, 1/c_total - 1/CD


def discrete_model(raw, n):
    hankel = np.array([[raw[i+j] for j in range(n)] for i in range(n)])
    shifted = np.array([[raw[i+j+1] for j in range(n)] for i in range(n)])
    nodes = eigh(shifted, hankel, eigvals_only=True)
    weights = np.linalg.solve(np.vander(nodes, n, increasing=True).T, raw[:n])
    assert np.min(weights) > 0
    return nodes, weights


def main():
    raw = moments(0, 9)
    print('Fixed-voltage ensemble; k_B T = 1, C_b = 0.8, C_d = 1.2')
    for v in (0, 0.2, 0.5, 0.8):
        m = moments(v, 2)
        var = m[2] - m[1]**2
        c, slope = differential(var)
        delta = 1e-5
        mp = moments(v+delta, 1)[1]
        mm = moments(v-delta, 1)[1]
        charge_derivative = C0 + KAPPA*(mp-mm)/(2*delta)
        assert abs(charge_derivative - c) < 1e-9
        print(f'V={v:.1f}: Var(s)={var:.7f}, capacitor={c:.7f}, dV_FE/d<Q>={slope:.7f}')
    # On a whole interval a simple analytic change-of-measure bound certifies the sign.
    # Symmetry gives Var_h(s) = E[(s-t)^2 cosh(h*(s+t))]/(2 E[cosh(h*s)]^2).
    v = 0.5
    tilt = KAPPA*v
    z_ratio = quad(lambda s: math.exp(-A*s*s/2-B*s**4/4+tilt*s), -np.inf, np.inf)[0]
    z_ref = quad(lambda s: math.exp(-A*s*s/2-B*s**4/4), -np.inf, np.inf)[0]
    lower_bound = raw[2]/(z_ratio/z_ref)**2
    print(f'All |V| <= 0.5: variance >= {lower_bound:.7f} (threshold {CS:.1f})')
    var_min = 2 / (A + math.sqrt(A**2+12*B))
    var_max = 2 / (A + math.sqrt(A**2+4*B))
    mgf_max = 1 + A*var_max*math.expm1(tilt**2/(2*A))
    certified = var_min / mgf_max**2
    assert CS < certified <= lower_bound
    print(f'Analytic variance lower bound on that whole interval: {certified:.7f}')
    assert lower_bound > CS
    for n in (2, 4):
        nodes, weights = discrete_model(raw, n)
        for j in range(2*n):
            actual = weights @ nodes**j
            assert abs(actual-raw[j]) < 3e-10*max(1, abs(raw[j]))
        print(f'{n}-state switching surrogate, moments through {2*n-1}: ' + ', '.join(f'{x:.6f}' for x in nodes))
    c2, slope2 = differential(raw[2]); cwithin, slopewithin = differential(0)
    print(f'Two rigid states: full slope {slope2:.7f}; slope inside either state {slopewithin:.7f}')
    # The same uniform charge trace can have high-frequency hidden stripes of any amplitude.
    n = 64
    s = 0.2
    grid = np.arange(n)
    texture = np.sqrt(2)*1.5*np.cos(2*np.pi*12*grid/n)
    assert abs(np.mean(texture)) < 1e-14
    ft = np.fft.fft(texture)/n
    ks = np.fft.fftfreq(n, 1/n)
    low = np.sum(abs(ft[(abs(ks)>0) & (abs(ks)<=5)])**2)
    total = np.mean(texture**2)
    grad = np.sum(ks**2 * abs(ft)**2)
    assert np.isclose(total, 2.25) and low < 1e-25 and np.isclose(total, grad/12**2)
    assert np.isclose((s+texture).mean(), s)
    print(f'Hidden sinusoid: resolved nonzero-mode power {low:.1e}; total {total:.4f}; gradient power {grad:.4f}')

    cf, cd, gf, gd = 4., 1., 1e-14, 1.
    omega = np.geomspace(1e-10, 1e-4, 201)
    zf = 1/(gf+1j*omega*cf)
    zd = 1/(gd+1j*omega*cd)
    admittance = 1/(zf+zd)
    apparent = admittance.imag / omega
    loss = admittance.real/admittance.imag
    inverse = (1j*omega*zf).real
    assert np.max(abs(apparent/cf-1)) < 2e-6 and np.max(loss) < 0.00041
    assert np.min(inverse) > 0.24999
    print(f'Leaky positive layers: smallest apparent C {min(apparent):.8f}, largest loss tangent {max(loss):.7f}, smallest local inverse slope {min(inverse):.8f}')


if __name__ == '__main__':
    main()
