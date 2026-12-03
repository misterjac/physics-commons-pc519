"""Check ramp tracking and the layer-voltage response in the blocking-stack model."""

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags


CB, CD = 0.8, 1.2
KAPPA = CD/(CB+CD)
C0 = CB*KAPPA
CURVATURE = 0.15
MOBILITY = 1.
RAMP = 0.002


def run_quartic(grid_size):
    p = np.linspace(-10., 10., grid_size)
    diffusion = MOBILITY/(p[1]-p[0])**2
    base = CURVATURE*p**2/2 + 0.015*p**4/4
    voltages = np.linspace(-0.5, 0.5, 11)
    times = (voltages-voltages[0])/RAMP

    def voltage(t):
        return voltages[0]+RAMP*t

    def equilibrium(v):
        weights = np.exp(-base+KAPPA*v*p)
        return weights/weights.sum()

    def generator(t, state):
        difference = np.diff(base-KAPPA*voltage(t)*p)
        up = diffusion*np.exp(-difference/2)
        down = diffusion*np.exp(difference/2)
        diagonal = -np.r_[up, 0.] - np.r_[0., down]
        return diags((up, diagonal, down), (-1, 0, 1), format='csc')

    result = solve_ivp(lambda t, y: generator(t, y)@y, (0, times[-1]), equilibrium(voltages[0]),
                       method='BDF', jac=generator, t_eval=times, rtol=2e-8, atol=1e-13)
    assert result.success and np.max(np.abs(result.y.sum(axis=0)-1)) < 1e-9
    assert np.min(result.y) > -1e-11
    measured = C0*voltages + KAPPA*(p@result.y)
    steady = C0*voltages + KAPPA*np.array([p@equilibrium(v) for v in voltages])
    error = np.max(abs(measured-steady))
    layer_drop = voltages - measured/CD
    return error, np.max(np.diff(layer_drop)), np.min(np.diff(measured))


def main():
    m, mu, r = CURVATURE, MOBILITY, RAMP
    q_bound = KAPPA**2*r/(mu*m*m)
    harmonic_time = 40.
    lag = KAPPA**2*r/(mu*m**2)*(-math.expm1(-mu*m*harmonic_time))
    # Independent solution of the deterministic mean equation.
    exact = solve_ivp(lambda t, x: -mu*(m*x-KAPPA*r*t), (0, harmonic_time), [0], rtol=1e-11, atol=1e-13)
    assert abs(lag-KAPPA*(KAPPA*r*harmonic_time/m-exact.y[0,-1])) < 1e-10
    print(f'Harmonic ramp at t=40: electrode-charge lag {lag:.9f}; limiting bound {q_bound:.9f}')
    min_excess = KAPPA**2*(2.16769-(CB+CD))
    hold = max(0, math.log(2*q_bound/(min_excess*.1))/(mu*m))
    print(f'Quartic certified hold after ramp for bias step 0.1: strictly above {hold:.5f} time units')
    values = []
    for n in (141, 281):
        error, largest_drop, smallest_dq = run_quartic(n)
        values.append(error)
        print(f'{n}-point quartic master equation: max |charge lag| {error:.8f}, largest forward layer increment {largest_drop:.8f}, smallest forward charge increment {smallest_dq:.8f}')
        assert error <= q_bound and largest_drop < 0 and smallest_dq > 0
    assert abs(values[0]-values[1]) < 4e-5
    cstatic = C0+KAPPA**2/m
    crossing = math.sqrt(cstatic*(cstatic-CD)/(C0*(CD-C0)))
    def inverse_inphase(x):
        return (1/(C0+(cstatic-C0)/(1+1j*x))).real-1/CD
    assert abs(inverse_inphase(crossing)) < 1e-14 and inverse_inphase(crossing/2)<0<inverse_inphase(crossing*2)
    print(f'Harmonic in-phase inverse layer capacitance changes sign at omega*tau={crossing:.9f}')


if __name__ == '__main__':
    main()
