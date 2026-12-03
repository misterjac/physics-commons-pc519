"""Finite-temperature displacive film. Analytic area-uniform tests and exact spin enumeration."""

import itertools
import math

import numpy as np


# Per atomic footprint: unit displacement, energy and length; k_B T = u = c = g = 1.
S = 128.0  # Zero-mode series stiffness of the two equal background layers
THICKNESS = 0.25  # Both thicknesses in lateral ion-cell spacings
SIZE = 4  # Size of the periodic square of ion cells; there are SIZE^2 / 2 structural vertices.


def continuum_kernel(wave_number):
    scaled = THICKNESS * np.asarray(wave_number)
    ratio = np.ones_like(scaled)
    np.divide(np.tanh(scaled), scaled, where=scaled != 0, out=ratio)
    return S * ratio


def maxwell_eigenvalues(aliases):
    """Sum the exact uniform-square-patch form factors; certify the discarded alias tail."""
    grid = 2 * math.pi * np.fft.fftfreq(SIZE)
    reciprocal = 2 * math.pi * np.arange(-aliases, aliases + 1)
    result = np.empty((SIZE, SIZE))
    largest_remainder = 0
    for i, x in enumerate(grid):
        for j, y in enumerate(grid):
            wx, wy = x + reciprocal, y + reciprocal
            weight_x = np.sinc(wx / (2 * math.pi))**2
            weight_y = np.sinc(wy / (2 * math.pi))**2
            radii = np.hypot(wx[:, None], wy[None, :])
            result[i, j] = weight_x @ continuum_kernel(radii) @ weight_y
            missing_weight = max(0, 1 - weight_x.sum() * weight_y.sum())
            upper = missing_weight * S / (THICKNESS * math.pi * (2 * aliases + 1))
            largest_remainder = max(largest_remainder, upper)
    return result, largest_remainder


def incidence():
    # Vertex centres are the centres of alternate plaquettes; each ion belongs to two.
    plaquettes = [(i, j) for i in range(SIZE) for j in range(SIZE) if (i+j) % 2 == 0]
    result = np.zeros((len(plaquettes), SIZE**2))
    for k, (i, j) in enumerate(plaquettes):
        for di, dj in itertools.product((0, 1), repeat=2):
            result[k, ((i+di) % SIZE)*SIZE + (j+dj) % SIZE] = 1
    assert np.all(result.sum(axis=0) == 2) and np.all(result.sum(axis=1) == 4)
    return result


def main():
    b = incidence()
    count = SIZE**2
    kernel, remainder = maxwell_eigenvalues(160)
    floor = (2/math.pi)**4 * continuum_kernel(math.sqrt(2)*math.pi)
    mass = 1 + floor - 8
    uniform_mass = S + 1 - 8
    print(f'Numpy {np.__version__}; k_B T=u=c=g=1; {count} dipoles, {b.shape[0]} auxiliaries in the exact sum')
    print(f'Isolated thermodynamic spontaneous p = {2*(1-math.sinh(2)**-4)**0.125:.10f}')
    print(f'All-area bare Maxwell eigenvalue floor={floor:.9f}; Gibbs Hessian floor={mass:.9f}')
    print(f'4x4 mesh minimum Maxwell eigenvalue={kernel.min():.7f}; alias error <= {remainder:.3e}')
    assert np.all(kernel >= floor) and np.isclose(kernel[0, 0], S)
    print('Uniform theorem on |h|<=8 and 0.9<=k_B T<=1.1:')
    sech_floor = 1 - 4*1.1/mass - 16*(8/uniform_mass)**2
    chi_min = 1/(1+S-8*sech_floor)
    slope_max = 2*S*(1-S*chi_min)/(1+S*chi_min)
    print(f'  sech^2 mean >= {sech_floor:.9f}; chi >= {chi_min:.10f}; dV_FE/dq <= {slope_max:.8f}')
    assert sech_floor > 1/8 and slope_max < 0

    spins = np.array(list(itertools.product((-1.0, 1.0), repeat=b.shape[0])))
    fields = spins @ b
    transformed = np.fft.fft2(fields.reshape(-1, SIZE, SIZE), norm='ortho')
    base_logweights = .5 * np.sum(abs(transformed)**2/(1+kernel), axis=(1, 2))
    spin_mean = spins.mean(axis=1)
    # The uniform eigenvalue and all bias factors are exact under the alias cutoff.
    max_logweight_error = .5 * count * 4 * remainder/(1+kernel.min())**2
    tv_bound = math.expm1(max_logweight_error)
    chi_error = 4*count*(2/(1+S))**2*tv_bound
    slope_error = 4*S**2*chi_error/(1+S/(1+S))**2
    print(f'Alias error bounds: chi <= {chi_error:.3e}, dV_FE/dq <= {slope_error:.3e}')

    def evaluate(h):
        logs = base_logweights + h*count*2*spin_mean/(1+S)
        weights = np.exp(logs-logs.max())
        weights /= weights.sum()
        moment = weights @ spin_mean
        p = (h+2*moment)/(1+S)
        chi = 1/(1+S) + count*(2/(1+S))**2*(weights @ ((spin_mean-moment)**2))
        v = 2*h
        q = (v+2*S*p)/(4*S)
        v_fe = v-2*S*q
        slope = 2*S*(1-S*chi)/(1+S*chi)
        return p, q, v_fe, chi, slope

    print('   h             <p>               q           V_FE               chi        dV_FE/dq')
    for h in (0, 2, 4, 8):
        p, q, v_fe, chi, slope = evaluate(h)
        step = 1e-4
        right, left = evaluate(h+step), evaluate(h-step)
        finite_difference = (right[2]-left[2])/(right[1]-left[1])
        assert abs(finite_difference - slope) < 2e-8
        assert chi >= chi_min - chi_error and slope <= slope_max + 1e-5
        print(f'{h:4} {p:15.10f} {q:15.10f} {v_fe:14.9f} {chi:17.11f} {slope:15.8f}')

    # The positive electrostatic Green kernel and the overlap of two square patches
    # give a lower bound for each diagonal, uniform in the number of cells.
    diag_floor = S*(1-2*math.sqrt(2/3)*THICKNESS)
    inverse_norm = 1/(1+2*diag_floor-S)
    influence = 8*inverse_norm
    on_site = kernel.mean()
    real_kernel = np.fft.ifft2(kernel).real
    rows = np.fft.ifft2(1/(1+kernel)).real
    assert real_kernel.min() > -remainder
    assert on_site >= diag_floor-remainder and abs(rows).sum() < inverse_norm
    # Direct induced-Ising matrix on the recorded finite array.
    inverse = np.array([np.roll(rows, (i,j), axis=(0,1)).ravel()
                        for i,j in itertools.product(range(SIZE), repeat=2)])
    pair = b @ inverse @ b.T
    np.fill_diagonal(pair, 0)
    row_influence = np.tanh(np.abs(pair)).sum(axis=1).max()
    assert row_influence < influence < 1
    print(f'Infinite film at kBT=u: K_ii >= {diag_floor:.7f}; '
          f'Ising conditional-influence row sum <= {influence:.7f}.')
    print(f'Independent 4x4 kernel diagonal {on_site:.7f}; '
          f'direct induced-Ising maximum influence row sum {row_influence:.7f}.')


if __name__ == '__main__':
    main()
