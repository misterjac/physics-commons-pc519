"""Global criterion and independent finite-element checks. Requires numpy, scipy."""
import math
from fractions import Fraction

import numpy as np
from scipy import linalg


def axial_roots(c, count):
    """Solve (n*pi+r)*tan(r)=c; keeping r separate avoids tangent pole loss."""
    out = []
    for n in range(count):
        shift = n*math.pi
        left, right = 0.0, math.pi/2
        for _ in range(53):
            mid = (left+right)/2
            if (shift+mid)*math.tan(mid) < c:
                left = mid
            else:
                right = mid
        r = (left+right)/2
        k = shift+r
        normalizer = 0.5+math.sin(2*r)/(4*k)
        out.append((k*k, math.cos(r)**2/normalizer))
    return np.asarray(out).T


def secular_bracket(q, gt, gz, count=1024, eps=(1., 1., 1., 1.)):
    fz, ft, dz, dt = eps
    y_d = q*math.sqrt(dz*dt)/math.tanh(q*math.sqrt(dt/dz))
    c = ft*q*q/y_d
    k2, boundary = axial_roots(c, count)
    maxwell_rates = k2/(fz*k2+ft*q*q)
    diagonal = gt*q*q+gz*k2+maxwell_rates
    tail = 4*c/(math.pi**2*(count-1))
    assert gz*(count*math.pi)**2 >= 2*diagonal[0] and tail < 1

    def root(remaining):
        lo, hi = 0., diagonal[0]
        assert gz*c*np.sum(boundary/diagonal)+remaining < 1
        for _ in range(54):
            mid = (lo+hi)/2
            value = gz*c*np.sum(boundary/(diagonal-mid))+remaining
            if value < 1:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2

    return root(tail), root(0)


def fem_minimum(q, gt, gz, cells, eps=(1., 1., 1., 1.)):
    """Piecewise-linear p and potential on both physical layers, ideal end plates."""
    fz, ft, dz, dt = eps
    size = 1/cells
    mass = size*np.array([[2,1], [1,2]])/6
    stiff = np.array([[1,-1], [-1,1]])/size
    coupling = np.array([[-.5,.5],[-.5,.5]])
    u_mass = np.zeros((cells+1, cells+1))
    u_stiff = np.zeros_like(u_mass)
    electro = np.zeros((2*cells+1, 2*cells+1))
    source = np.zeros((cells+1, 2*cells+1))
    for j in range(2*cells):
        nodes = slice(j,j+2)
        ez, et = (fz, ft) if j < cells else (dz, dt)
        electro[nodes,nodes] += ez*stiff+et*q*q*mass
        if j < cells:
            u_mass[nodes,nodes] += mass
            u_stiff[nodes,nodes] += stiff
            source[nodes,nodes] += coupling
    source = source[:,1:-1]
    potential = linalg.solve(electro[1:-1,1:-1],source.T,assume_a="pos")
    total = gz*u_stiff+gt*q*q*u_mass+source@potential
    return linalg.eigh(total,u_mass,eigvals_only=True,subset_by_index=[0,0])[0]


def main():
    a, gz, gt = .4, .1, .2
    kappa, scale = .5, 1/3
    assert gz*math.pi**2 > kappa and gt > kappa*scale
    pc = math.sqrt(a/3)
    print(f"global curvature gap {kappa-a:.8f}, critical lateral stiffness "
          f"{kappa*scale:.8f}, voltage half interval {2*(kappa-a+a/3)*pc:.8f}")
    print(f"zero-bias dV_FE/dD={-a/(1-a):.8f}, dV/dD={1-a/(1-a):.8f}")
    assert abs(fem_minimum(0,gt,gz,32)-kappa) < 1e-11
    print("q   gt      bounded-series interval           FEM 32          FEM 64")
    for q, lateral, eps in [
        (.45, gt, (1.,1.,1.,1.)), (2., gt, (1.,1.,1.,1.)),
        (4., .004, (1.,1.,1.,1.)), (2.3,.013,(1.2,2.1,.8,1.3))
    ]:
        lower, upper = secular_bracket(q, lateral, gz, eps=eps)
        coarse = fem_minimum(q,lateral,gz,32,eps)
        fine = fem_minimum(q,lateral,gz,64,eps)
        extrapolated = (4*fine-coarse)/3
        assert lower-2e-7 <= extrapolated <= upper+2e-7
        assert abs(fine-extrapolated) < 2e-4
        print(f"{q:3.2f} {lateral:.3f}   [{lower:.9f}, {upper:.9f}]    "
              f"{coarse:.9f}     {fine:.9f}")
    thin = .004*4**2+math.tanh(4)/8
    assert thin < a
    print(f"stripe trial stiffness {thin:.8f} < {a}; small periodic side cutoff "
          f"{2*math.pi*math.sqrt(.004/a):.8f}")
    f = Fraction
    axial_upper = f(303,200)
    lateral = f(101,100)/(3*101**2)
    trial_upper = 25*lateral + f(1,100000)*axial_upper**2
    trial_upper += axial_upper**2/(100*axial_upper**2+25)
    assert f(1,101) > f(988,100000) > trial_upper
    assert axial_upper*(1-f(57,1000)**2/2)/f(57,1000) > 25
    print(f"axially nonuniform trial: upper {float(trial_upper):.10f}, "
          f"Landau threshold .0098800000, all thickness-constant modes >= {1/101:.10f}")
    first_order = (kappa-a)/2-1/4+1/6
    assert abs(first_order+1/30) < 1e-14
    print(f"sextic local-minimum counterexample: competing uniform energy {first_order:.8f}")


if __name__ == "__main__":
    main()
