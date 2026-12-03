"""Evaluate the ideal SPS-based slab and a passive-load/microscopic calibration check."""

import math
from itertools import product

EPS0 = 8.8541878188e-12
ALPHA = 1.44e6
BETA = 9.40e8
GAMMA = 5.11e10
H = 500e-9
D = 5e-9
EF = 7*EPS0
GT = 2e-10


def floor(h, d, ef, ed, gt):
    a0 = ef + h*ed/d
    b = 4*ef*h*h/math.pi**2 + h*ed*d/3
    kappa = 1/a0
    ratio = gt/(b*kappa*kappa)
    return kappa if ratio >= 1 else kappa*math.sqrt(ratio)*(2-math.sqrt(ratio))


def branch(h, d, ef, ed, a, beta, gamma):
    # Positive solution of 5 gamma v^2 + 3 beta v = a, v=P^2.
    v = 2*a/(3*beta + math.sqrt((3*beta)**2 + 20*gamma*a))
    p = math.sqrt(v)
    field = p*(-a + beta*v + gamma*v*v)
    q = p+ef*field
    layer = field*h
    r = d/ed
    slope = -h*a/(1-ef*a)
    return p, q, layer, layer+r*q, slope, r/(r+slope)


def main():
    h, d = H, D
    a = ALPHA
    print('Ideal [Sn2P2S6 bulk-coefficient film / linear dielectric], T0-T=1 K')
    for epsr in (9, 100, 200):
        ed = epsr*EPS0
        bound = floor(h, d, EF, ed, GT)
        p, q, vf, v, slope, gain = branch(h,d,EF,ed,a,BETA,GAMMA)
        print(f'DE eps_r {epsr:3d}: all-mode lower floor {bound/1e6:.5f} Mm/F; gain {gain:.6f}; |V| < {v:.6f} V, V_FE(endpoint) {vf*1e3:.5f} mV')
        assert bound > a and gain > 1 and v > 0 and vf < 0
        # Independently solve the positive-charge problem near each tested endpoint.
        for mul in (0., .45, .90):
            c = p*mul
            def volt(x):
                field = x*(-a + BETA*x*x + GAMMA*x**4)
                charge = x+EF*field
                return charge,h*field,h*field+d/ed*charge
            lo,hi = volt(c-1e-8),volt(c+1e-8)
            dy = [(r-l)/2e-8 for r,l in zip(hi,lo)]
            f2 = -a+3*BETA*c*c+5*GAMMA*c**4
            assert abs(dy[1]/dy[0]-h*f2/(1+EF*f2)) < 2e-8
            assert dy[1]<0<dy[0] and dy[2]>0
    hmax, dmin, dmax = 510e-9, 4.9e-9, 5.1e-9
    # Parameter sensitivity, not sample confidence intervals.
    efmax, edmax, gtmin = 9*EPS0, 210*EPS0, 3e-11
    a0 = efmax + hmax*edmax/dmin
    b = 4*efmax*hmax*hmax/math.pi**2 + hmax*edmax*dmax/3
    kappa = 1/a0
    ratio = gtmin/(b*kappa**2)
    robust_floor = kappa if ratio>=1 else kappa*math.sqrt(ratio)*(2-math.sqrt(ratio))
    amax = 1.60e6*1.1
    assert robust_floor > amax
    min_gain, max_gain = math.inf, 0
    for h,d,ef,ed,a in product((490e-9,510e-9),(dmin,dmax),(6*EPS0,efmax),(190*EPS0,edmax),(.9*1.44e6,amax)):
        gain = branch(h,d,ef,ed,a,BETA,GAMMA)[-1]
        min_gain, max_gain = min(min_gain,gain), max(max_gain,gain)
    print(f'Explicit parameter box: all-mode floor >= {robust_floor/1e6:.6f} Mm/F, worst Landau curvature magnitude <= {amax/1e6:.6f} Mm/F')
    print(f'Zero-bias dielectric voltage gain range {min_gain:.6f} to {max_gain:.6f}')
    # The worst apparent volume density that would supply charge equal to a fraction of signal.
    p,q,vf,v,s,g=branch(H,D,EF,200*EPS0,a=ALPHA,beta=BETA,gamma=GAMMA)
    qe=1.602176634e-19
    trap_low, trap_high=1e23, 3e23  # experimental trap estimate, per cubic metre
    for n in (trap_low,trap_high):
        print(f'Max areal charge from {n/1e6:.0e} cm^-3 over 0.5 um: {qe*n*H:.6f} C/m², {qe*n*H/q:.3f} times calculated endpoint electrode charge')
    print(f'Endpoint |P|={p:.9f} C/m², |Q|/area={q:.9f} C/m², slope at 0={s:.6f} m²/F')


if __name__ == '__main__':
    main()
