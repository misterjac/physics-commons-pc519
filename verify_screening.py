"""Linear and finite-bias checks for a blocking film with mobile carriers at equilibrium."""

import math

import numpy as np
from scipy.integrate import simpson, solve_bvp


EPS0 = 8.8541878188e-12
QEL = 1.602176634e-19
KT = 1.380649e-23*336
H, D = 500e-9, 5e-9
EF, ED = 7*EPS0, 200*EPS0
A, B, C = 1.44e6, 9.40e8, 5.11e10
GT = 2e-10
KABS = A/(1-EF*A)
PSTAR = math.sqrt(2*A/(3*B+math.sqrt(9*B*B+20*C*A)))
DSTAR = PSTAR + EF*PSTAR*(-A+B*PSTAR**2+C*PSTAR**4)


def quantities(displacement):
    p = displacement.copy()
    for _ in range(6):
        field = p*(-A+B*p**2+C*p**4)
        curvature = -A+3*B*p**2+5*C*p**4
        p -= (p+EF*field-displacement)/(1+EF*curvature)
    field = p*(-A+B*p**2+C*p**4)
    curvature = -A+3*B*p**2+5*C*p**4
    assert np.max(abs(p+EF*field-displacement)) < 1e-14
    return p,field,curvature/(1+EF*curvature)


def profile(charge, chi):
    u = np.linspace(.5, 1, 101)
    def rhs(x, z):
        _, e, ep = quantities(z[0])
        return np.vstack((z[1], H**2*chi*e, z[3], H**2*chi*ep*z[2]))
    def boundary(left,right):
        return np.array([left[1],right[0]-charge,left[3],right[2]-1])
    initial = np.zeros((4,len(u)))
    initial[0] = charge
    initial[2] = 1
    sol = solve_bvp(rhs,boundary,u,initial,tol=2e-11,max_nodes=5000)
    assert sol.success
    u = np.linspace(.5,1,1001)
    disp,_,w,_ = sol.sol(u)
    p,e,ep = quantities(disp)
    vf = 2*H*simpson(e,x=u)
    slope = 2*H*simpson(ep*w,x=u)
    return p,vf,slope


def floor(chi):
    a0 = EF+H*ED/D+4*H*H*chi/math.pi**2
    b = 4*EF*H*H/math.pi**2+H*ED*D/3
    k = 1/a0
    ratio=GT/(b*k*k)
    return k if ratio>=1 else k*math.sqrt(ratio)*(2-math.sqrt(ratio))



def finite_gradient(chi, gz):
    ab = 1-EF*A
    ell = ab+chi*gz
    rad = math.sqrt(ell**2+4*EF*gz*chi*A)
    fast = math.sqrt((ell+rad)/(2*EF*gz))
    slow = math.sqrt(2*chi*A/(ell+rad))
    angle = slow*H/2
    ratio = slow*math.sin(angle)/(fast*math.tanh(fast*H/2))
    norm = (ab+EF*gz*slow**2)*math.cos(angle)+(ab-EF*gz*fast**2)*ratio
    upper = (1+ratio)/norm
    # The mean electric field equals -a times the mean p in linear response.
    sinc = math.sin(angle)/angle if angle else 1
    pmean = (sinc+ratio*math.tanh(fast*H/2)/(fast*H/2))/norm
    return upper, -A*H*pmean


def texture_upper(chi):
    from scipy.optimize import brentq
    qh = 1.
    yd = ED*qh/math.tanh(qh*D/H)
    v = EF*qh**2+chi*H**2
    t = brentq(lambda u:u*math.tan(u)-v/yd, 0, math.pi/2-1e-8)
    upper_t = 1.396
    assert t < upper_t and upper_t*math.tan(upper_t)>v/yd
    return (GT*qh**2+5e-10*upper_t**2)/H**2+upper_t**2/(EF*upper_t**2+v)

def main():
    print('SPS bulk parameter design, equilibrated neutral blocking mobile charge; n_eff is a model input')
    print('n_eff/cm^-3  all-mode floor/Mm F^-1  small-signal P_center/P_surface  dV_FE/dq at zero / m²F^-1')
    for n in (0., 1e16, 1e17, 3e17, 1e18):
        chi = QEL**2*n*1e6/KT
        x = H*math.sqrt(chi*KABS)/2
        factor = math.tan(x)/x if x else 1
        lower = floor(chi)
        if n < 1e18:
            assert lower > A
        else:
            assert texture_upper(chi) < A
        p,vf,slope = profile(0.,chi)
        lin = -H*KABS*factor
        assert max(abs(p))==0. and vf==0. and abs(slope-lin)<1e-9
        print(f'{n:10.1e}          {lower/1e6:10.6f}                   {1/math.cos(x):11.7f}                 {lin:11.7f}')
        q = .6*DSTAR*math.cos(x)
        p,vf,slope = profile(q,chi)
        _,vp,_=profile(q+1e-7,chi)
        _,vm,_=profile(q-1e-7,chi)
        assert abs(slope-(vp-vm)/2e-7)<2e-7 and slope<0<D/ED+slope
        relative = p[0]/p[-1]-1
        bound = (1/math.cos(x)-1)/(1-EF*A)
        assert -.00000001 <= relative <= bound+1e-10
        print(f'  q={q:.7f} C/m², computed layer={vf*1e3:.5f} mV, nonuniformity={100*relative:.4f}%, certified <= {100*bound:.4f}%')
        upper, screened_slope = finite_gradient(chi,5e-10)
        qcert = PSTAR/upper
        print(f'  With finite axial stiffness: allowed q < {qcert:.7f} if stable, maximum relative spread <= {100*(upper-1):.4f}%, true zero-bias slope {screened_slope:.7f} m²/F')
        if n == 1e18:
            print(f'  Lateral mode of wavelength 2*pi*h has stiffness < {texture_upper(chi)/1e6:.6f} Mm/F < {A/1e6:.6f}: uniform base is unstable.')
    for tolerance in (.01,.05,.10):
        x = math.acos(1/(1+tolerance*(1-EF*A)))
        n = 4*x*x*KT/(QEL**2*H**2*KABS)/1e6
        print(f'Finite-bias sufficient n_eff for <= {tolerance:.0%} relative variation: {n:.6e} cm^-3')


if __name__ == '__main__':
    main()
