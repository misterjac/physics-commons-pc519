"""Finite-mass certificate and exact quantum reduction of the 2x2 displacive film."""
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import zeta

S, M, U = 128.0, 4.0, 1.0
ARG = math.sqrt(2)*math.pi/4
MU = 1 + (2/math.pi)**4*S*math.tanh(ARG)/ARG - 8
MU0 = S-7


def variance_bound(mass, temperature):
    freq = math.sqrt(MU/mass)
    return 0.5/math.sqrt(mass*MU)/math.tanh(freq/(2*temperature))


def sign_floor(mass, temperature=1.1):
    return 1-4*variance_bound(mass,temperature)-16*(8/MU0)**2


def slope(chi):
    return 2*S*(1-S*chi)/(1+S*chi)


def spectrum(load, h, temperature, dx, levels=96, width=None):
    if width is None:
        width = 8.5 if load == 0 else 2.4
    x = np.arange(-round(width/dx)+1,round(width/dx))*dx
    stiff = 1/(2*M*dx**2)
    pot = (1+load)*x*x/2 - 2*(np.logaddexp(2*x,-2*x)-math.log(2)) - 2*h*x
    energy, psi = eigh_tridiagonal(pot+2*stiff,np.full(len(x)-1,-stiff),
                                   select="i",select_range=(0,levels-1),lapack_driver="stebz")
    prob=np.exp(-(energy-energy[0])/temperature)
    prob/=prob.sum()
    density=np.einsum("ij,j,ij->i",psi,prob,psi)
    mean=np.sum(x*density)
    moments=np.einsum("ia,i,ib->ab",psi,x,psi)
    dE=energy[None,:]-energy[:,None]
    coeff=np.empty_like(dE)
    resolved=abs(dE)>1.e-7
    np.divide(prob[:,None]-prob[None,:],dE,out=coeff,where=resolved)
    np.copyto(coeff,(prob[:,None]+prob[None,:])/(2*temperature),where=~resolved)
    chi=np.sum(coeff*moments**2)-mean*mean/temperature
    equal_time=(np.sum(x*x*density)-mean*mean)/temperature
    assert prob[-1] < 2e-12
    tail = np.sum(density[abs(x) > 2+dx/4]) + .5*np.sum(density[np.abs(abs(x)-2) < dx/4])
    return mean/2,chi,equal_time,tail,density.min(),density[len(x)//2]/density.max()


def isolated_order_certificate(mass):
    gamma = 4/(12*mass)
    delta = math.sqrt((1-2*gamma)**(-.5) - 2*(1-gamma)**(-.5) + 1)
    if 16*delta < 1:
        rooted = delta/(1-16*delta)
    else:
        y = 1/8
        assert delta*(1+y)**3 < y
        rooted = delta*(1+y)**4
    alpha = 2-2*rooted
    t = 3*math.exp(-alpha)
    rho = 2*t**4*(2-t*t)/(3*(1-t*t)**2)
    order = 2*(1-2*rho)-2*math.sqrt(2/math.pi)*rooted
    assert t < 1
    assert abs(rho-sum(k*3**(k-1)*math.exp(-alpha*k) for k in range(4,100,2))) < 1e-12
    return delta, rho, order


def fixed_charge_check():
    # A metal with fixed total charge can redistribute charge within each face.
    # Thus only the uniform eigenvalue changes from S to 2*S.
    uniform_curvature = 1+2*S-8
    charge_limit = 1/16
    mean_limit = 2*S*charge_limit/uniform_curvature
    print("Independently charge-clamped film: all lateral areas, |q| <= 1/16.")
    for label, var in (("classical", 1.1/MU), ("quantum m=4", variance_bound(4,1.1))):
        mean_sech = 1-4*var-16*mean_limit**2
        chi_min = 1/(1+2*S-8*mean_sech)
        layer_upper = 2*S*(1-2*S*chi_min)
        device_lower = 4*S*(1-S/uniform_curvature)
        assert layer_upper < 0 < device_lower
        print(f"  {label}: |mean p| <= {mean_limit:.7f}; dV_FE/dq <= {layer_upper:.7f}; "
              f"dV/dq >= {device_lower:.7f}.")
    for q in (0.,charge_limit/2,charge_limit):
        h = 2*S*q
        dq = 0.000002
        ref = spectrum(2*S, h, U, .0025)
        slope = 2*S*(1-2*S*ref[1])
        def drops(charge):
            mean = spectrum(2*S, 2*S*charge, U, .0025)[0]
            return 2*S*(charge-mean)
        secant = (drops(q+dq)-drops(q-dq))/(2*dq)
        coarser = spectrum(2*S, h, U, .005)
        assert abs(slope-secant)<2e-6 and abs(coarser[1]-ref[1])<2e-7
        assert slope <= layer_upper and slope+2*S >= device_lower
        print(f"  2x2 m=4, q={q:.5f}: dV_FE/dq={slope:.7f}, voltage secant={secant:.7f}.")


def local_polarization_check():
    # One coordinate in each continuum Green-kernel mixture component has a
    # Laplace law. Its absolute first moment equals the component length.
    thickness = .25
    first_moment = 14*zeta(3, 1)*thickness/math.pi**3
    odd = 2*np.arange(8192)+1
    partial = np.sum(16*thickness/(math.pi*odd)**3)
    assert 0 < first_moment-partial < 1e-9
    diag = S*(1-2*first_moment)
    curvature = 1+2*diag-S-8
    variance = .5/(M*curvature)**.5/math.tanh(math.sqrt(curvature/M)/(2*1.1))
    print(f"Positive electrostatic patch kernel: diagonal >= {diag:.8f}, "
          f"full potential lower curvature >= {curvature:.8f}.")
    for label, h, k, fixed_q in (("fixed voltage", 8., S, False),
                                 ("fixed charge", 16., 2*S, True)):
        mean = h/(k-7)
        rms = math.sqrt(variance+mean**2)
        tail = 2*math.exp(-(1-mean)**2/(2*variance))
        chi = 1/(1+k-8*(1-4*variance-16*mean**2))
        derivative = 2*S*(1-2*S*chi) if fixed_q else slope(chi)
        assert rms < .205 and derivative < -5.34 and tail < .00002
        print(f"  {label}: one-ion RMS <= {rms:.7f}; Pr(|p_e| >= 1) <= {tail:.7e}; "
              f"dV_FE/dq <= {derivative:.7f}.")
    # Independent finite-device check of the area-uniform Lipschitz bound
    # on M'(h), the Kubo susceptibility.
    dh = .02
    left = spectrum(S, 4-dh, U, .0025)
    centre = spectrum(S, 4., U, .0025)
    right = spectrum(S, 4+dh, U, .0025)
    susceptibility_derivative = (right[1]-left[1])/(2*dh)
    mean_curvature = (right[0]-2*centre[0]+left[0])/dh**2
    lip = 64/curvature**3
    assert abs(mean_curvature-susceptibility_derivative)<1e-7
    assert abs(susceptibility_derivative)<lip
    print(f"  area-uniform |d chi/dh| bound {lip:.8f}; 2x2 at h=4: "
          f"Kubo difference {susceptibility_derivative:.8f}, mean curvature {mean_curvature:.8f}.")


def main():
    v=variance_bound(M,1.1)
    sech=sign_floor(M)
    chi_min=1/(1+S-8*sech)
    m_threshold=brentq(lambda m:sign_floor(m)-1/8,0.2,10.)
    print("Finite-mass displacive film, dimensionless hbar=1.")
    print(f"All lateral areas, 0.9 <= kBT <= 1.1, |h| <= 8: m > {m_threshold:.6f} suffices.")
    print(f"m=4: equal-time variance bound {v:.7f}; sech^2 >= {sech:.6f};"
          f" static chi >= {chi_min:.9f}; dV_FE/dq <= {slope(chi_min):.6f}.")
    # Discretize the free loop with M_tau beads; its equal-time comparator tends to v_q.
    estimates=[]
    for beads in (32,128,512):
        temp=1.1
        modes=np.arange(beads)
        est=temp*np.sum(1/(MU+4*M*(temp*beads)**2*np.sin(np.pi*modes/beads)**2))
        estimates.append(est)
    assert all(x < v+1e-12 for x in estimates) and abs(estimates[-1]-v)<1e-6
    print("Harmonic Trotter equal-time comparison (32,128,512 beads):"
          +" ".join(f"{e:.8f}" for e in estimates))
    print("2x2 exact optical reduction, kBT=1: field h, static Kubo chi, beta equal-time"
          " uniform-mode variance, dV_FE/dq, finite-difference chi.")
    for h in (0.,4.,8.):
        ref=spectrum(S,h,U,.005)
        fine=spectrum(S,h,U,.0025)
        step=.001
        direct=(spectrum(S,h+step,U,.0025)[0]-spectrum(S,h-step,U,.0025)[0])/(2*step)
        assert abs(fine[1]-direct)<1e-8 and abs(ref[1]-fine[1])<2e-6 and fine[1]>chi_min
        print(f"{h:4.1f} {fine[1]:.9f} {fine[2]:.9f} {slope(fine[1]):.6f} {direct:.9f}")
    bare=spectrum(0,0,U,.005)
    coarse=spectrum(0,0,U,.01)
    wider=spectrum(0,0,U,.005,levels=128,width=10)
    assert abs(bare[3]-wider[3])<3e-6
    large=spectrum(S,8,U,.0025,levels=128,width=2.8)
    assert abs(large[1]-fine[1])<2e-8
    assert bare[3]>.95 and abs(bare[3]-coarse[3])<.001 and bare[5]<.01
    print(f"Same finite-mass bare 2x2 film: Pr(|mean p|>1)={bare[3]:.6f};"
          f" central density / peak density={bare[5]:.6f}.")
    for mass in (4.,100.):
        delta,rho,order=isolated_order_certificate(mass)
        heavy_chi=1/(1+S-8*sign_floor(mass))
        assert order>1.1226 and slope(heavy_chi)<-1.58089
        print(f"Infinite isolated 2D film, m={mass:g}, kBT=1: local activity <= {delta:.8f},"
              f" Peierls contour probability <= {rho:.8f}, spontaneous p >= {order:.7f}.")
        print(f"Same m={mass:g} in the loaded film: dV_FE/dq <= {slope(heavy_chi):.7f}"
              " at all stated biases and temperatures.")
    fixed_charge_check()
    local_polarization_check()


if __name__=="__main__":
    main()
