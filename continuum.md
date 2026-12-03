# A fixed-voltage slab with a globally stable uniform negative layer response

Consider an insulating uniaxial soft-mode ferroelectric (FE), \(0<z<h\), a linear dielectric (DE), \(h<z<H=h+d\), and ideal outer electrodes. All background permittivities \(\epsilon_{\alpha z},\epsilon_{\alpha t}\) (\(\alpha=f,d\)) are positive, absolute, and constant within each layer. The soft polarization \(p(x,y,z)\) points normal to the plates. Its prescribed local free-energy density is \(f(p)\); the gradient energy density is \((g_t|\nabla_t p|^2+g_z|\partial_zp|^2)/2\), with natural free polarization boundaries. The lateral directions are periodic, or unbounded with finite-energy perturbations of a uniform state. The bounds below are independent of both lateral periods. They do not model electrode edges, mobile charges, defects, elastically relaxing strains, unknown surface energies or arbitrary soft polarization rotation.

## Electrical ensemble and the uniform solution

At fixed \(V=\int_0^H E_z\,dz\) the potential values are \(0,-V\). Add the following electrical term to the FE local and gradient energies, maximizing over potentials with those boundary values:
\[
 {\cal E}_V[p]=\sup_\varphi\left\{\int_f p\,\partial_z\varphi
 -\tfrac12\int_{f+d}\big(\epsilon_z|\partial_z\varphi|^2+
 \epsilon_t|\nabla_t\varphi|^2\big)\right\}.                           \tag{1}
\]
Stationarity is Gauss's law for \({\bf D}=-\epsilon\nabla\varphi+p\hat z\,1_f\), with continuous potential and normal displacement at the internal interface. The supremum implements the fixed-voltage thermodynamic potential, including the electrode source. Write \(R=h/\epsilon_{fz}+d/\epsilon_{dz}\), \(s=1/(\epsilon_{fz}R)\) and
\[
 \kappa=\frac{1}{\epsilon_{fz}+h\epsilon_{dz}/d}.
\]
Subtract the zero-polarization background potential. Per lateral area (1) then has constant \(-V^2/(2R)\), linear term \(-sV\int_f p\) with the same area normalization, and a positive quadratic Maxwell term. For uniform \(p=P\), that term per FE volume is \(\kappa P^2/2\). The uniform equation of state and measured layer slope, with \(D\) the electrode charge per area, are
\[
 f'(P)+\kappa P=sV,\quad E_f=f'(P),\quad D=P+\epsilon_{fz} f'(P),\qquad
 \frac{dV_f}{dD}=\frac{h f''(P)}{1+\epsilon_{fz} f''(P)}.             \tag{2}
\]
For total charge \(Q\), divide this derivative by the electrode area. It is the sign of the latter quotient that matters. Assuming a uniform stationary solution without checking its spatial competitors would not suffice.

## A global bound for all three-dimensional variations

For a lateral Fourier wave vector of magnitude \(q\), the doubled electrical quadratic form on the axial amplitude \(u\) is
\[
 M_q[u]=\sup_{\phi(0)=\phi(H)=0}
 \left[2\operatorname{Re}\int_0^h\bar u\,\phi'
   -\int_0^H(\epsilon_z|\phi'|^2+\epsilon_t q^2|\phi|^2)\right].
\]
The trial potential linear from zero up to the interface and linear back to zero yields, on optimizing its complex interface value,
\[
 M_q[u]\ge \frac{h\kappa|\bar u_h|^2}{1+\ell^2 q^2},\qquad
 \ell^2=\frac{\epsilon_{ft}h+\epsilon_{dt}d}{3(\epsilon_{fz}/h+\epsilon_{dz}/d)},
 \qquad \bar u_h=h^{-1}\int_0^h u .
\]
Axial Poincaré gives \(\int|u'|^2\ge(\pi/h)^2\int|u-\bar u_h|^2\). Let \(\Lambda(q)\) be the lowest Rayleigh quotient of \(M_q[u]+g_z\|u'\|^2+g_t q^2\|u\|^2\), using the FE \(L^2\) norm. These two inequalities give
\[
 \Lambda(q)\ge g_t q^2+\min\!\left\{g_z\pi^2/h^2,\frac{\kappa}{1+\ell^2q^2}\right\}.     \tag{3}
\]
At \(q=0\) the exact form is \(M_0[u]=h\kappa|\bar u_h|^2+\epsilon_{fz}^{-1}\|u-\bar u_h\|^2\), so \(\Lambda(0)=\kappa\) regardless of \(g_z\). On a finite rectangular periodic device a separate simple sufficient condition is \(\kappa>a,\ g_t(2\pi/\max(L_x,L_y))^2>a\), where \(f''\ge-a\). It follows by using positivity of \(M_q\) at every nonzero allowed wave vector.

**Sharp stiffness threshold for the uniform lowest mode.** If \(g_z\pi^2/h^2\ge\kappa\), then the bottom over the unbounded plane, or over cells of every size, equals \(\kappa\) exactly when \(g_t\ge\kappa\ell^2\). Sufficiency follows from (3) and \((1+x)^{-1}\ge1-x\). For necessity, test the constant axial amplitude with nonzero \(q\). In layer \(\alpha\) of thickness \(t_\alpha\), set
\[
 Y_\alpha(q)=q\sqrt{\epsilon_{\alpha z}\epsilon_{\alpha t}}\,
 \coth\!\big(qt_\alpha\sqrt{\epsilon_{\alpha t}/\epsilon_{\alpha z}}\big).
\]
Solving the two Laplace problems gives \(M_q[1]/h=1/[h(Y_f+Y_d)]\). Its small-\(q\) expansion is \(\kappa-\kappa\ell^2 q^2+O(q^4)\). Arbitrarily small nonzero \(q\) therefore have a smaller quotient if \(g_t<\kappa\ell^2\). This is a threshold for retaining the *uniform* lowest mode. For \(a<\kappa\), stability can persist below this threshold.

More generally, with \(g_z\pi^2/h^2\ge\kappa\), a lower bound for \(\Lambda_*=\inf_q\Lambda(q)\) when \(0\le g_t<\kappa\ell^2\) is \(2\sqrt{\kappa g_t/\ell^2}-g_t/\ell^2\), obtained by minimizing (3). For any coefficients, if \(f''\ge-a\) everywhere and \(\Lambda_*>a\), the complete fixed-voltage functional is strongly convex in the FE \(L^2\) norm. The uniform stationary solution (2) is its unique global minimizer: subtract its vanishing first variation and bound the energy difference below by \((\Lambda_*-a)\|p-P\|^2/2\). Thus finite-amplitude domain patterns as well as infinitesimal fluctuations cost energy. This holds in every periodic cell and for finite-energy perturbations on the plane. On an infinite sheet the uniform configuration specifies an energy density, not an integrable total background energy. The area-independent inequality excludes a periodic texture of any wavelength from reducing that density; it does not assert uniqueness among configurations differing on a set of zero areal density solely in the energy-per-area sense.

For \(f=-aP^2/2+bP^4/4,\ b>0\), the exact zero-bias global criterion on periodic cells is \(\Lambda_*\ge a\), with \(q\) restricted to their allowed wave vectors; on the plane use all \(q\). At equality the positive quartic still gives strict energy increase for any nonzero finite-energy competitor. If \(\Lambda_*<a\), a sufficiently small multiple of a negative quadratic direction lowers energy since its negative quadratic term dominates its quartic term. On the plane a transverse Fourier packet near a strict violating \(q\) provides an \(L^2\) perturbation: the Rayleigh quotient of any fixed smooth axial trial is continuous in \(q\), and the packet may be smooth with bounded amplitude. If \(\Lambda_*>a\) then \(\kappa>a\) and \(1-\epsilon_{fz}a>0\); (2) gives an open interval \(|P|<\sqrt{a/(3b)}\) with negative FE slope and positive total capacitance. Strict convexity precludes additional metastable branches in this prescribed continuum energy.

A genuine vector extension allows an independent transverse polarization \({\bf t}\) with density \(|{\bf t}|^2/(2\chi_t)\), \(\chi_t>0\), coupled as \({\bf t}\cdot\nabla_t\varphi\) in (1). Eliminating it adds \(\chi_t\) to \(\epsilon_{ft}\). Indeed completing the square in the joint saddle gives \({\bf t}=-\chi_t\nabla_t\varphi_*\) at the unique maximizing potential of the reduced problem; this pair satisfies both linear Euler equations. The reduced minimum for fixed \(p\) is attained there. Thus the results using the increased permittivity also cover unrestricted transverse fluctuations of these hard modes. Additional nonnegative transverse gradient terms vanishing in the uniform state preserve its global optimality. A further soft in-plane double well, interfacial mismatch or strain-driven phase transition requires its own stability check.

## Exact reduction retaining all thickness modes

For \(q>0\), minimize the electric field energy on the DE for fixed interface potential. This replaces it by \(Y_d(q)|\phi(h)|^2\). In the FE put \(\psi=\phi'\), \((J\psi)(z)=\int_0^z\psi(v)\,dv\). Completing the remaining supremum in (1) gives
\[
 M_q[u]=\langle u,A_q^{-1}u\rangle,\qquad
 A_q=\epsilon_{fz} I+\epsilon_{ft}q^2 J^*J+Y_d(q)|1\rangle\langle1| .
\]
Let \(c_q=\epsilon_{ft}q^2/Y_d(q)\). The complete orthonormal axial basis \(e_n(z)=N_n\cos(k_n z)\), \(n=0,1,\ldots\), is determined by
\[
 k_n\tan(k_nh)=c_q,\quad n\pi<k_n h<n\pi+\pi/2,\qquad
 N_n^{-2}=h/2+\sin(2k_nh)/(4k_n).
\]
In this basis the Maxwell eigenvalues are \(m_n=k_n^2/(\epsilon_{fz}k_n^2+\epsilon_{ft}q^2)\), increasing in \(n\). To verify, \((J^*J\psi)(z)=\int_z^h\int_0^r\psi(v)\,dv\,dr\); applying this to \(\cos(kz)\) and adding the rank-one term cancels the constant part precisely at the displayed roots. Completeness follows from the regular Sturm–Liouville problem \(e'_n(0)=0,\ e'_n(h)=-c_q e_n(h)\). In particular \(\Lambda(q)=g_tq^2+m_0\) exactly when \(g_z=0\). For any \(g_z\ge0\), \(g_tq^2+m_0\) is a lower bound; a pure \(e_0\) trial adds at most \(g_z\|e'_0\|^2\).

Although this basis has a Robin boundary condition, the physical polarization still has free boundaries. For every \(u\in H^1(0,h)\) its Robin *form* identity is \(\|u'\|^2=\sum k_n^2|\langle e_n,u\rangle|^2-c_q|u(h)|^2\). Put \(D_n=g_t q^2+g_zk_n^2+m_n\). The full form is diagonal minus this one boundary term times \(g_z\). Consequently for \(g_z>0\) the exact \(\Lambda(q)\) is the unique root below \(D_0\) of
\[
  1=g_z c_q\sum_{n=0}^{\infty}\frac{|e_n(h)|^2}{D_n-\Lambda(q)}.          \tag{4}
\]
This follows either by solving for the eigenvector coefficients or by Cauchy–Schwarz: for a trial level \(x<D_0\) the shifted form is nonnegative exactly when the right-hand side at \(x\) is at most one. The trace functional is continuous in the \(H^1\) form norm; the series tends to zero as \(x\to-\infty\), and diverges as \(x\uparrow D_0\). This handles all \(z\)-dependent perturbations and both lateral directions without assuming a stripe or a thickness-independent polarization. For \(N\ge2\) large enough that \(g_z(N\pi/h)^2\ge 2\max(x,0)\), terms with \(n\ge N\) on the right contribute at most \(4c_q h/[\pi^2(N-1)]\), since \(|e_n(h)|^2\le2/h\). Partial sums and this bound bracket the root. To test a positive-curvature level \(a\), only \(q<\sqrt{a/g_t}\) can fail if \(g_t>0\).

## Stable and unstable witnesses

Use length units \(h=d=1\), all four permittivities one, and \(f=-0.4P^2/2+P^4/4\). Then \(\kappa=1/2,\ \ell^2=1/3\). Take \(g_z=0.1,\ g_t=0.2\). Since \(0.1\pi^2>1/2\) and \(0.2>1/6\), the global curvature margin is exactly \(0.1\) at zero bias. The global equilibrium is uniform on every cell. The full negative-layer interval in these units is \(|V|<2(0.1+0.4/3)\sqrt{0.4/3}\). At the origin \(dV_f/dD=-2/3,\ dV/dD=1/3\). For example length unit 5 nm, permittivity unit \(50\epsilon_0\) and polarization unit \(0.2\ {\rm C\,m^{-2}}\) define SI counterparts unambiguously; \(g\) is in units of length squared divided by permittivity, and the voltage unit is polarization times length divided by permittivity. These parameters are an illustrative constitutive model.

Keep all parameters except \(g_t=0.004\). For \(q=4\), the admissible thickness-constant perturbation has quadratic stiffness \(0.004(4)^2+\tanh(4)/8<0.19<0.4\), although the uniform model still predicts the same negative layer slope and positive stack capacitance. Thus there are energy-lowering lateral modes on a cell with side \(\pi/2\), and on the plane. On a sufficiently small periodic device the first nonzero \(q\) has \(g_t q^2>0.4\), e.g. both side lengths below \(2\pi/10\). There the homogeneous branch is globally stable again, for the quartic model specified here.

A thickness-dependent instability can defeat even an exhaustive search among *all* thickness-constant lateral textures. Set \(h=d=1\), \((\epsilon_{fz},\epsilon_{ft},\epsilon_{dz},\epsilon_{dt})=(100,1,1,0.01)\), \(a=0.00988,\ b=1,\ g_z=10^{-5},\ g_t=\kappa\ell^2=1.01/(3\cdot101^2)\). The tent-potential bound on every thickness-constant mode gives stiffness at least \(\kappa=1/101>0.0099\) for every \(q\). Thus the minimizer is globally uniform even against arbitrary finite-amplitude variations in the thickness-constant subspace. At \(q=5\), however, \(c_q=50\tanh(1/2)<25\). Write \(K=303/200\); since \(\pi/2-K<0.057\), \(K\tan K>K(1-0.057^2/2)/0.057>25\), so \(k_0<K\). The normalized Maxwell eigenfunction \(e_0\) has \(\|e'_0\|^2<k_0^2\) by the Robin form identity. Its full trial stiffness is therefore bounded above by
\[
 25g_t+10^{-5}K^2+\frac{K^2}{100K^2+25}
 =\frac{1217366215691743}{123392508000000000}<0.009866<a.
\]
At zero bias the exact minimizer must break uniformity on a cell admitting this wave vector. The numerical interval in (4) is unnecessary for this strict counterexample.

Global constitutive curvature also matters. Change the local density to \(f=-0.4P^2/2-P^4/4+P^6/6\) in the *stiff* device. Every infinitesimal zero-bias modulation still has positive curvature. Yet even the constant \(P=1\) has reduced energy per FE volume \(0.05-1/4+1/6=-1/30\) relative to \(P=0\). Linear stability alone would therefore misidentify a metastable negative-response state as a global equilibrium.

## What the comparison establishes

Ravindran, Ravikumar and Khan already proposed a critical domain-wall parameter and lateral-size-independent stabilization. Their IEEE paper appeared in 2023; the arXiv deposit is dated May 2026. Their multidomain calculation treats an FE sandwiched between DE layers, uses an effective Curie temperature inferred from emergence of a domain width, and reports numerical results for a perovskite-inspired superlattice. Equations (1)–(4) here concern an electrode/FE/DE/electrode boundary value problem. They give a finite-amplitude global inequality and a controlled all-thickness-mode test for this geometry. The stiffness threshold for the *lowest mode to be uniform* is distinct from a critical stiffness for stability at a given operating temperature. [Ravindran, Ravikumar and Khan, sections II–III](https://arxiv.org/html/2605.26536)

The model assumes \(f\) is a local constrained free energy for a resolvable soft polarization, with all omitted stabilizing and destabilizing physics accounted for in the chosen coefficients. A double well obtained solely as a transition barrier for discrete locally saturated switching units does not supply that input. Imaging wall-localized negative response in a mixed-domain state also does not verify the uniform solution here. These are substantive issues for applying (2) to a particular stack. [Alam et al.](https://arxiv.org/abs/2404.13138) · [Kittl et al.](https://arxiv.org/abs/2003.00424) · [Yadav et al.](https://doi.org/10.1038/s41586-018-0855-y)
