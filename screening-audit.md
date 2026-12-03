# Independent audit of semiconductor screening

## Continuum check

I recomputed the screened axial response using a variational mesh on \(x=z/h\), with piecewise linear \(p,D\), trapezoidal mass weights and Dirichlet \(D(0)=D(1)=1\). There was no fitted parameter and no trigonometric solution in this calculation. With mass matrix \(W\) and dimensionless stiffness matrix \(S\), the two diagonal blocks of the Hessian per unit thickness are \((1/\epsilon-a)W+g_z S/h^2\) and \(W/\epsilon+S/(\chi h^2)\); the cross block is \(-W/\epsilon\). The inverse layer slope is \(-ah\int_0^1p(x)dx\).

| Effective density (cm⁻³) | Slope, 500 intervals (m²/F) | Slope, 8,000 intervals (m²/F) |
|---:|---:|---:|
| \(10^{17}\) | −0.73225829 | −0.73225834 |
| \(3\times10^{17}\) | −0.75817526 | −0.75817545 |
| \(10^{18}\) | −0.86892491 | −0.86892602 |

For lateral wavenumber \(1/h\) at the largest density I chose \(p=\cos(1.397z/h)\), eliminated a piecewise linear electric potential separately with the dielectric Dirichlet-to-Neumann boundary term, and included both polarization gradients. The trial stiffness was 1.408838 and 1.408841 million m/F at 500 and 8,000 intervals. Both lie below \(a=1.44\) million m/F. These numerical results independently check the sign and scale. The analytical trial bound in the [screening proof](screening.md) certifies the strict inequality in the continuum. For uniform local coefficients, a freely equilibrating axial volume charge and continuous local constitutive law, uniform \(p\) forces constant \(E,D\) and hence \(E=0\). The material data are bulk-model inputs and trap estimates from other specimens. A trap concentration by itself cannot be inserted as a measured compressibility of the proposed capacitor. [Material assumptions](material.md) · [Bulk parameter source](https://doi.org/10.1103/PhysRevApplied.18.024045) · [Film experiments](https://doi.org/10.1134/S1063784209110127)

## A conducting two-cell limit with equal polar distortions

A finite compressibility along the normal can coexist with exactly equal **cell-scale** soft distortions. Consider two identical cells of thickness \(h/2\), each with one structural soft mode \(p_i\). Mobile charge can transfer between planes at their centres \(z=h/4,3h/4\). The equilibrium sheet charges are \(+\sigma,-\sigma\) and the transfer energy per area is \(\sigma^2/(2K)\), \(0<K<\infty\). The exterior contacts are blocking. The normal displacement takes the value \(q\) outside these planes and \(q+\sigma\) between them. Each cell samples equal thicknesses of the two displacement values. The electrostatic and lattice energy per area is
\[
 F=\frac{rq^2}{2}+\frac h2\sum_{i=1}^2 f(p_i)
 +\frac h{8\epsilon}\sum_{i=1}^2[(q-p_i)^2+(q+\sigma-p_i)^2]
 +\frac{\sigma^2}{2K}.
\]

Suppose \(f''\ge-a,\ \epsilon a<1\). At fixed \(q,\sigma\) each cell energy is the same strictly convex function of its own \(p_i\), forcing \(p_1=p_2=p\) at every minimizer. Optimizing over charge transfer then gives \(\sigma=-u(q-p)\), \(u=(h/2\epsilon)/(K^{-1}+h/2\epsilon)\), and a reduced energy \(hf(p)+\alpha(q-p)^2/2+rq^2/2\), with \(\alpha=(h/\epsilon)(1-u/2)>0\). For \(ha<\alpha r/(\alpha+r)\) the voltage-clamped energy is globally strictly convex, and
\[
 \frac{dV_{\rm FE}}{dq}=\frac{\alpha h f''(p)}{\alpha+h f''(p)}.
\]
There is a negative interval wherever \(f''(p)<0\). With \(h=\epsilon=r=K=1,\ f=-p^2/8+p^4/4\), the zero-bias slope is \(-5/14\). The exact interval is \(|q|<4/(5\sqrt{12})\) or \(|V|<19/(30\sqrt{12})\). For example \(V=0.1\) gives \(p_1=p_2=0.18914,\ q=0.14052,\ \sigma=0.01621\) and \(V_{\rm FE}=-0.04052\). The field differs inside each cell. The continuum no-go assumes a local law at every \(z\); the discrete mode responds to its cell-average field. This example represents equilibrated transfer within a finite blocking stack, without a steady through current. A lateral extension at the level of energy minimization allows periodic cells of side \(L\) with \(g_t(2\pi/L)^2>a\). Every nonzero lateral mode then costs more gradient energy than the most negative lattice curvature. The Maxwell and compressibility quadratic forms on these modes are nonnegative, so the uniform minimizer persists.

**Positive temperature in the two-mode device.** Put \(p=(p_1+p_2)/2,\ d=(p_1-p_2)/2\), and let \(B\) denote inverse thermal energy times device area in the chosen units. Integrating out \(q,\sigma\) under voltage clamp gives, up to \(p,d\)-independent terms,
\[
 G=\frac{mp^2}{2}+\frac{nd^2}{2}
    +\frac{p^4+6p^2d^2+d^4}{4}-jp,\qquad
 m=9/44,\quad n=3/4,\quad j=5V/11.
\]
The quartic is convex as the average of \((p+d)^4\) and \((p-d)^4\); \(G\) is strongly convex at all biases. The density is even in \(d\), so the two equilibrium mean cell distortions agree exactly. With \(C=d\langle q\rangle/dV=6/11+(5/11)^2B\operatorname{Var}(p)\), the layer slope \(1/C-1\) is negative if \(B\operatorname{Var}(p)>11/5\). Integration by parts and Cauchy–Schwarz give \(B\operatorname{Var}(p)\ge 1/\langle G_{pp}\rangle\). A sufficient test is \(3\langle p^2+d^2\rangle<1/4\). From \(B\langle pG_p\rangle=B\langle dG_d\rangle=1\) and \(jp\le mp^2/2+j^2/(2m)\),
\[
 3\langle p^2+d^2\rangle \le 3\left[(2/m+1/n)/B+(j/m)^2\right].
\]
At \(B=400,\ |V|\le0.05\), the right side is at most \(0.12038<1/4\). Thus the sign holds on the full finite interval at positive temperature. The measure has one maximum and allows ordinary instantaneous differences between cell coordinates, with \(\langle d^2\rangle\le1/(nB)\). This thermal calculation treats two collective structural modes. It does not assert elimination of atomic fluctuations in a macroscopic film or realization by Sn₂P₂S₆.

## What a charge measurement sees

For a neutral mobile volume charge \(\rho\) let \(D(z)=Q/A+\int_0^z\rho(t)dt\). Direct integration of \(E=(D-p)/\epsilon\) shows that the soft charge entering the terminal fluctuation identity must be replaced by
\[
 s_{\rm eff}=A\left(\bar p+\frac1h\int_0^h z\rho(z)\,dz\right).
\]
Charge neutrality makes the first moment origin independent. A charge-free interface and blocked electrode transfer alone do not eliminate this extra dipole. In the discrete example \(s_{\rm eff}/A=p-\sigma/2\), as a direct check of the sign. Interpreting a measured susceptibility as that of the structural coordinate alone requires excluding or independently calibrating the mobile contribution. None of the screened model calculations identifies that contribution, the layer slope and the equilibrium microscopic phase on one measured device. [Equilibrium observable](observables.md) · [Reported experiments](evidence.md) · [Alternative materials](alternative-materials.md)
