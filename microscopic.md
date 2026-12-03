# An anharmonic displacive lattice at positive temperature

This model has an equilibrium ferroelectric phase when short-circuited by ideal electrodes. Adding an ordinary dielectric between the film and one electrode produces a spatially homogeneous phase with a negative charge derivative of the layer voltage. The proof includes all allowed lateral displacement modes, a finite temperature and bias interval, and a bound on the probability of a polar region. The material Hamiltonian is an explicit effective interionic potential. Its parameters are not fitted to a particular compound.

## A microscopic displacement is the electrical observable

Put one scalar normal displacement, proportional to a dipole density $p_e$, in each square atomic footprint of side $a$. These footprints are centered on the *bonds* $e$ of a square lattice rotated through 45°. Each structural vertex $i$ touches $z=4$ bonds. Write $B_{ie}=1$ if bond $e$ touches vertex $i$, zero otherwise. Use a periodic film with $n$ dipoles and $n/2$ vertices. The same potential and local parameters apply with or without the dielectric. In energy units per cell it is

\[
 H_0(p)=\frac c2\sum_e p_e^2-u\sum_i\log\cosh\!\left[\frac gu(Bp)_i\right],\qquad c,u,g>0. \tag{1}
\]

This smooth finite-range anharmonic potential is bounded below, with quadratic growth at infinity. The constant $u$ is a material energy, independent of $T$. The coordinates $p_e\in\mathbb R$ comprise all its polar states. A harmonic inertial term can be integrated out in the classical equilibrium ensemble. The model describes a uniaxial soft mode, uniform through one active layer. It allows unrestricted changes of amplitude and sign from one lateral cell to the next.

**Spontaneous order in the isolated material.** Place the layer between ideal, directly contacting shorted electrodes. A perpendicular polarization uniform through its thickness has only surface bound charge. The contact electrodes can screen both faces pointwise. The electrostatic solution in the film has zero field even for varying $p_e$. At the particular positive temperature $k_BT=u$, expanding each cosh introduces summation indices $\tau_i=\pm1$. Conditional Gaussian integration over the bond $e=(i,j)$ gives a factor proportional to

\[
 \exp\!\left[\frac{g^2}{2cu}(\tau_i+\tau_j)^2\right]
   \propto \exp\!\left[\frac{g^2}{cu}\tau_i\tau_j\right].
\]

Thus the partition function is exactly that of the square-lattice Ising ferromagnet with dimensionless coupling $J=g^2/(cu)$. A uniform source for $p$ biases $\tau$ with the same sign. The conditional mean displacement is $g(\tau_i+\tau_j)/c$. Taking the lateral thermodynamic limit before removing the symmetry-breaking field yields two states with

\[
 \langle p_e\rangle_\pm=\pm\frac{2g}{c}[1-\sinh(2J)^{-4}]^{1/8},\qquad
 J>\tfrac12\log(1+\sqrt2).                                             \tag{2}
\]

For $g=c=u=1$ the spontaneous dipole is ±1.99855. This establishes order at the same positive temperature used in the stack calculation. It is an extended two-dimensional ferroelectric film under short-circuit conditions. The extra Ising indices are an exact integration identity. In (1) the ions move continuously and have no discrete switching variables. [Yang, exact spontaneous magnetization](https://journals.aps.org/pr/abstract/10.1103/PhysRev.85.808)

## All lateral Maxwell modes of a two-terminal stack

The active layer lies next to the bottom metal. The dielectric occupies the space to the top metal. Take both thicknesses equal to $t$, and both positive linear background permittivities equal to $\epsilon$ for simplicity. The film carries the additional polarization $p$. Within each footprint this surface polarization is constant. The only internal source for a lateral Fourier component is the interface sheet charge. At fixed electrode potentials, a component with wave number $k>0$ produces an interface potential $p(k)/[2\epsilon k\coth(kt)]$, by solving the two Dirichlet Laplace equations and matching normal displacement. The field-energy kernel is therefore

\[
 K(k)=S\frac{\tanh(kt)}{kt},\qquad K(0)=S.                           \tag{3}
\]

In dimensional energy units per area the stiffness is $S=t/(2\epsilon)$. With energy unit $U_*$, polarization unit $P_*$ and length unit $a$, multiply this physical stiffness by $a^2P_*^2/U_*$. The voltage unit is $V_*=U_*/(a^2P_*)$. In (5) let $V=V_{\rm phys}/V_*$, $p_e=P_e/P_*$ and $h=a^2P_* V_{\rm phys}/(2U_*)$. The physical source energy per unit dimensionless dipole is $U_*h$. Its ratio to thermal energy is $h/U$, where $U=k_BT/U_*$ in the numerical units. Thus a source $h=8$ equals eight thermal units at $U=1$, and the physical electrode bias is $16 V_*$. Positive background permittivities and a choice of these material scales realize any positive dimensionless $S$.

The exact matrix $K_{\rm cell}$ acting on the cell coordinates has eigenvalues

\[
 K_{\rm cell}(q)=\sum_{G} K(|q+G|)\prod_{j=x,y}\operatorname{sinc}^2[(q_j+G_j)a/2],  \tag{4}
\]

where $q\in[-\pi/a,\pi/a]^2$, $G$ runs through reciprocal lattice vectors and sinc means sin(x)/x. This follows by Fourier transforming the constant square patches and using Parseval. The squared weights sum to one. The term $G=0$ alone, using the monotonicity of tanh(x)/x, gives the area-independent floor

\[
 K_{\rm cell}\succeq K_* I,\qquad
 K_*=(2/\pi)^4 S\frac{\tanh(\sqrt2\pi t/a)}{\sqrt2\pi t/a}.
\]

In particular no uniform-polarization constraint is imposed by the calculation. The high-wave-number cutoff in the unknowns comes from specifying one ion coordinate per footprint. Their continuous square charge profiles still generate *all* reciprocal aliases in (4).

Writing $\bar p=n^{-1}\sum_ep_e$, the zero-mode uniform electric energy per cell at free surface charge density $q_f$ is $S(q_f-\bar p)^2+Sq_f^2-Vq_f$, where $V$ is the externally applied voltage in the polarization convention above. Eliminating $q_f$ gives the fixed-voltage Hamiltonian and mean observables

\[
 H_V=H_0+\tfrac12p^T K_{\rm cell}p-h\sum_ep_e+\mathrm{const}(V),\quad h=V/2,
 \qquad q_f=\frac{V+2S\langle\bar p\rangle}{4S},\quad V_F=V-2S q_f.   \tag{5}
\]

Here $V_F$ is the averaged field drop across the active slab. Gaussian thermal integration over the electrode charge gives the same mean relation as its elimination. Let $\chi=\partial_h\langle\bar p\rangle=\beta n\operatorname{Var}(\bar p)$. The measurable small-signal quantities are

\[
 \frac{dq_f}{dV}=\frac{1+S\chi}{4S}>0,\qquad
 \frac{dV_F}{dq_f}=2S\frac{1-S\chi}{1+S\chi}.                         \tag{6}
\]

The sign also applies to the derivative with respect to the total mean charge $Q=A q_f$ at fixed area $A$. This is a fixed-voltage equilibrium sweep plotting mean drop against mean external charge.

## Stability, the sign test and absence of macroscopic polar domains

Use energy units $U_*=1$, put $U=k_BT$, $\mu=c+K_*-2zg^2/u$, and $\mu_0=c+S-2zg^2/u$. Since $B\mathbf1=z\mathbf1$, $B^T\mathbf1=2\mathbf1$, $\lVert B\rVert^2=2z$. The Hessian obeys, at every displacement and every bias,

\[
 H_V''=cI+K_{\rm cell}-\frac{g^2}{u}B^T\operatorname{diag}\!\left(\mathrm{sech}^2[(g/u)Bp]\right)B
 \succeq L=cI+K_{\rm cell}-(g^2/u)B^TB\succeq\mu I.                 \tag{7}
\]

For $\mu>0$ the joint distribution is strongly log-concave. All its one-cell and block-mean marginals have a single peak. Translation and lattice rotation make all site means equal and the unique energy minimum uniform. At zero bias the marginal maximum is at zero by inversion. The Brascamp–Lieb inequality gives $\operatorname{Cov}(p)\preceq U L^{-1}$. Since the uniform mode of $L$ has eigenvalue $\mu_0$, it follows that $\chi\le1/\mu_0$ and $|\langle\bar p\rangle|\le |h|/\mu_0$. For any prescribed patch of $M$ cells, applying the covariance bound under linear tilts and integrating the logarithmic moment-generating function gives

\[
 \Pr\bigl(|\bar p_{\rm patch}-\langle\bar p\rangle|\ge d\bigr)
 \le 2\exp[-\mu M d^2/(2U)].                                          \tag{8}
\]

A large oppositely polarized patch is exponentially rare at fixed amplitude. Equally, a coherent sinusoidal texture has only bounded variance when projected on a unit-norm Fourier vector. At positive temperature an instantaneous atomic configuration has a spread of displacements. The equilibrium one-site distributions agree by symmetry and are unimodal. Equation (8) bounds the probability that a macroscopic region has a finite polarization different from this homogeneous mean. [Brascamp and Lieb, marginal and covariance inequalities](https://www.sciencedirect.com/science/article/pii/0022123676900045)

An *opposite* susceptibility inequality supplies the required negative layer slope. For $Y=\mathbf1^T\nabla H_V$, integration by parts gives $\langle Y\rangle=0$, $\operatorname{Cov}(\sum_e p_e,Y)=nU$ and $\langle Y^2\rangle=U\langle\mathbf1^T H_V''\mathbf1\rangle$. Therefore Cauchy–Schwarz implies

\[
 \chi\ \ge\ \frac{1}{S+c-(2zg^2/u)\langle\mathrm{sech}^2[(g/u)(Bp)_i]\rangle}.
                                                                            \tag{9}
\]

The factor $2z$ uses $n/2=2n/z$ vertices for $z=4$. Since $\mathrm{sech}^2x=1-\tanh^2x\ge1-x^2$, the covariance and mean bounds give

\[
 \langle\mathrm{sech}^2[(g/u)(Bp)_i]\rangle
 \ge 1-(g/u)^2\left[zU/\mu+z^2 h^2/\mu_0^2\right].                 \tag{10}
\]

Choose $c=g=u=1,\ t/a=1/4,\ S=128$. The floor is $K_*>15.2248$, $\mu>8.2248$ and $\mu_0=121$. Throughout $0.9\le U\le1.1$ and $|h|\le8$, (10) gives 0.39509, and (9) gives $\chi\ge0.00794664>1/128$. Thus $dV_F/dq_f\le-2.1791$ throughout that rectangle. The electrode capacitance remains strictly positive. The mean polarization has magnitude at most 0.06612, compared with the isolated value 1.99855 at $U=1$. Every finite periodic area obeys the bounds. Integrating between two biases before taking any lateral thermodynamic limit preserves the strictly negative secant bound and a single-valued Lipschitz equilibrium response as a function of applied voltage. Equations (7)–(8) also apply to long-wavelength fluctuations in those limits.

The argument is robust to a change in the local potential. For example let the intrinsic site energy be $-rp_e^2/2+b p_e^4/4$ and add a positive lattice-gradient term, so that $A(q)$ includes this term and (4), with $A(0)=S$. If $m=\inf_q[A(q)-r]>0$, the same integration by parts gives $1/[S-r+3b\langle p_e^2\rangle]\le\chi\le1/(S-r)$, with $\langle p_e^2\rangle\le U/m+[h/(S-r)]^2$. The sufficient sign condition $3b\langle p_e^2\rangle<r$ uses a continuous displacive degree of freedom without the particular log-cosh form of (1). Equation (2) certifies the isolated material for the explicit model (1).

## An infinite film with a continuously differentiable response

The loaded classical example at $k_BT=u=c=g=1$ has a unique infinite-area equilibrium among translation-invariant states with finite second moments, and a continuous susceptibility at every real applied voltage. This rules out even a singular limiting slope inside the certified interval. The result uses the actual spatial electrostatic interaction.

**The electrostatic kernel is absolutely summable.** On the infinite plane $K(k)/S=\tanh(kt)/(kt)$ is the Fourier transform of a positive probability distribution for a planar shift $X$. Indeed
\[
 \frac{\tanh x}{x}=\sum_{j\ge0}\frac{8}{\pi^2(2j+1)^2}
       \frac{1}{1+[2x/(\pi(2j+1))]^2}.
\]
Each denominator corresponds to the Fourier transform of a positive distribution, as follows also by mixing the two-dimensional Gaussian transform $\exp(-v\ell^2 k^2)$ with density $e^{-v}dv$. The weights sum to one. The Taylor coefficient at the origin gives $\mathbb E X_1^2=\mathbb E X_2^2=2t^2/3$. For the diagonal entry of the square-patch matrix the normalized overlap of a patch with its translate is $\prod_j(1-|X_j|/a)_+$. The overlap is at least $1-(|X_1|+|X_2|)/a$. All kernel entries are nonnegative and each row sums to $S$, because the translates tile the plane. Thus
\[
 K_{ee}\ge S(1-2\sqrt{2/3}\,t/a)>75.7442 .
\]
Periodizing the positive kernel preserves the row sum and can only increase the diagonal. With $A=cI+K$, diagonal dominance and the absolutely convergent Neumann series give $\|A^{-1}\|_{\infty\to\infty}\le(c+2K_{ee}-S)^{-1}$. On the infinite translation-invariant lattice the inverse has an absolutely summable convolution kernel. Inversion commutes with periodization by the same series.

**The remaining spin correlations have a summable envelope.** Gaussian integration at this temperature gives an exact Ising model with pair matrix $J=BA^{-1}B^T$ and uniform source $4h/(c+S)$. Diagonal spin pairs contribute a constant. Flipping one neighbour changes the one-site conditional Bernoulli distribution by at most $\tanh |J_{ij}|$ in total variation, uniformly in the source and all the other spins. The row sum of conditional influences is bounded by
\[
 \|B\|_\infty\|A^{-1}\|_\infty\|B^T\|_\infty
 \le 8/(c+2K_{ee}-S)<0.32669 .
\]
The Dobrushin comparison theorem therefore gives uniqueness for the auxiliary spin distribution. Conditional on the bounded spins the regular physical state is Gaussian with mean $A^{-1}(B^T\tau+h\mathbf1)$ and covariance $A^{-1}$ in these units. The positive mass and the absolutely summable inverse determine this Gaussian state uniquely among translation-invariant states of finite second moment. Equivalently, on the finite tori both conditional kernels converge by periodization. More explicitly, changes of conditional probabilities bounded coordinatewise by $b$ change a site's probability by at most the corresponding component of $(I-C)^{-1}b$, with $C_{ij}=|J_{ij}|$. This follows by iterating the conditional-coupling bound. Changing the field at just one site and differentiating yields a summable absolute covariance envelope, bounded by a constant times $(I-C)^{-1}_{ij}$. The finite tori admit the periodization of this same envelope, since $|J|$ dominates the absolute value of periodized interactions after summing over images. In particular the covariance sum beyond toroidal distance $R$ tends to zero as $R$ grows, uniformly in the periods and applied fields. For any fixed distance the local expectations converge to the unique infinite-volume expectations. These depend continuously on the field by the same comparison estimate with a uniform change of field. The derivative of the finite-volume spin mean is the sum of its covariances with all spins; truncating the tail and then passing to the limit proves that the limiting spin mean has a **continuous derivative**. The physical mean $M(h)=[h+2\langle\tau_i\rangle]/(c+S)$ inherits this property. The finite-device susceptibility and concentration bounds above thus apply to the infinite system at *every* bias in the stated interval. [Dobrushin comparison, single-site corollary](https://arxiv.org/abs/1308.4117)

**The independently charge-controlled thermodynamic curve agrees.** At fixed density $q$, let $h_q=2Sq$. The exact classical law equals the voltage-driven law at source $h$, tilted by $\exp[-\beta n S(\bar p-m)^2/2]$, whenever $h_q=h+Sm$. In a finite film choose $m=M_n(h)$, the voltage-driven mean. A unique matching $h$ exists because $1+SM_n'(h)\ge1$. With $\mathrm{Var}_h(\bar p)\le1/(\beta n\mu_0)$, Jensen bounds the normalization of the tilt below by $\exp[-S/(2\mu_0)]$. The charge-controlled mean then differs from $M_n(h)$ by at most $e^{S/(2\mu_0)}/\sqrt{\beta n\mu_0}$. The limiting source solves $h_q=h+SM(h)$. Its inverse is continuously differentiable, and the charge-controlled susceptibility with respect to $h_q$ is $M'(h)/(1+S M'(h))$. Substitution gives precisely the macroscopic slope in (6). This equivalence follows after taking the size limit. An actual finite system has protocol-dependent susceptibilities as quantified in the [separate charge calculation](quantum.md).

The numerical check independently constructs all induced spin couplings on the 4×4 patch array. The maximum row sum of $\tanh|J_{ij}|$ is 0.03606 there. The bound 0.32669 applies to arbitrary sizes and to the plane. [Checker](verify_microscopic.py) · [Output](microscopic_output.txt)

## Reproduction and interpretation

At $U=u=1$, (1) permits independent Gaussian integration for every auxiliary configuration even *with* the full nonlocal matrix (4). Put $A=cI+K_{\rm cell}$ and $w=gB^T\tau+h\mathbf1$. The auxiliary probability is proportional to $\exp[w^TA^{-1}w/(2U)]$. The conditional dipole distribution is Gaussian with mean $A^{-1}w$ and covariance $UA^{-1}$. For a four-by-four periodic array the checker exhausts all 256 configurations. At zero bias it finds $\chi=0.00824544$ and $dV_F/dq_f=-6.9020$. At $h=8$ the corresponding values are 0.00821406 and −6.4144. A separate finite-difference calculation uses the two voltage drops directly. Keeping 160 reciprocal shells per Cartesian direction leaves an absolute slope error below 0.002 in either value, in addition to ordinary floating-point rounding. The analytic bounds (7)–(10) use the full kernel. For the alias estimate the omitted squared patch weights are known by Parseval. Their electrostatic kernel is at most $Sa/[\pi t(2M+1)]$ at cutoff $M$. This bounds the shift of each auxiliary log-weight by $2ng^2\|\delta K\|/[U\lambda_{\min}(A_{\rm trunc})^2]$, since the uniform source is unchanged. The resulting total-variation bound controls the variance of the bounded auxiliary magnetization as implemented in the checker. [Python checker](verify_microscopic.py) · [Recorded output](microscopic_output.txt)

For scale, choosing $U_*=k_B(300\,{\rm K}), a=1\,{\rm nm}, t=a/4,\epsilon=4\epsilon_0$ requires $P_*\simeq0.388\,{\rm C/m^2}$ for $S=128$, giving $V_*=10.69$ mV and the certified physical bias interval $|V_{\rm phys}|\le0.171$ V (rounded). This is a dimensional illustration. No specific oxide has been verified to possess the potential (1), the required uniform thickness mode or the stated electrode conditions.

A transition-state model of HfO₂ associates macroscopic switching with transfer between local polarized minima. Here the exact stack distribution has a single maximum and a positive Hessian on its whole displacement space. Its equilibrium dielectric response therefore arises without waiting for reversal of a metastable domain. Kittl et al. identify difficulties in inferring a stabilized uniform state by adding independent layer free energies or from devices with switchable domains. Equations (3)–(5) instead solve the coupled electrostatics for the microscopic charge distribution. Spatially resolved measurements on PbTiO₃/SrTiO₃ identify domain-wall responses in actual films, and simulations of strained superlattices have identified amplified response near an incipient polar state. These observations distinguish material-dependent mechanisms. The calculation establishes existence in the specified effective lattice and Maxwell geometry. Physical verification in a fabricated gate stack still requires simultaneous, spatially resolved polarization and layer-voltage response under reversible bias. [Alam et al.](https://arxiv.org/html/2404.13138v1) · [Kittl et al.](https://arxiv.org/abs/2003.00424) · [Yadav et al.](https://www.nature.com/articles/s41586-018-0855-y) · [Graf et al.](https://arxiv.org/abs/2201.07104)
