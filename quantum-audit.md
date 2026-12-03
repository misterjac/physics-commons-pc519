# The isolated two-dimensional material orders at finite mass

Quantize exactly the scalar bond coordinates of the [displacive model](microscopic.md) with kinetic energy \(\sum_e\pi_e^2/(2m)\). Use its isolated short-circuit boundary condition and \(\beta u=1\). With \(c=g=u=\hbar=\beta=1\), every **\(m\ge4\)** supports spontaneous polarization in the isolated infinite film. The lower bound is **0.6958** at \(m=4\), the same mass as the [finite-device spectral calculation](quantum.md), and **1.7007** at \(m=100\). The dielectric-loaded film at those same masses has the homogeneous negative-slope interval. The following comparison keeps the mass fixed as the film area grows.

## Quantum loops and a positive expansion about the Ising model

Work on an even \(L\)-by-\(L\) square torus, \(L\ge4\), with coordination \(z=4\), \(n=2L^2\) physical oscillator bonds, and vertex–bond incidence matrix \(B\). The Euclidean trace formula represents each bond by a periodic real path \(x_e(t)\), \(0\le t\le1\) in normalized imaginary time. Use the independent harmonic oscillator path measures, with potential \(c x^2/2\), as reference. The remaining potential is smooth and grows at most linearly in the coordinates, so all finite-volume trace integrals exist. Write \(x_e=q_e+\eta_e\), with \(q_e=\int x_e(t)\,dt\). Under the reference law the \(q_e\) are independent centred Gaussians of variance \(1/(\beta c)\); the independent zero-average Gaussian loops \(\eta_e\) are independent of all \(q_e\). Their equal-time variance, by summing the nonzero Fourier harmonics, obeys
\[
 v=\frac1{\beta}\sum_{k\ne0}\frac{1}{c+m(2\pi k/\beta\hbar)^2}
 \ \le\ \frac{\beta\hbar^2}{12m}.
\]
Time integrals below run from zero to one. The loop representation is used for the trace and static response. It makes no assumption that ionic trajectories in real time are classical. [Euclidean Gibbs construction for quantum oscillators](https://arxiv.org/abs/math-ph/0609045)

Set \(l=g/u\), \(f(s)=\log\cosh s\), and
\[
 d_i=\int f(l[B(q+\eta)]_i)\,dt-f(l[Bq]_i),\quad w_i=e^{d_i}-1,\qquad
 0\le d_i\le D_i=\frac{l^2}{2}\int (B\eta)_i^2\,dt .
\]
Jensen gives the lower bound. Taylor's inequality \(f''\le1\) and \(\int\eta=0\) give the upper bound. Since \(\beta u=1\), the exact path weight factorizes into \(\prod_i\cosh(l[Bq]_i)(1+w_i)\). Expand each cosh with \(\tau_i=\pm1\). Completing the square in each centroid yields the Ising weight \(\exp(J\sum_{\langle ij\rangle}\tau_i\tau_j)\), \(J=g^2/(cu)\), times \(W(\tau)=\mathbb E_\tau\prod_i(1+w_i)\). In this expectation \(q_e=(g/c)(\tau_i+\tau_j)+X_e\) for \(e=(i,j)\), with \(X_e\) independent centred Gaussians of variance \(1/(\beta c)\) independent of the \(\eta_e\).

Expand the product defining \(W\) in subsets of occupied vertices. At fixed spins every connected occupied component \(P\) has weight \(a_P(\tau)=\mathbb E_\tau\prod_{i\in P}w_i\). Components are nonadjacent, depend on disjoint sets of bond noises, and their expectations factor. Thus \(W\) is the partition function of nonadjacent connected vertex sets with nonnegative weights. A weight depends only on the spins in \(P\) and its nearest neighbours. Reversing *all* these spins preserves it by the evenness of \(f\) and simultaneous sign reversal of all its centred bond noises.

For each finite vertex set \(P\),
\[
 0\le a_P\le \mathbb E\prod_{i\in P}(e^{D_i}-1)\le\delta^{|P|},
 \quad
 \delta^2=(1-2\gamma)^{-1/2}-2(1-\gamma)^{-1/2}+1,\qquad
 \gamma=\frac{z l^2\beta\hbar^2}{12m}<\tfrac12.
\]
Indeed, Cauchy–Schwarz separates the two vertex colours. Variables of one colour depend on disjoint bond noises. At one vertex apply Jensen in time to the convex increasing function \((e^{s/2}-1)^2\) at \(s=l^2(B\eta)_i^2\). The one-time variable \((B\eta)_i\) is Gaussian of variance \(zv\). Its squared-Gaussian exponential moments give the stated bound, monotone in \(v\).

## A uniform boundary estimate and a physical order parameter

Let \(b\) bound the sum of all weights of connected sets containing a specified vertex. When \(16\delta<1\), one may take \(b=\delta/(1-16\delta)\). A depth-first traversal of a deterministically selected spanning tree encodes a connected size-\(k\) set by a nearest-neighbour walk of length \(2(k-1)\) starting at that vertex. There are at most \(16^{k-1}\) walks.

For a lighter ion, lift the deterministically chosen rooted spanning tree into the universal 4-regular cover of the lattice graph, starting at a fixed lift of the root. The lift projects back to the original vertex set, hence different sets give different rooted subtrees. In the covering tree each non-root vertex has three distinct child slots. The sum of \(\delta^{|T|}\) over all nonempty subtrees in one forward branch of depth \(j+1\) is \(y_{j+1}=\delta(1+y_j)^3\), starting with \(y_0=0\). Any \(y\ge0\) with \(\delta(1+y)^3\le y\) bounds all \(y_j\). Including the four child slots at the root then gives the alternative \(b=\delta(1+y)^4\). This estimate applies uniformly to the finite tori and the infinite plane.

Discarding all components meeting a vertex set \(S\) gives a reduced partition function \(W_{\rm good}\); positivity and summation over unrestricted discarded components give
\[
 W_{\rm good}\le W\le W_{\rm good}\prod_{P:P\cap S\ne\varnothing}(1+a_P)
             \le W_{\rm good}\exp(b|S|).
\]

Pin the auxiliary spins of one row and one column of the torus to \(+\), which creates a box with a \(+\) frame. For a closed dual contour \(\Gamma\) enclosing a minus site, flip *all* spins in its interior, including possible islands inside. The \(2J|\Gamma|\) gain in Ising log weight follows because every crossed edge disagreed before the flip. A connected component whose closed neighbourhood meets both sides must contain an endpoint of a crossed edge. Removing all components touching these at most \(2|\Gamma|\) vertices leaves identical good partition functions, by locality and spin reversal within the neighbourhood of each surviving component. The probability of any fixed exterior contour is bounded by \(\exp[-\alpha|\Gamma|]\), \(\alpha=2J-2b\), using the injective flip for that contour. A boundary of a minus cluster through a dual fourfold contact can be split by a fixed noncrossing rounding convention. For length \(k\) at most \(k3^{k-1}\) contours surround a specified site: choose a crossed edge on its positive horizontal ray within \(k\) steps, orient that edge upward to specify the traversal, then take at most three choices at each further step. Counting even impossible walks only enlarges the bound. Thus if \(t=3e^{-\alpha}<1\),
\[
 \Pr(\tau_i=-\mid\text{frame }+)
 \le \sum_{k\ge4}k3^{k-1}e^{-\alpha k}
 = \frac{t^4(4-3t)}{3(1-t)^2}=:\rho .
\]
This is the square-lattice contour estimate with the quantum correction paid only at the boundary. [Peierls' original argument](https://doi.org/10.1017/S0305004100019174)

At fixed \(\tau\), the expectation of \(X_e\) in the *reweighted* ensemble has absolute value at most \(2\mathbb E|X_e|\,b\). Indeed, a contributing family of occupied components must contain an endpoint of \(e\); otherwise \(X_e\) is independent and centred. At most one component touches those endpoints. In its numerator use \(w_i\le e^{D_i}-1\), independent of \(X_e\), giving at most \(\mathbb E|X_e|\delta^{|P|}\). The other compatible components have independent bond noises and their summed weight is at most \(W\). Division by \(W\) and the rooted-set estimate finish the bound. It follows for every bond, and hence for the physical mean centroid, that
\[
 \mathbb E[\bar q\mid\text{frame }+]\ \ge\ M_*=
  (2g/c)(1-2\rho)-2\sqrt{2/(\pi\beta c)}\,b .
\]

To pass to an unpinned material, the cost of the pins in the joint zero-field ensemble must be subextensive. Flipping one spin changes the bare log weight by at most \(8J\). Dropping components meeting the endpoints of its four crossed edges bounds the additional log ratio by \(8b\), for arbitrary neighbours. Thus the conditional probability of a plus spin, given any previously pinned frame spins, is at least \([1+\exp(8J+8b)]^{-1}\). The frame event consequently has probability at least \(\exp[-O(L)]\). Add an actual uniform field term \(-h\sum_e x_e\) to the ionic Hamiltonian. By the loop formula and Jensen,
\[
 \frac{\log Z_L(h)-\log Z_L(0)}{\beta n}
 =\frac{\log\mathbb E_0e^{\beta h n\bar q}}{\beta n}
 \ge hM_*-O(L/n),\qquad h>0 .
\]
Only the last ensemble conditioning invokes auxiliary frame spins. The pressure and its conjugate displacement in the inequality are physical and require no auxiliary constraints.

For completeness the pressure per bond has a limit along even square tori. At fixed \(h\) completing the square adds \(h/c\) to each centroid mean, a regular uniform Ising field, and a field-dependent constant per bond. The activity bounds and locality are unchanged. Rewire a large even torus along seams into smaller even square tori that tile it. Only \(O(\text{seam length})\) Ising terms change. Remove every component touching an endpoint of a changed edge in each graph. All remaining component weights and their compatibility agree; the discarded log factors in either graph are bounded by \(b\) times the number of seam vertices. The harmonic normalization per bond is identical. Comparing two even tile sizes via a common multiple gives a difference of their pressures \(O(1/L_1+1/L_2)\). The limit is even and convex. Its right derivative at zero is at least \(M_*\), its left derivative at most \(-M_*\). At differentiability points of the limiting pressure the finite-size derivatives converge; approaching zero from either side along such points therefore gives spontaneous physical dipoles with these bounds. This order of limits distinguishes spontaneous symmetry breaking from two peaks in a small device.

For \(m=4,\ c=g=u=\hbar=\beta=1\), \(\gamma=1/12,\ \delta<0.080705\). The choice \(y=1/8\) gives \(\delta(1+y)^3<0.114911<y,\ b<0.129274,\ \rho<0.274477\) and \(M_*>0.6958\) using unrounded bounds. All error estimates decrease with increasing \(m\). For \(m=100\), \(\gamma=1/300,\ \delta<0.002899,\ b<0.003040,\ \rho<0.07360\), so \(M_*>1.7007\). The argument proves spontaneous order at this one positive temperature. It supplies neither the exact quantum transition temperature nor an identification of a particular laboratory crystal.

## Loaded-film quantum check

For a fixed finite film with globally bounded-below potential Hessian \(H''\succeq L\succeq\mu I>0\), the time-sliced loop action has a positive kinetic cycle Laplacian plus diagonal spatial blocks bounded below by \(L\). Brascamp–Lieb applied to this joint measure bounds every equal-time linear-form variance by the corresponding harmonic covariance in the Trotter limit. For a unit vector this is at most
\[
 v_q=\frac{\hbar}{2\sqrt{m\mu}}
       \coth\!\left[\frac{\beta\hbar}{2}\sqrt{\mu/m}\right].
\]
The covariance of a time-averaged linear form uses only the zero temporal frequency in the comparison oscillator. The constant spatial source gives \(\chi=\beta n\operatorname{Var}(\bar q)\le1/\mu_0\) where \(L{\bf1}=\mu_0{\bf1}\). Equal-time means equal centroid means by imaginary-time translation. Uniformly tilting the equal-time linear forms preserves the lower Hessian bound, so the tail probability for an \(M\)-cell equal-time average to deviate by \(d\) is at most \(2\exp[-M d^2/(2v_q)]\). An equal-time variance alone would not give the static quantum susceptibility.

For the converse susceptibility bound, shift *all* spatial coordinates at *all* time slices by the same amount. Kinetic terms cancel identically; the score is the time integral of the potential gradient in the uniform direction. Integration by parts and Cauchy–Schwarz give Eq. (9) of the classical proof with the equal-time expectation of \(\operatorname{sech}^2\), via time-translation invariance. Applying the harmonic equal-time covariance comparison and the uniform-source bound on the mean gives Eq. (10) with \(U/\mu\) replaced by \(v_q\). The finite-volume limits here use smooth potentials of at most quadratic growth with bounded Hessian, an oscillator confining floor for the loaded strip and all finite exponential moments of linear probes. Equivalently one can take these bounds on Trotter slices first and then pass to the fixed finite-volume loop law. These inequalities are uniform in film area. Their sign conclusion requires a strictly positive margin at the chosen mass, temperature, and bias; no finite mass extends the displayed sufficient condition to all biases. [Covariance inequality](https://doi.org/10.1016/0022-1236(76)90004-5)

At the same \(m=100\) in the dimensionless units above, for \(S=128,\ t_{\rm film}/a=1/4,\ 0.9\le U=k_BT\le1.1,\ |h|\le8\), the variance bound peaks at \(U=1.1\), giving \(v_q<0.134498\). The lower bound on \(\langle\operatorname{sech}^2\rangle\) is \(0.39206\), \(\chi>0.0079451>1/128\), and \(dV_F/dq_f<-2.1545\) using unrounded bounds. At \(m=4\) the same calculation at the worst temperature and bias gives \(v_q<0.152165,\ \chi>0.0079095,\ dV_F/dq_f<-1.58089\) using unrounded bounds. The monotonic decrease of \(v_q\) with mass follows term by term in its imaginary-time Fourier sum. Thus the sign conclusion extends to all \(m\ge4\). At \(U=1\) the loaded interval overlaps the rigorously ordered isolated quantum film for each such mass. Thermodynamic-limit derivatives at individual loaded-film biases need only be used where they exist; the strict secant bounds on the interval follow by integration before taking limits.

## Continuously differentiable quantum response in the periodic thermodynamic limit

For the **loaded** lattice with the parameters above, the limiting polarization $M(h)$ is continuously differentiable in the uniform source $h$, with Lipschitz derivative. This holds for every finite $\beta>0$ and $m>0$. The finite-film quantum susceptibilities converge to $M'(h)$ locally uniformly. The previously certified negative voltage-slope intervals therefore have an ordinary differential response throughout. This statement concerns the periodic thermodynamic limit.

**A bound independent of area and imaginary-time discretization.** Let $n$ denote the number of footprints and $N$ the number of Trotter slices. Use the auxiliary Langevin diffusion for the ring density $\exp[-(\beta/N)\mathcal H]$, with drift $-\nabla\mathcal H$ and noise amplitude $\sqrt{2N/\beta}$. Here $\mathcal H$ is the sum of the $N$ spatial potentials, including $-h\sum_e x_{e,s}$ at each slice, plus $m[N/(\beta\hbar)]^2\sum_{e,s}(x_{e,s+1}-x_{e,s})^2/2$. This diffusion only represents the equilibrium integral.

Every Hessian row of $\mathcal H$ has diagonal entry minus the sum of the absolute off-diagonal entries at least
$$
 d=c+2K_{ee}-S-8g^2/u>51.5274 .
$$
Indeed the real-space Maxwell entries are nonnegative, with row sum $S$. Each footprint belongs to two four-footprint vertices, so the sum of absolute entries of its intrinsic log-cosh Hessian row is at most $8g^2/u$. The temporal Laplacian uses up none of the margin. Periodization only increases the Maxwell diagonal. By symmetry of the Hessian the same bound holds by columns. Thus the evolution $\dot v=-\mathcal H''(x(t))v$ contracts both the supremum and sum norms by $e^{-dt}$ even along a time-dependent path. For example, differentiating the maximum absolute component gives the supremum-norm estimate; summing the componentwise sign inequalities gives the sum-norm estimate. [Maxwell diagonal estimate](quantum.md)

Use the same noise for all $h$, starting at zero. The first field variation $Y=\partial_h x$ solves $\dot Y=-\mathcal H''Y+\mathbf1$. The second variation $Z$ has source $-\mathcal H'''[Y,Y]$. Its source has sup norm at most $64g^3\|Y\|_\infty^2/u^2$, since $|(\log\cosh)'''|\le2$ and each of the two vertices sums four coordinates. Hence
$$
 \|Y\|_\infty\le 1/d,\qquad \|Z\|_\infty\le 64g^3/(u^2 d^3).
$$
All finite-dimensional drifts are smooth with bounded derivatives of positive order. The confining invariant law is unique by synchronous contraction, and its moments are finite. Passing the time-dependent means to stationarity preserves these derivative bounds in the $C^{1,1}$ sense, by compactness of the first derivatives and the fundamental theorem of calculus. The same argument applies when passing $N\to\infty$ at fixed spatial period: the means converge by the finite-volume trace formula above. The bounds have no dependence on $n$ or $N$.

**The periodic means have a common limit.** Tile a large periodic square of side divisible by $L$ with independent copies of the period-$L$ ring law, each periodic on its own square; take even compatible lattice periods. Start a large-torus and a tiled Langevin process at the same draw of this product law with identical driving noises. The tiled process remains stationary. Its one-coordinate absolute first moments are uniformly bounded on compact $h$ intervals: inversion and the first-variation bound give $|\langle x\rangle|\le |h|/d$, and Brascamp–Lieb bounds its variance by the equal-time harmonic ring variance with onsite stiffness $d$. This harmonic bound is uniform in $N$: the terms of its Fourier sum away from zero are bounded by a constant times $\min(j,N-j)^{-2}$ using $\sin(\pi j/N)\ge2\min(j,N-j)/N$.

The average per-coordinate difference of the two drifts, both evaluated in the tiled process, tends to zero with $L$, uniformly in the larger period and in $N$. The bounded log-cosh forces differ only within a fixed number of rows of the seams. For the Maxwell force, a displacement $r$ in the absolutely summable kernel contributes at most twice the first-moment bound times $K(r)$ times the fraction of cells for which the displacement crosses a tile edge. This fraction is at most $\min(1,(|r_1|+|r_2|)/L)$ in footprint lattice units. Summation gives convergence by domination; periodized aliases are included by summing $r$ on the infinite lattice. The temporal forces coincide. Sum-norm contraction, with the drift difference as forcing, bounds the expected mean absolute discrepancy by $1/d$ times this vanishing error, uniformly in Langevin time. At stationarity this compares the two means. Comparing any two periods to a common multiple gives the Cauchy property, also after the fixed-volume Trotter limit. The uniform derivative bounds now imply locally uniform convergence of the derivatives to $M'$: any subsequential derivative limit integrates to the same $M$, hence is unique.

**Independently imposed charge.** The extra quadratic energy $n S\bar x^2/2$ at fixed charge acts separately on *each slice*. For $m_h=M_n(h)$ and $h_q=2Sq=h+S m_h$, the charge ring law is the voltage ring law tilted by
$$
 W=\exp\!\left[-\frac{\beta nS}{2N}\sum_s(\bar x_s-m_h)^2\right],
$$
using the ring mean for $m_h$ before the Trotter limit. The equal-time variance of $\bar x_s$ is at most $v_N/n$, with $v_N$ the uniform harmonic bound. Jensen gives $\langle W\rangle\ge\exp(-\beta S v_N/2)$. Cauchy–Schwarz and $W\le1$ then bound the displacement of the mean by $\exp(\beta S v_N/2)\sqrt{v_N/n}$. The finite matching source is unique since the Kubo susceptibility is nonnegative. Taking first the fixed-volume Trotter limit, then the thermodynamic limit, gives $h_q=h+S M(h)$. Its inverse is $C^1$ with derivative $1/(1+SM')$. Thus the charge-controlled limiting *mean* has derivative $M'/(1+SM')$ in $h_q$, and reproduces the macroscopic voltage-sweep slope. This argument establishes the derivative of the limiting charge curve; no exchange with finite-volume charge derivatives is required.
