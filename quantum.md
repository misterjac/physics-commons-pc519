# Finite ionic mass and quantum equilibrium response

Quantum zero-point motion changes the measured equal-time displacement variance. A static response to a held voltage instead weights displacements over imaginary time. In the displacive model these are quantitatively different. The stable homogeneous negative-capacitance branch survives for an explicit interval of finite ionic masses.

## From the ionic Hamiltonian to a measured voltage

Use all displacement variables, the exact patch-resolved Coulomb energy and voltage coupling of the [positive-temperature lattice model](microscopic.md). The coordinate at footprint e is p_e and its canonical momentum is π_e. Add Σ_e π_e²/(2m) to the energy and let the ions have quantum Gibbs statistics. The electrical readout uses quasistatic conductor boundary conditions, with electronic screening fast compared with ionic motion. This gives the instantaneous electrostatic potential-energy operator of the ions. A quantum system of electrodes with a finite impedance would have additional electromagnetic dynamics. We retain the same ideal boundary conditions for the bare film and loaded stack.

Let n be the number of polar footprints, β=1/(k_BT) and s∈[0,1] the dimensionless periodic imaginary-time coordinate. The kinetic action is m Σ_e ∫|∂ₛp_e|²ds/(2βℏ²). Define M(s)=n⁻¹Σ_e p_e(s) and its time mean X=∫M(s)ds. Constant forcing h couples as β n h X. Consequently
$$
  \chi=\partial_h\langle M\rangle=\beta n\operatorname{Var}(X),\qquad
  \frac{dV_F}{dq_f}=2S\frac{1-S\chi}{1+S\chi}.
$$
Time translation of the equilibrium loop identifies ⟨X⟩ with the measured equal-time mean. The static susceptibility is the isothermal Kubo response of the uniform ionic dipole. Multiplying the *equal-time* variance by β generally yields a different response.

## Bounds for all lateral wave vectors, all film areas and an interval of voltages

Write L for the spatial Hessian lower bound in the microscopic proof, μ its lower spectral bound and μ₀ its uniform eigenvalue. In the periodic N-bead Trotter approximation the full action has Hessian bounded below by the harmonic ring Hessian with spatial kernel L. The finite-dimensional Brascamp–Lieb inequality applies to every linear combination, including after any linear tilt. Inverting just the constant space–time mode gives χ≤1/μ₀ and |⟨M⟩|≤|h|/μ₀. For a normalized spatial row observed at one time slice, the bound is at most the free-oscillator diagonal covariance
$$
 v_q=\frac{\hbar}{2\sqrt{m\mu}}\coth\!\left(\frac{\beta\hbar}{2}\sqrt{\mu/m}\right).
$$
Indeed at N beads this bound is the sum of k_BT/[μ+4m(Nk_BT/ℏ)² sin²(πj/N)] over j=0,…,N−1. The continuum limit is the displayed oscillator expression. Finite n, smooth bounded-below potential, confining quadratic tails, and finite β justify the Trotter limit of tilted moments. All final estimates are uniform in n. The equal-time coordinate distribution is log-concave by marginalization of the ring measure, with the same concentration bound under linear tilts. In particular a specified block of M footprints has an equal-time mean within d of the spatially uniform equilibrium mean except with probability at most 2 exp[−M d²/(2v_q)]. This allows thermal and quantum displacements on individual sites. It excludes a macroscopic polarity distribution whose nonzero deviations carry finite probability. [Brascamp and Lieb, original inequalities](https://doi.org/10.1016/0022-1236(76)90004-5)

For the lower bound on the static χ, translate **every bead and coordinate** by the same infinitesimal amount. The kinetic action is invariant. Integration by parts with the score of this shift gives χ≥n/⟨∫1ᵀH″(p(s))1 ds⟩. The Hessian here acts on one spatial configuration and the factor n comes from the response of the sum of n displacements. Translation in space and imaginary time then gives
$$
 \chi\ge [S+c-2zg^2 s_2/u]^{-1},\qquad
 s_2=\langle\mathrm{sech}^2[(g/u)(Bp)_i]\rangle
 \ge 1-(g/u)^2[z v_q+z^2h^2/\mu_0^2].
$$
The lower bound uses the equal-time variance of the four-site sum only inside the curvature estimate; the susceptibility on its left is the static Kubo one. The underlying finite-mesh distribution is strictly confining so there are no boundary terms in the shift.

In the microscopic units c=g=u=ℏ=1, z=4, t/a=1/4 and S=128, the condition holds for all k_BT∈[0.9,1.1] and |h|≤8 when m≥1.014. At m=4 it gives v_q≤0.152165 and dV_F/dq_f≤−1.58089 throughout. Larger masses lower v_q monotonically. Integrating between two biases before taking any area limit preserves the sign of the secant, as in the classical proof.

## Spontaneous order in the same quantum material without the load

For every dimensionless mass m≥4 the isolated two-dimensional quantum film has two thermodynamic polarizations of opposite sign at k_BT=1. At m=4 their magnitude exceeds 1.1226. At this same temperature and mass the stack has |⟨p⟩|≤0.06612 across the finite voltage interval and dV_F/dq_f<−1.58089. A positive expansion of the nonconstant imaginary-time fluctuations around the classical Ising partition function bounds the cost of a domain boundary. The argument keeps the ionic mass fixed before the thermodynamic limit and passes from an auxiliary spin to a derivative of the physical pressure. Because every square-lattice contour has even length, its probability bound in the linked proof can be tightened by summing only even k. This gives ρ≤2t⁴(2−t²)/[3(1−t²)²], less than 0.16776 at m=4. At m=100 the resulting spontaneous-order bound exceeds 1.7990. [Boundary estimate and pressure limit](quantum-audit.md)

## Independent spectrum of the entire 2×2 film

For a 2×2 periodic patch array both structural vertices touch all four footprints. The normalized uniform coordinate x=(p₁+p₂+p₃+p₄)/2 separates exactly from three uncoupled harmonic modes: the two anharmonic arguments both equal 2x, and the electrostatic matrix is diagonal in lattice Fourier modes. The voltage-dependent Hamiltonian in x is
$$
 -\frac{1}{2m}\frac{d^2}{dx^2}+\frac{1+S}{2}x^2-2\log\cosh(2x)-2hx.
$$
The physical mean displacement is ⟨x⟩/2. With the electrical load removed set S=0. The independent computation diagonalizes this one-dimensional operator. It evaluates both the energy-resolved Kubo sum and the derivative of the dipole in two separately solved biased systems.

| h | Quantum static χ | β Var(x), equal time | dV_F/dq_f |
|---:|---:|---:|---:|
| 0 | 0.00822210 | 0.02285199 | −6.53950 |
| 4 | 0.00821534 | 0.02284217 | −6.43422 |
| 8 | 0.00819580 | 0.02281378 | −6.12962 |

At the same m=4, k_BT=1 and zero bias, removing the dielectric from this finite film gives Pr(|x/2|>1)≈97.6%. The density at x=0 is only 0.00157 times its maximum. The finite device thus has a strongly bimodal bare polar coordinate and a single-peaked loaded equilibrium. True spontaneous order requires a thermodynamic limit; a finite isolated system remains invariant under inversion at exactly zero bias. [Spectral checker](verify_quantum.py) · [Executed outputs](quantum_output.txt)

## Fixing the actual electrode charge

A voltage-driven experiment measures a curve of mean layer voltage against mean electrode charge. A separately charge-controlled finite quantum device has a different statistical ensemble. In this example both protocols give a strictly negative layer slope. To impose the free charge density $q$ exactly, keep the full zero-mode energy $n S[(q-\bar p)^2+q^2]$. An equipotential metal can still redistribute its charge laterally, so the nonuniform electric modes keep their previous kernel. With $P_0=\mathbf1\mathbf1^T/n$ and the same kinetic energy as before, the resulting potential is

\[
 H_q=H_0+\tfrac12 p^T(K_{\rm cell}+SP_0)p-2Sq\sum_e p_e+2nSq^2 .
\]

Only the uniform electrostatic eigenvalue changes from $S$ to $2S$. Put $h_q=2Sq$, $\chi_q=\partial_{h_q}\langle\bar p\rangle$. In the quantum case this is the static Kubo susceptibility. The mean film voltage is $V_F=2S(q-\langle\bar p\rangle)$ and the dielectric voltage is $2Sq$. The total voltage also equals $n^{-1}\partial_q[-k_BT\log Z_q]$. Hence

\[
 \frac{dV_F}{dq}=2S(1-2S\chi_q),\qquad \frac{dV}{dq}=4S(1-S\chi_q).
\]

For $S=128$ the uniform lower curvature becomes $\mu_{0,q}=2S-7=249$. The full spatial floor $\mu$ from the voltage-controlled proof remains valid, because $SP_0$ is positive. For $|q|\le 1/16$, $0.9\le k_BT\le1.1$, the mean response is bounded by $16/249$. The equal-time variance bound $v_q$ from the loaded-film proof and the same uniform translation of every quantum path give
\[
 [1+2S-8(1-4v_q-16(16/249)^2)]^{-1}
 \ \le\ \chi_q\ \le\ 1/249 .
\]
Here $v_q$ denotes the one-coordinate harmonic variance bound, independent of the imposed charge. The lower bound follows from the uniform score inequality and $\mathrm{sech}^2 x\ge 1-x^2$. The upper bound follows from the constant spatial and temporal mode in the harmonic covariance comparison. The patch concentration estimate survives the positive uniform stiffness increment. At mass $m=4$, or any larger mass, **$dV_F/dq<-1.61230$ and $dV/dq>248.8032$** throughout the stated interval. For the classical ions replace $v_q$ by $k_BT/\mu$, obtaining $dV_F/dq<-2.21070$. These bounds apply to every lateral size. Each finite-volume branch is smooth in charge; integrating the bounds before taking any size limit preserves the strict finite-step inequalities.

In the 2×2 quantum example the exact optical separation uses load $2S$ at fixed charge. At $q=0$ the spectral derivative is −6.71993, compared with −6.53950 when varying the mean charge by the voltage source. Direct finite differences of the fixed-charge voltage agree with the Kubo calculation at three charges, including the endpoint. [Reproduction](verify_quantum.py) · [Recorded results](quantum_output.txt)

## How small is the dipole of one ion?

A zero macroscopic mean can conceal large opposite local dipoles. For these same parameter values one can bound the equal-time distribution of **each individual ion**. In the [positive real-space Maxwell kernel](microscopic.md) the planar shift $X$ is a mixture with weights $w_j=8/[\pi^2(2j+1)^2]$ and component lengths $\ell_j=2t/[\pi(2j+1)]$. The one-coordinate characteristic function in a component is $1/(1+\ell_j^2 k^2)$, the transform of $e^{-|x|/\ell_j}/(2\ell_j)$. Therefore $\mathbb E|X_x|=\sum_j w_j\ell_j=14\zeta(3)t/\pi^3$. The square-patch overlap gives $K_{ee}\ge S[1-28\zeta(3)t/(\pi^3a)]>93.26371$. Since the off-diagonal entries are nonnegative and sum to $S-K_{ee}$, every eigenvalue is at least $2K_{ee}-S$. Subtracting the largest intrinsic destabilizing curvature gives the all-mode floor $\mu>51.52742$. Fixing the charge adds a positive projection to this matrix.

With this improved floor the harmonic equal-time bound is $v<0.037600$ at mass four and the highest temperature. The existing uniform-source bounds on the mean then give $\sqrt{\langle p_e^2\rangle}<0.205$ at every bias in either certified interval. The equal-time sub-Gaussian bound under linear tilts further gives $\Pr(|p_e|\ge1)<1.84\times10^{-5}$ per site under either protocol. In the isolated film at the same mass and $k_BT=1$, the spontaneous mean exceeds 1.1226. Using the sharper variance in the score inequality gives $dV_F/dq<-5.34666$ at fixed voltage and $dV_F/dq<-5.37899$ at fixed charge. The conservative earlier bounds remain valid. [Calculation and independent partial-sum check](verify_quantum.py) · [Output](quantum_output.txt)

For the infinite periodic film the susceptibility is continuous throughout the interval. Its Lipschitz bound in the applied source is 0.00046780 (rounded). At source 4 the finite 2×2 Kubo difference and the second finite difference of the mean both give −0.00000335. The proof also establishes equivalence of the two macroscopic electrical protocols. [Periodic thermodynamic limit](quantum-audit.md) · [Output](quantum_output.txt)
