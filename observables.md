# What an equilibrium capacitance measurement can certify

Use a planar metal/ferroelectric/linear-insulator/metal stack with ideal electrodes, fixed temperature, with insulating layers free of mobile volume charge and free interfacial sheet charge. All capacitances here are for the complete device area, and all voltages are electrode-to-electrode drops with matching orientation. In-plane averages obey the one-dimensional Maxwell relation even if local fields vary. With constant background permittivity and parallel interfaces, let `s` be the electrode area times the thickness-averaged normal soft polarization, `Q` the free electrode charge, `C_b` the geometric background capacitance of the FE and `C_d` that of the reference dielectric. A nonuniform device cross-section generally needs a calibrated electrostatic weighting field. A nonlinear or leaking dielectric requires a different calibration.

Blocking outer electrodes alone do not ensure this condition. If a neutral mobile volume charge density ρ(z) exists within the FE, Gauss’s law gives D(z)=Q/A+∫₀ᶻρ(z′)dz′. Then the variable conjugate to the voltage tilt is the combined charge s_eff=A[P̄_soft+h⁻¹∫₀ʰ zρ(z)dz], where h is the FE thickness and z increases from the electrode into the FE. The added charge dipole can fluctuate even if no charge crosses the outer interfaces. Equations (1) and (2) then concern s_eff, including its covariance with the soft polarization. Independent measurement or exclusion of the mobile contribution is necessary to infer the soft-polarization variance. [Screened equilibrium](screening.md)

## Exact equilibrium identities, including basin conditioning

For the uniform electrostatic mode the voltage-clamped energy is

    H_V(X,Q)=H_*(X)+(Q−s(X))²/(2 C_b)+Q²/(2 C_d)−V Q.

The term H_* contains the structural Hamiltonian and all remaining field energies, including domain costs. Configurations X can contain domains and can undergo switching. The result uses the classical equilibrium ensemble. Set β=1/(k_BT), CΣ=C_b+C_d, C₀=C_b C_d/CΣ and κ=C_d/CΣ. Integrating out Q gives Q|X Gaussian with mean C₀V+κs and variance C₀/β, and the remaining energy is H_*+s²/(2CΣ)−κVs−C₀V²/2. For ideal electrodes with instantaneously minimized Q, the polarization measure is identical because the omitted Gaussian determinant is constant. In that convention the geometric C₀ must be added explicitly to the fluctuation term. [Scalfi et al., charge fluctuations at fixed electrode potential](https://arxiv.org/abs/1911.09351)

The physical averaged drops are ⟨V_FE⟩=⟨Q−s⟩/C_b and ⟨V_d⟩=⟨Q⟩/C_d. They sum to V. Along a reversible voltage-clamped branch,

    C_tot = d⟨Q⟩/dV = C₀ + β κ² Var(s) > 0,
    d⟨V_FE⟩/d⟨Q⟩ = 1/C_tot − 1/C_d < 0  ⇔  β Var(s)>CΣ.           (1)

This identifies a layer-average inverse slope from a measurable polarization susceptibility or a correctly de-embedded capacitance. A finite-device constrained-Q free-energy curvature is a different ensemble derivative. In particular, substituting a nonconvex bare polarization energy for a measured fixed-voltage potential is not justified by (1). In a macroscopic single phase with ensemble equivalence the difference can shrink; a finite nanopillar should be analyzed in its actual ensemble.

Let L=L(X) be a bias-independent resolved label for a polarization basin or a domain pattern, chosen independently of the fluctuating electrode charge. Then (1) holds inside each restricted equilibrium ensemble with its conditional variance. In the whole device,

    C_tot = Σ_l Pr(l) C_l + β κ² Var(E[s|L]),
    C_l = C₀ + β κ² Var(s|L=l).                                      (2)

Thus coexistence or switching can account for the entire excess. An independently established upper bound on the between-basin term, smaller than C_tot−C_d, certifies excess susceptibility *within at least one resolved class*. Directly bounding β Var(s|L=homogeneous)>CΣ in a high-probability, tightly defined homogeneous class is stronger. State selection must use a fixed criterion over the voltage interval; selecting different thresholds with bias adds boundary terms. A single time average can miss slow basins. Replicated equilibrium preparation, an independent energy bound, or validated equilibration is needed to interpret probabilities.

An interval can be certified without taking derivatives of a noisy internal voltage trace. If a static calibration bounds |E[(s−E s)³]|≤M₃ at every bias in the interval, the variance is Lipschitz with constant βκ M₃ by differentiating its exponential tilt. Use measurements on a mesh of spacing δ with endpoints included. A variance lower bound at every mesh point exceeding CΣ/β + βκ M₃ δ/2 certifies (1) everywhere between them. Propagate calibration and measurement errors on the unfavorable sides. The same test applies to a fixed structural class.

### What two calibrated static voltage readings prove

Let F(Q) be the actual FE voltage drop on one branch, measured with the same dividing surfaces, charge convention and structural state throughout a charge interval [a,b]. Suppose the measured endpoint uncertainties give [F(b)−F(a)]/(b−a)≤−s, s>0. If F is continuously differentiable, some interior point has F′≤−s and continuity gives a nonempty open interval of strictly negative slope. This is an existence statement for the interval. A transient or jump between competing states invalidates the branch hypothesis. If dQ/dV stays positive and finite, an open charge interval maps to an open terminal-voltage interval.

More can be localized if F′ is M-Lipschitz. For L=b−a and a≤x≤b, integration of F′(t)≥F′(x)−M|t−x| gives the sharp pointwise upper envelope

    F′(x) ≤ −s + M [(x−a)²+(b−x)²]/(2L).

Equality at any prescribed x is attained by taking F′(t)=constant−M|t−x| with the specified mean. In particular, s>ML/4 certifies a centered interval, and s>ML/2 certifies both endpoints and the entire interval. For smaller s the mean-value point still has a surrounding negative interval of length at least min(L,s/M) after clipping to the measured range, although its position need not be known. With M=0 the sign holds on the entire range. Several measured intervals can be analyzed individually. Source uncertainty enters through the least favorable slope s, including the independent charge scale and baseline-subtraction errors. This improves the inference from a secant while preserving the separate need for structural and equilibrium evidence.

## The same electrical signatures can come from switching

Take k_BT=1, C_b=0.8, C_d=1.2. A spatially coherent displacement s with effective zero-bias energy G₀=a s²/2+b s⁴/4, a=0.15 and b=0.015, has one minimum for every applied bias. Its unloaded soft energy G₀−s²/(2CΣ) is a double well. At zero bias Var(s)=3.54946, C_tot=1.75781 and the layer slope is −0.26444. This scalar illustration tests the measurement interpretation; global stability to spatial variations is proved separately. [Continuum analysis](continuum.md) · [Microscopic analysis](microscopic.md)

There is an analytic finite-interval margin. Denote the symmetric zero-bias second moment by v. Integration by parts gives E[sG₀′]=1, E[(G₀′)²]=E[G₀″]=a+3bv and av+bE[s⁴]=1. Hence

    2/(a+√(a²+12b)) ≤ v ≤ 2/(a+√(a²+4b)) = v_max.

Writing h=κV, integration by parts on s^(2j−1) gives E[s^(2j)]≤(2j−1)E[s^(2j−2)]/a. Thus Z(h)/Z(0)≤1+a v_max[exp(h²/(2a))−1]. For independent s,t sampled at zero bias the tilted variance equals E[(s−t)² cosh(h(s+t))]/[2(E exp(hs))²]. The numerator is at least 2v. For every |V|≤0.5 the resulting analytical variance lower bound is 2.16769, strictly above CΣ=2. Direct quadrature of the same lower estimate using the actual moments gives 2.59000. The mean is smooth and reproducible through the interval.

Instead consider a switching device whose only soft states are ±√v with equal zero-bias weights. Its full equilibrium small-signal capacitance and internal slope at zero bias are identical. Inside either state its internal slope is +1/C_b=1.25. Detailed-balance transition rates may be chosen so that the two states equilibrate faster than a sweep, erasing a hysteresis signature. More generally, n-point Gaussian quadrature for the continuous zero-bias distribution gives positive weights and fixed states with matching moments through degree 2n−1. Exponential tilting then matches every derivative of the mean Q with respect to V through order 2n−2 at zero, including the geometric contribution. This follows by series expansion of the partition function and its logarithm. The state levels and their equilibrium biases turn these into valid discrete classical Hamiltonians, whose barriers and equilibration times are independent of the static weights. Any finite-order zero-bias electrical measurement can be reproduced by such a switching model. A full nonlocal ideal charge-distribution measurement contains more information than finitely many derivatives.

## Fully invisible spatial texture and a spatial resolution bound

In the same ideal geometry, append an independent spatial mode y f(r) with zero spatial and thickness-averaged normal polarization. For example f can be a sinusoidal in-plane stripe and y can have a double-well energy. Choose the structural and nonzero-mode field energy so that the joint effective Hamiltonian is additive in s and y. One stable construction at the level of soft modes is an independently stiffened uniform quartic and a second quartic in the stripe amplitude; its quadratic coefficient includes the (positive) Maxwell cost of that sinusoid. All other modes may be stiff. These are comparison models for measurement identifiability. The microscopic model allowing all modes is separate. Integrating y multiplies the partition function by a V-independent factor. Every averaged terminal *and layer* voltage, all electrode charge cumulants and their full dependence on applied voltage agree with those of the uniform-mode device. With independent dynamics in the two coordinates and the same charge dynamics, even all driven terminal histories agree. Simultaneous spatial information is therefore essential. Ruling out time-dependent switching alone does not distinguish an equilibrium stripe.

One quantitative spatial check uses a complete basis of spatial polarization modes on the FE. Its nonuniform power is U=E[‖P−P̄‖²]/Vol. Resolve modes of the Laplacian with eigenvalues 0<λ≤λ_cut and bound their total noise-corrected power by U_obs. An independently calibrated bound E[‖∇P‖²]/Vol≤G yields by Parseval

    U ≤ U_obs + G/λ_next,

where λ_next is the smallest omitted eigenvalue (or use λ_cut for a continuum wavenumber range). This requires sensitivity to through-thickness as well as lateral structure and to relevant polarization components. It also requires equilibrium *squared amplitudes*, since averaging images can cancel oppositely polarized domains. The coefficient is attained by placing the missing power in the first omitted mode. Markov's inequality bounds the volume- and ensemble-averaged fraction with |P−P̄|≥p by U/p². A bound on the temporal distribution of P̄ is separately required to discriminate uniform switching. If defining uniformity on a coarse-graining scale, state the scale, the amplitude tolerance, and the probability or volume threshold. No finite list of spatial averages can exclude an arbitrarily fine zero-mean pattern without an independent regularity or resolution constraint.

For a concrete field on a periodic interval 2π long, the 12th spatial harmonic can carry variance 2.25 with no power in modes 1 through 5. Assuming that all omitted modes start at 12 and measuring gradient power 324 yields exactly 324/12²=2.25. The example is a resolution check; the first omitted mode after 5 in an unrestricted interval would instead be 6.

[Reproduction program](verify_observables.py) · [Recorded results](observables_output.txt)

## A low-loss electrical false positive over any prescribed frequency band

Two ordinary positive capacitors C_f and C_d, each shunted by its own leakage G_f and G_d, provide an exact control. The series admittance at s=iω is

    Y=(G_f+sC_f)(G_d+sC_d)/(G_f+G_d+s(C_f+C_d)).

Choose any finite measurement band 0<ω_min≤ω≤ω_max, any C_f>C_d>0 and any target accuracy. As G_f→0 and G_d→∞, Y/(iω)→C_f uniformly on that band, by the explicit rational formula on a compact interval away from zero. The apparent parallel capacitance exceeds C_d while the terminal loss tangent and sweep-rate dependence within the band can be made arbitrarily small. The properly measured local ratio V_f/Q_ac=iω/(G_f+iω C_f), where Q_ac=I/(iω), always has positive real part. Negative layer curvature inferred by subtracting 1/C_d from an inverse terminal capacitance would be spurious. For C_f=4, C_d=1, G_f=10⁻¹⁴ and G_d=1 in scaled units, the apparent capacitance stays within two parts per million of 4 and the terminal loss tangent is below 0.00041 on the six-decade band 10⁻¹⁰–10⁻⁴ in the numerical check. Each local capacitor is linear and positive. The constant-conductance control has no ferroelectric switching. Leakage and interface charges in actual MFIM experiments were studied separately. [Kittl et al., experimental critique](https://arxiv.org/abs/2003.00424) · [Device-level leakage and interface calculations](https://doi.org/10.1103/PhysRevApplied.15.034048)

A calibrated in-stack complex dielectric impedance, a bound on interface free-charge accumulation, and an independent FE voltage probe address this failure. A reference dielectric measured in a different boundary environment may have different leakage and susceptibility. In a true blocking equilibrium stack, (1) additionally permits an independent comparison with the polarization fluctuations after the geometric contribution is included. Measuring all these quantities on the same bias interval is consequential because the ordering or screening state can change with bias.
