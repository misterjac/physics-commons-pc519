# A material-scale prediction and a test of the ideal electrical boundary conditions

The homogeneous equilibrium test can be applied with experimentally informed SI parameters. Consider a polar-axis-normal Sn₂P₂S₆ slab, abbreviated SPS, as a candidate. Bulk SPS has a continuous ferroelectric transition close to 337 K. We use a published one-component material parameterization, a proposed linear dielectric load, and a thickness in the range of films actually fabricated. The bulk fit and the reported film data belong to different specimens. This calculation gives specific signal sizes and the parameter accuracy that a fabricated stack would have to meet. [Bulk and film parameter sources](https://doi.org/10.1103/PhysRevApplied.18.024045) · [Measured SPS films](https://doi.org/10.1134/S1063784209110127)

## A three-dimensional lower bound convenient for experimental geometry

For the geometry, natural polarization surface conditions and notation of the [slab proof](continuum.md), let h be the FE thickness, d the dielectric thickness and q the lateral angular wave number. The eliminated Maxwell operator before inversion is A_q=ε_fz I+ε_ft q² J*J+Y_d(q)|1⟩⟨1|, with J the integral from the bottom electrode to z. The norm ‖J‖=2h/π follows by the sharp Dirichlet-at-zero/Neumann-at-h Poincaré inequality on a line. Also q coth(q)≤1+q²/3 for q≥0, from the positive partial fraction expansion of coth. Thus A_q≤(A₀+B q²)I on every axial waveform, with

    A₀=ε_fz+h ε_dz/d,     B=4 ε_ft h²/π² + h ε_dt d/3.

This controls the *entire* thickness profile without a lower estimate on the axial gradient coefficient. With lateral gradient stiffness g_t>0 and nonnegative axial gradient stiffness, write κ=1/A₀ and x=g_t/(Bκ²). The infimum of g_t q²+1/(A₀+Bq²) yields the all-mode lower bound

    Λ_low = κ                         if x≥1,
            κ√x(2−√x)                 if 0<x<1.                        (1)

A negative minimum f″≥−a is stabilized globally if Λ_low>a. In particular any class of continuous Landau transitions with globally nonnegative quartic and sixth-order coefficients, fixed positive permittivities and g_t bounded away from zero at the bare transition has a homogeneous negative layer branch sufficiently near the bare transition on its low-temperature side. This remains true for an unbounded lateral sheet in the planar insulating model. The width of the temperature interval depends on geometric and constitutive coefficients. An independent determination of a competing first-order phase or unaccounted strain instability would require including that phase in the minimization.

## Input values, finite-bias signal and explicit tolerance margin

Take f=−a P²/2+b P⁴/4+c P⁶/6 with a=α_T(T₀−T). From Table I of Morozovska et al. use α_T=1.44×10⁶ m/(F K), T₀=337 K, b=9.40×10⁸ J m⁵/C⁴, c=5.11×10¹⁰ J m⁹/C⁶, ε_f=7 ε₀, g_t=2×10⁻¹⁰ m³/F and g_z=5×10⁻¹⁰ m³/F. The article estimates the background from the refractive index and the gradient scale from a domain-wall width. All coefficients are effective inputs to this model. Real bulk dielectric measurements close to the transition also find departures from the simplest Curie–Weiss law. A device must calibrate its *clamped film* curvature and spatial gradient response. We take h=500 nm, d=5 nm and T₀−T=1 K. The three dielectric permittivities in the table are specified design inputs. [Published parameter table](https://doi.org/10.1103/PhysRevApplied.18.024045) · [Dielectric critical measurements](https://doi.org/10.1080/00150199708216182)

| Relative load permittivity | Lower stiffness Λ_low (10⁶ m/F) | Dielectric small-signal voltage gain at zero bias | Half-width in external voltage of the negative-slope interval |
|---|---:|---:|---:|
| 9 | 10.975 | 1.0116 | 1.377 V |
| 100 | 8.152 | 1.1461 | 0.1142 V |
| 200 | 5.588 | 1.3423 | 0.05173 V |

Here Λ_low is compared with a=1.44×10⁶ m/F. At fixed P the field is E=f′(P), charge per area is D=P+ε_f E, internal voltage is hE and applied voltage is hE+rD, with r=d/ε_d. The branch endpoints are P=±P_* with P_*²=2a/[3b+√(9b²+20ca)]. There |D|=0.0221115 C/m², and the magnitude of the internal FE voltage drop is 10.704 mV in all three designs. The zero-bias derivative dV_FE/dD=−ha/(1−ε_f a)=−0.72006 m²/F and dielectric voltage gain r/[r−ha/(1−ε_f a)] depend differently on the load. These numbers specify directly measurable voltages in addition to an inferred capacitance enhancement.

For an explicit sensitivity calculation, allow h=490–510 nm, d=4.9–5.1 nm, ε_f/ε₀=6–9, ε_d/ε₀=190–210, g_t≥3×10⁻¹¹ m³/F, α_T=1.44–1.60×10⁶ and T₀−T=0.9–1.1 K. These are prescribed parameter ranges rather than sampled confidence intervals. Maximize A₀ and B separately using the unfavorable geometric and material endpoints and minimize g_t. The lower bound (1) is then 2.88186×10⁶ m/F, above the entire curvature range up to 1.76×10⁶ m/F. The zero-bias gain lies between 1.2650 and 1.5167 by monotonicity of the explicit formula. The same convexity check remains valid for any b,c≥0. The width of the stated finite-bias voltage interval was calculated with the nominal nonlinear coefficients. Coefficients in a different film, off-axis texture, chemical changes and built-in fields require their own measurements.

The 10.704 mV estimate uses the listed local coefficients as the effective coefficients of the operative film. If those coefficients describe a mechanically free bulk crystal, explicit biaxial clamping changes the quartic response even at zero residual strain. Two independently reported mechanical parametrizations predict 2.31 and roughly 10.4 mV while keeping the same electrical design. [Compatible three-dimensional strain and clamping](elasticity.md)

## What the real SPS film data already exclude

Sandzhiev et al. studied thermally evaporated 0.5–8 μm films including films on glass and aluminium. Their frequency and thickness dependence and asymmetric capacitance curves were explained by Schottky-type surface barriers. They estimated approximately (1–3)×10¹⁷ cm⁻³ traps participating in recharging under the reported paraelectric measurement conditions. Their 4-μm films gave room-temperature effective permittivities about 70–100 on glass and 40–70 on aluminium. They report variation of the apparent transition temperature and substantial built-in effects. These specimens do not provide evidence that the nominal T₀ and bare curvature used above hold in a 500-nm insulating stack. [Measured film behavior and trap estimate](https://doi.org/10.1134/S1063784209110127)

The full singly charged areal inventory at those reported trap-density scales through 500 nm is 0.0080–0.0240 C/m². That is 36–109% of the entire predicted branch-endpoint electrode charge. This inventory is a scale comparison, not a finding that every trap moves to an interface or that the trap estimate applies to a different specimen or to every frequency. A quantitative measurement on this family needs a same-stack bound on the actual mobile charge, a layer voltage probe that can resolve a few millivolts, and a structural measurement during the bias sweep. The [screening analysis](screening.md) gives a separate equilibrium test for mobility inside the FE.

[Verification program](verify_material.py) · [Executed values](material_output.txt)
