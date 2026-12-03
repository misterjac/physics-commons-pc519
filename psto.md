# What a published atomistic potential predicts for 3/3 PbTiO₃/SrTiO₃

A state that appears stable when every lateral cell moves together can lower its energy when adjacent cells distort in opposite directions. We tested this explicitly in the public Pb/Sr titanate potential of Yang and Liu. The authors applied their potential to 10/10 oxide superlattices. Here the crystals contain three PbTiO₃ (PTO) and three SrTiO₃ (STO) layers per period, with fixed lateral lattice constants and a fixed normal period. This is a new static calculation on their model. It is independent of Graf’s adjusted second-principles Hamiltonian. [Yang and Liu, methods and effective charges](https://arxiv.org/html/2408.09808v1) · [Published force field, pinned revision](https://github.com/JiyuanY/Skyrmion-nucleus/blob/9510ca7d19a76f6bd7aca11d9db07f34c2b3c810/model/compress01.pb) · [Original Graf data and Hamiltonian](material-hamiltonian.md)

## A polar minimum destabilized by doubling the lateral cell

At a lateral lattice constant of 3.920 Å and a normal period of 23.640 Å, we relaxed all 30 atoms in the primitive chemical cell (90 Cartesian degrees of freedom). Four initial distortions find four stationary structures. Each can also occupy a 2×2 lateral cell by simple repetition. Finite differences of all forces following independent atomic displacements in one primitive repeat determine four exact Fourier blocks of the force-constant matrix for that larger periodicity. The three rigid translations were removed at the zone center. Signs of the softest curvatures were also checked by an independent pair of collective displacements. The numerical step for single coordinates was 0.0002 Å.

| Initial polar displacement | Relaxed energy, eV/30 atoms | Softest zone-center stiffness | Softest alternating checkerboard stiffness |
|---|---:|---:|---:|
| Symmetry preserving | −245.35771148 | −2.46279 | −0.30712 |
| In the plane | −245.49542989 | −0.88034 | −0.13656 |
| Along stacking axis | −245.43975991 | −1.48194 | −0.32022 |
| Both components | −245.50829311 | +0.27720 | −0.20015 |

The stiffness units are eV/Å² for Cartesian displacements of unit Euclidean norm. The mixed primitive state passes **all 87 internal displacements at zero wave vector**. In the doubled cell there are two negative checkerboard-mode eigenvalues. Seeding such distortions and relaxing all 120 atoms yields a lower configuration at −245.51305760 eV/30 atoms, a gain of 0.159 meV/atom. Its full 357-dimensional internal Hessian has a lowest stiffness of +0.13317 eV/Å². Of ten modulated or random starts, eight reached the lower energy to the printed precision. The other two converged 0.0295 meV/atom higher. This is numerical local stability in this finite cell at zero temperature. The result supplies an actual energy-lowering competitor to the primitive state. It does not settle the ground state at arbitrary wavelengths or stresses. The largest displacement of a Ti site relative to the center of its six oxygen neighbors was 0.20746 Å, so the structure does not represent an undistorted lattice. [Full zone and relaxation results](psto_output.txt)

## Converting ionic response to a putative layer voltage

We applied a uniform axial force proportional to the published diagonal effective charges. In the A-centered convention Pb and Sr each belong to their own cell, each Ti is shared by eight cells, and each oxygen by four. For the six-layer periodicity, the Ti and two oxygens at each half-integer height share their weight equally between the two adjacent A planes. The third oxygen lies at integer height. We adjusted the last decimal of the rounded bulk oxygen charges to enforce exact neutrality of both materials. The total force on a rigid translation then vanishes. The two charge gradients are denoted by b_f and b_d. With Hessian H and the pseudoinverse restricted to internal displacements, the force response is du/dE=H⁺(b_f+b_d). The susceptibilities below are relative to vacuum permittivity and refer to the applied macroscopic field. All geometries are clamped.

For the relaxed 2×2 state the ionic susceptibilities are 154.4037 (PTO) and 148.0580 (STO). The corresponding threshold e*=(χ_f−χ_d)/2 is 3.1728. Directly relaxing with positive and negative forces at three different field magnitudes gives thresholds 3.1726, 3.1714 and 3.1672, up to 0.001 V/Å (23.64 mV across one period). Each value is a symmetric secant of a particular local branch. The local Hessian gives the zero-bias derivative. These observables quantify the response of the chosen layer dipoles.

For a common relative electronic background ε∞, if these dipoles are the source polarizations in D=ε₀ε∞E_i+P_i with no free interfacial charge, equal layer thicknesses give 2 dV_f/dV=1−e*/ε∞. A background of 5 gives a positive normalized slope of approximately +0.365. Using a different definition of the layer charge, or introducing different clamped-ion dielectric constants, changes the calibration, including the electric-field force vector when required by electrical work. The trained energy and forces do not supply a microscopic electrostatic potential or a unique layer-resolved electronic charge. Results for different conventions cannot determine the physical voltage of a fabricated sample. [Independent layer-voltage audit and a sign-reversing interface assignment](layer-voltage-audit.md) · [Structural comparison in 6/6](graf-crossmodel.md)

## Epitaxial sensitivity

We repeated four unrestrained 2×2 ionic relaxations at each of eight lateral constants from 3.84 to 4.02 Å, holding the normal dimension fixed. At each spacing the lowest-energy structure found has positive optical curvature at this supercell period. At 3.94 Å the threshold is +3.87. At 3.99 Å it is −8.45 even though both ionic susceptibilities exceed 800. The maximum measured positive threshold on the eight points is below 4. Agreement under halving the field step is particularly important near the large susceptibilities at 3.99–4.02 Å. No interval exclusion between the sampled lattice constants follows. [Epitaxial scan, including step dependence](psto_strain_output.txt)

## Reproduction

The original model is 260,751,253 bytes. The two scripts verify its SHA-256 hash before evaluating it. The calculation used Python 3.12, deepmd-kit 3.2.0 with the TensorFlow 2.18.1 CPU backend, NumPy and SciPy. In the tasks folder, with the original downloaded file named `compress01.pb`, run the following.

```sh
python verify_psto.py --model compress01.pb
python verify_psto_strain.py --model compress01.pb
```

[Static checker](verify_psto.py) · [Strain checker](verify_psto_strain.py)

## Reproduction across minimizations, 3 December 2026

A second evaluation with the pinned potential selected the in-plane M seed for the lowest tested 2×2 state; the original run selected the mixed M seed. Both give −245.51305760 eV per 30 atoms to the digits printed and the same threshold 3.1728. The normal Γ seed can converge to different local minima, −245.51217265 or −245.51305760 eV per 30 atoms. The energy comparison is over tested initializations. A seed label does not identify a unique equilibrium phase. In the independent substrate scan the threshold estimates differed from the archived run by at most 0.0005 at the printed precision. The sign of each threshold was reproduced. The archived tables retain the original run.
