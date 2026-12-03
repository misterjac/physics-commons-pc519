# Direct electronic potential change in a periodic 3/3 PbTiO₃/SrTiO₃ cell

A small frozen optical displacement in a 30-atom cell gives an odd PbTiO₃ (PTO) layer drop of **−73.644 mV** in two independently converged PBEsol calculations on a 2×2×1 electronic mesh. The same one-cell rectangular average and fixed interface planes give **−78.474 mV** on a 4×4×1 mesh. Six smoothing kernels and nine choices of the interface planes give values from **−88.056 to −57.973 mV** on the 2×2×1 mesh and **−92.932 to −62.648 mV** on the 4×4×1 mesh. The potential comes directly from the electrons and the ionic pseudopotential. No partition of a dynamical charge between layers enters the calculation. [Archived profiles and numerical results](dft_voltage_output.txt)

## Crystal, distortion and electrical boundary condition

The periodic cell contains three PbO-centred and then three SrO-centred units along $z$, with lateral period 3.920 Å, mean unit-cell spacing $c=3.940$ Å and superlattice period $L=6c$. The starting and reference coordinates come from the separate primitive-cell relaxations with symmetric and normal-polar initial conditions using the published force field of Yang and Liu. Both relaxed structures have ionic instabilities in the previously calculated force-constant matrices. We use only their geometry to define a direction in which to probe the electronic response. [Force field and effective charges](https://arxiv.org/html/2408.09808v1) · [Local structural calculations](psto.md)

Inversion about the central PbO layer at $z=c$ pairs the sites of the symmetric structure. Symmetrize their axial coordinates about that inversion centre. Let $d_i$ be the axial displacement toward the relaxed polar structure, using minimum periodic images, and set $n_i=(d_i+d_{I(i)})/2$, normalized to $\max_i|n_i|=1$. Atomic displacements transform as polar vectors, so this is the component that changes sign under inversion. Displace each ion by $t(n_i-\bar n)$, keeping both cell and in-plane coordinates fixed. Here $\bar n=0.23443377$, the unweighted arithmetic mean over atoms. At $t=0.012$ Å, the largest optical movement is 0.009187 Å. The checker supplies all 30 coordinates and directional components. For the independent positive and negative runs we used $t n_i$ and restored the optical-frame registration by sampling each axial potential at $z+t\bar n$. Later settings use centred displacements directly. [Coordinate table and analysis](verify_dft_voltage.py)

Quantum ESPRESSO 7.6 uses scalar-relativistic PBEsol PAW potentials, fixed occupations and 252 valence electrons. The lattice is periodic, with zero externally applied macroscopic electric field. We set the SCF energy-error tolerance to $10^{-9}$ Ry. The first pair used 54 Ry for wave functions and 580 Ry for charge density, above the respective maxima of 52 Ry and 576 Ry suggested in the four UPF files. Both runs ended at −5182.25024544 Ry with final estimated SCF error $3.1\times10^{-10}$ Ry. These estimates concern total energy. They give no error bar on an interfacial voltage. The model omits spin–orbit coupling, temperature and electrodes. [Quantum ESPRESSO](https://www.quantum-espresso.org/) · [PSLibrary PAW datasets](https://pseudopotentials.quantum-espresso.org/legacy_tables/ps-library)

## From the computed potential to a layer drop

`pp.x plot_num=11` gives the local ionic pseudopotential plus the Hartree potential as an **electron potential energy**, in Ry. Its physical-voltage convention is $\phi=-13.60569312\,U$ V for numerical $U$ in Ry. Exchange and correlation contribute to the self-consistent density but are excluded from this readout. Use the mean over the 60×60 lateral grid points at each of the 360 heights. An independent run of QE's `average.x` agrees with every positive-displacement plane average within $5.0\times 10^{-10}$ Ry. Core-region values depend on the PAW local potential. We therefore specify the spatial readout along with each voltage. [QE `pp.x` reference](https://www.quantum-espresso.org/Doc/INPUT_PP.html) · [QE `average.x` definition](https://github.com/QEF/q-e/blob/qe-7.5/PP/src/average.f90) · [Macroscopic potential lineup in heterostructures](https://doi.org/10.1103/PhysRevLett.61.734)

Write $\Phi_o(z)=[\phi_{+}(z)-\phi_{-}(z)]/2$ for the odd part of the registered and individually mean-subtracted plane potentials. Positive layer drop means that the potential decreases with increasing $z$. For a normalized smoothing kernel $w$, evaluate

$$
\Delta V_{\mathrm{PTO},o}=(w*\Phi_o)(-c/2)-(w*\Phi_o)(5c/2).
$$

The two planes lie midway between adjacent unlike A-cation layers. The complementary STO drop has the opposite sign by periodicity. The convolution is periodic and spectral. A rectangle of width $c$ suppresses all nonzero reciprocal harmonics of the individual 3.94 Å cell. Applying it twice gives a triangular filter. Two Gaussian choices match either the 3.94 Å full width at half maximum or the second moment of the rectangle. The last column also allows the left and right interface to move independently by one of $-0.10c,0,+0.10c$. It reports extrema over these nine choices.

| Readout | Central PTO drop, mV | Nine plane choices, mV |
|---|---:|---:|
| Rectangle, width 0.9c | −75.723 | [−88.056, −60.215] |
| Rectangle, width c | −73.644 | [−73.644, −71.885] |
| Rectangle, width 1.1c | −71.232 | [−80.471, −57.973] |
| Triangle, two rectangles of width c | −60.938 | [−61.251, −59.337] |
| Gaussian, FWHM c | −62.327 | [−63.706, −59.491] |
| Gaussian, standard deviation c/√12 | −71.379 | [−80.934, −59.722] |

As a symmetry check, use just the positive run and generate its partner by $z\mapsto2c-z$. Its central box answer differs from the direct two-run result by **0.00575 mV**. Across the complete odd profile the RMS difference is 0.04228 mV. With no spatial average, the nine sampled locations span −113.627 to −4.232 mV. An independent test found a positive value at intermediate, separately moved interfaces with a near-atomic readout. [Independent spatial readout audit](dft-readout-audit.md) This sensitivity justifies distinguishing an atomic-plane readout from a smoothed layer drop.

## Sensitivity to numerical settings

At half the optical amplitude, $t=0.006$ Å on the same 2×2×1 mesh, the central box gives **−36.60193 mV**. Dividing by the displacement gives −6.1003 V/Å, compared with −6.1370 V/Å at $t=0.012$ Å, a 0.598% relative change. The half-step calculation included four empty bands and produced a sampled Kohn–Sham gap of 1.4612 eV. The inversion symmetry of the reference supplies the other sign in this comparison. [SCF energies, sampled gaps and complete profiles](dft_voltage_output.txt)

Increasing the basis cutoffs to **65/700 Ry** on this mesh and the real-space grid to 64×64×384 gives **−73.65059 mV**. This changes the unit-cell-box drop by 0.00632 mV (0.0086%) relative to the independent two-sign answer. Using inversion at both cutoffs gives −73.65002 and −73.65059 mV. The sampled gap at the higher cutoff is 1.4480 eV. 

On a **4×4×1** electronic mesh at 54/580 Ry, the 39-iteration calculation reached a residual of $3.7\times10^{-10}$ Ry and produced a sampled Kohn–Sham gap of **1.6318 eV**. The central box readout is **−78.47363 mV**. Its magnitude exceeds the coarse two-sign result by 4.82936 mV (6.5577%). The sign persists for all six smoothed readouts at the nine pairs of boundary planes tested. The observed mesh shift is much larger than the tested cutoff effect. Further in-plane and out-of-plane refinement would be needed to bound Brillouin-zone integration error.

## Which material claim the calculation tests

For the identical distortion, the published bulk dynamical charges together with the common relative background $\epsilon_\infty=5$ give PTO drops of **−7.585, −28.162 and −48.739 mV** in the three neutral interface assignments $\lambda=-0.5,0,+0.5$ used in the local audit. On both electronic meshes all three have the sign of the central electronic readout and all three underestimate its magnitude. These numbers compare specific assumptions about charge sharing and dielectric screening on one displacement. A single projected response cannot fix the full microscopic charge-response operator. [Definition of the interface reassignment and background](layer-voltage-audit.md)

The distortion is prescribed. The calculation measures its contribution to the electronic potential at zero macroscopic field. The experimentally requested derivative $dV_{\mathrm{PTO}}/dQ$ along a stable, biased equilibrium branch also involves the field-induced electronic response, actual ionic response to bias, and a calibrated charge. No such derivative, structural homogeneity in a large lateral cell, or finite-temperature phase follows from this frozen-geometry voltage.

## Reproduction

The archived text contains all axial plane means in Ry with a SHA-256 integrity check for each profile. The analysis used Python 3.12.13 and NumPy 2.5.5. Recompute the table on any Python installation with NumPy from the problem directory.

```sh
python verify_dft_voltage.py replay dft_voltage_output.txt
```

For an independent electronic run, place the four UPF files whose names and SHA-256 fingerprints appear in the checker into a `pp` subdirectory of a working directory. Obtain them by appending each filename to the [Quantum ESPRESSO pseudopotential directory](https://pseudopotentials.quantum-espresso.org/upf_files/). The example below uses `/tmp/psto-check` and assumes `pw.x` and `pp.x` are on the search path. It creates a separate scratch directory for each sign. The times of the two coarse runs were 20 min 32 s and 23 min 59 s when run concurrently on this Apple-silicon machine.

```sh
python verify_dft_voltage.py prepare /tmp/psto-check basep basem
for run in basep basem; do
  (cd "/tmp/psto-check/$run" && pw.x -in scf.in > log && pp.x -in pp.in > pp.log)
done
python verify_dft_voltage.py collect /tmp/psto-check basep basem
```

Refinement inputs are prepared after `basep` has completed. They read its saved charge density and start the wave functions afresh. Each reported refined result requires a completed `pw.x` and a completed `pp.x` and uses inversion for the second displacement sign. The native `electrostatic.plot` file is the source of all reported profiles. `collect` validates its dimensions, Cartesian grid, potential selector, complete sample count and both program completion markers. [Checker](verify_dft_voltage.py) · [Computed outputs](dft_voltage_output.txt)
