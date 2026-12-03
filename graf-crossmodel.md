# An independent energy test on the four published 6/6 PbTiO₃/SrTiO₃ structures

At a common square in-plane lattice constant of 3.915 Å, the Yang–Liu potential assigns a lower energy to a laterally textured 6/6 configuration than to the relaxed in-plane-monodomain candidate seeded from Graf et al. Figure 2b. This holds both with the normal period clamped at 47.4 Å and with the normal period free at zero applied normal stress. It is a zero-field potential-energy comparison for a specified Hamiltonian. For PC-519 it establishes that relaxed competing textures can matter at the same mechanical boundary conditions. It supplies neither the finite-temperature free energy nor an electrical response measurement. [Graf et al.](https://doi.org/10.1038/s41563-022-01332-z) · [Yang and Liu, computational methods](https://doi.org/10.1103/PhysRevB.110.214112)

## Four complete deposited structures

The source gives three 8 × 8 × 12 perovskite-cell structures and one 2 × 8 × 12 structure. We imported all atomic species, fractional coordinates and triclinic cell parameters as deposited. Figure 2a is the multi-OOP seed, b the mono-IP seed, and c and d the two mixed seeds. The authors’ nominal strains refer to 3.901 Å. Their coordinates refer to the 6/6 stack, whereas the well-known strain-resolved response curves include a different 3/3 stack. The first calculation uses the exact unaveraged original coordinates, with respectively 3,840, 3,840, 3,840 and 960 atoms. The RMS here is the square root of the mean squared **vector** force magnitude. [Original Figure 2 coordinates](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41563-022-01332-z/MediaObjects/41563_2022_1332_MOESM2_ESM.txt)

| Fig. 2 | Native in-plane period per unit cell (Å) | Native normal period (Å) | Independent energy (eV/atom) | RMS force (eV/Å) | Largest atomic force (eV/Å) |
|---|---:|---:|---:|---:|---:|
| a | 3.862346 | 48.196588 | −8.178187681 | 0.206962 | 0.581661 |
| b | 3.940373 | 47.035851 | −8.182659474 | 0.098809 | 0.199943 |
| c | 3.905261 | 47.519242 | −8.181641656 | 0.136405 | 0.451316 |
| d | 3.916965 | 47.271528 | −8.182370945 | 0.104321 | 0.324361 |

All four source geometries have appreciable forces under this second potential. Directly ordering their native energies would mix different mechanical constraints. The learned potential maps local atomic environments with a 6 Å cutoff to energies. Yang and Liu describe its PBEsol training data as configurations of PTO, STO, and compositionally mixed bulk PSTO. They applied it to topological textures in 10/10 stacks. Wu et al. report a mean absolute energy fit error of 0.825 meV/atom for their 19,119-configuration PSTO database. This exceeds the energy separations below. Errors of two similar configurations can be correlated, so that fit statistic gives no uncertainty interval for the differences between these four 6/6 interface states. Numerical precision in the table applies to evaluation of the deposited model. [Training and superlattice tests](https://doi.org/10.1103/PhysRevB.110.214112) · [Training methodology](https://doi.org/10.1103/PhysRevB.107.144102) · [Deposited model](https://github.com/JiyuanY/Skyrmion-nucleus/blob/9510ca7d19a76f6bd7aca11d9db07f34c2b3c810/model/compress01.pb)

## Fixed strain and common normal boundary conditions

I chose a common lateral period of 3.915 Å (about +0.36% relative to Graf’s reference) between the two native mixed seeds. Affine transfer of the fractional coordinates to a common orthorhombic cell removes the small native shear. For efficiency we average Cartesian site offsets over lateral translations to produce 8 × 2, 2 × 2, 2 × 8 and 2 × 8 cells, respectively, keeping the complete 12-layer period. Before transfer we evaluated the original and the folded structures separately. The largest displacement introduced by folding is 0.001925 Å (seed c), with a native energy shift of −0.000641 meV/atom; for a and b the energy change is below 0.000001 meV/atom. Folding d simply reorders its atoms. The relaxation allows all ions in each of these cells to move. Each final configuration tiles an 8 × 8 cell, so the more textured state is a genuine allowed competitor to the smaller-period candidate. A separate direct potential evaluation on the common 3,840-atom replicas of all eight endpoints reproduced the reduced-cell energy to within 5.4 × 10⁻¹⁵ eV/atom and every atomic force to within 1.7 × 10⁻¹³ eV/Å. The energies do not bound unidentified lower minima.

At fixed normal period all final maximum force norms are below 0.00086 eV/Å. The geometric diagnostic is the displacement of Ti from the mean of its six oxygen neighbors. Within each Ti plane, subtract its plane-average normal component, then take the RMS over all Ti sites. This quantity detects modulated axial distortions without substituting an assumed effective charge for a polarization measurement. The relaxed mono-IP seed also retains an in-plane Ti–O displacement of 0.1181 Å RMS at fixed normal period. [Executed numerical results](graf_crossmodel_output.txt)

| Seed | Difference from relaxed b at fixed normal period (meV/atom) | Axial modulation at fixed normal period (Å RMS) |
|---|---:|---:|
| a | −0.138497 | 0.125677 |
| b | 0 | 0.000004 |
| c | −0.131723 | 0.127856 |
| d | −0.019429 | 0.128682 |

In a second calculation, each fixed-cell endpoint is the starting structure, the lateral deformation and all shear strains remain fixed, and the normal lattice vector relaxes along its own axis. For logarithmic normal strain the energy derivative at fixed fractional coordinates is the negative normal virial. The checker verifies this identity by a two-sided energy difference before each cell optimization. At zero applied normal stress the external mechanical work on this degree of freedom vanishes, so the optimized energies per atom are directly comparable.

| Seed | Relaxed normal period (Å) | Energy relative to b (meV/atom) | Axial modulation (Å RMS) | Largest force (eV/Å) |
|---|---:|---:|---:|---:|
| a | 47.23012 | −0.104269 | 0.109319 | 0.000154 |
| b | 47.17871 | 0 | <0.000001 | 0.000120 |
| c | 47.17100 | −0.149667 | 0.105658 | 0.000180 |
| d | 47.17908 | −0.029985 | 0.106923 | 0.000116 |

The maximum absolute residual normal stress across these four runs is 0.00030 GPa. Freeing the normal period changes which textured endpoint has the lowest calculated energy among the four. The most favorable textured competitor is lower than b by 0.1385 meV/atom for clamped thickness and 0.1497 meV/atom for free thickness. These energies compare explicitly constructed configurations. A small residual force demonstrates approximate stationarity. Proving minimality among all spatially uniform arrangements would additionally require controlling all their structural branches.

## Testing a small modulation of b

The relaxed b structure has a 2 × 2 lateral repeat. We tiled its zero-normal-stress endpoint four times along x, kept its optimized normal period, and searched for a low force-constant mode in the sector whose displacements in the four repeats have the pattern `(u,v,−u,−v)`. Here u and v are independently variable three-component displacement vectors for every ion in the 240-atom base. A translation by half the enlarged period reverses the perturbation, so there is no linear-in-amplitude energy term in this sector even for a small residual force in the base structure. A finite difference of symmetry-related forces gives a Hessian-vector product. A Lanczos search gave a low numerical curvature of +0.0847 eV/Å² in this particular sector. We normalized its vector by its largest atomic displacement and evaluated the full energy directly at both signs.

| Maximum atomic displacement (Å) | Mean energy change over the two signs (meV/atom) |
|---:|---:|
| 0.005 | +0.0001680 |
| 0.015 | +0.0015198 |
| 0.040 | +0.0111804 |

The two signs agree to the displayed precision. Those displacements cost energy although a finite textured configuration in this same force field has lower energy. This directional check leaves other wave vectors and other eigenvectors open. It gives no activation barrier or switching time.

## Reproduction and physical scope

Use Python with DeepMD-kit 3.2.0, its TensorFlow backend (tested with TensorFlow 2.18.1), NumPy, SciPy and ASE (tested with 3.30.0). Download the two linked original files. The model uses Git LFS. Select **Download raw file** on its publisher’s repository page to obtain the approximately 249 MiB protobuf file. The script checks both SHA-256 digests before calculation. The checker uses two intra-operation CPU threads, one inter-operation thread, and a temporary plotting cache. [Coordinates](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41563-022-01332-z/MediaObjects/41563_2022_1332_MOESM2_ESM.txt) · [Versioned model](https://github.com/JiyuanY/Skyrmion-nucleus/blob/9510ca7d19a76f6bd7aca11d9db07f34c2b3c810/model/compress01.pb)

```sh
python verify_graf_crossmodel.py --coordinates 41563_2022_1332_MOESM2_ESM.txt --model compress01.pb --mode-test
```

All calculations are periodic and at zero applied electric field. The energy model supplies no measured terminal free charge or layer voltages, and the Ti–oxygen displacement is a geometric measure. Determining the sign and range of a layer capacitance would require a calibrated field/charge coupling and a bias-dependent calculation or measurement in the same electrical ensemble. Thermal fluctuations, longer lateral wavelengths, other layer periods and free electrodes can affect equilibrium. These data quantify the competing energy scale in 6/6 and cannot rank the competing 3/3 branches from the earlier work. [Verification program](verify_graf_crossmodel.py) · [Executed output](graf_crossmodel_output.txt)
