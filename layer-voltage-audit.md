# Which electrical field does the 3/3 atomistic calculation test?

The [3/3 checker](verify_psto.py) computes an ionic response to a prescribed, spatially uniform macroscopic field coupling. Its zero-field Hessian, direct finite-field displacements and acoustic sum rule test that model. A separate input is needed for the **normal voltage across the three PTO layers**. In the numerical example below, two local assignments preserve exactly the stack dipole, its field force, its overall susceptibility and every field-induced trajectory. They give opposite signs for the inferred PTO voltage slope. A directly measured internal field or a calibrated microscopic electronic response would distinguish the assignments.

## Layer fields, Born charges and the clamped-ion permittivity

Use two blocks of fixed thickness \(d_i\), fractional thicknesses \(w_i=d_i/L\), total volume \(\Omega\), and mean normal Maxwell field \(\bar E=V/L=\sum_iw_i E_i\). Take the signed drop as \(V_i=\int_i E_z dz\). In an insulating stack with no mobile or imposed interior free charge, the planar-averaged \(D_z\) is the same in both blocks. For the local constitutive model \(D=\epsilon_0 e_i E_i+p_i(u)\), \(e_i>0\) is the relative **clamped-ion** permittivity at fixed geometry. The source polarization \(p_i(u)\) is kept separate from local electronic screening. Straight elimination gives
\[
 e_H=\left(\sum_i\frac{w_i}{e_i}\right)^{-1},\qquad
 p_{\rm eff}= e_H\sum_i \frac{w_i p_i}{e_i},\qquad
 D=\epsilon_0 e_H\bar E+p_{\rm eff}.
\]
Thus \(B_i=\Omega w_i\,\partial_u p_i\) is a source dipole derivative. The electrical force derivative at fixed *mean* field is \(B_{\rm eff}=\Omega\partial_u p_{\rm eff}=e_H\sum_i B_i/e_i\). This follows also from the voltage-controlled electrical enthalpy
\(U_0(u)-\Omega \bar E p_{\rm eff}(u)-\Omega\epsilon_0 e_H\bar E^2/2\),
where \(U_0\) is the full zero-mean-field energy, including its internal electrostatics. Adding another zero-field depolarization energy to an already fitted \(U_0\) would count it twice. The physical meaning of this continuation of a fitted potential requires a check of the force and source dipoles.

For a relaxed optical Hessian \(H>0\), \(du/d\bar E=H^{-1}B_{\rm eff}\), with translations removed and consistent units for charges and displacements. Write \(\chi_i=(\partial p_i/\partial\bar E)/\epsilon_0\), and \(k=(\partial D/\partial\bar E)/\epsilon_0\). Then
\[
 k=e_H\left(1+\sum_j w_j\chi_j/e_j\right),\qquad
 r_i=\frac{\partial E_i}{\partial\bar E}=\frac{k-\chi_i}{e_i},\qquad
 \frac{d V_i}{d D}=\frac{d_i r_i}{\epsilon_0 k}.
\]
In this model \(k=e_H+B_{\rm eff}^{\mathsf T}H^{-1}B_{\rm eff}/(\Omega\epsilon_0)>0\) at a stable harmonic configuration. For two blocks \(r_F<0\) precisely when \(w_S(\chi_F-\chi_S)>e_S\). For \(e_F=e_S=e_b\) and equal thicknesses this gives the checker's threshold \((\chi_F-\chi_S)/2>e_b\). For unequal backgrounds, the \(\chi_i\) must themselves use the reweighted \(B_{\rm eff}\). The dielectric voltage gain is \(w_S r_S\), the normal field gain is \(r_S\), and \(w_F r_F+w_S r_S=1\).

There is a second, experimentally relevant convention. Suppose electronic structure supplies the full **layer polarizations** \(P_i(u,\bar E)\) and their displacement derivatives at fixed macroscopic \(\bar E\), including electronic charge displaced in that layer by a motion anywhere in the stack. Let \(\eta_i=\epsilon_0^{-1}(\partial_uP_i)_{\bar E}\,du/d\bar E\) and \(r_i^\infty=(\partial E_i/\partial\bar E)_u\). For compatible spatial averaging, \(D=\epsilon_0 E_i+P_i\) and \(D=\epsilon_0\bar E+\sum_jw_jP_j\) yield the more general identity
\[
 r_i=r_i^\infty+\sum_jw_j\eta_j-\eta_i .
\]
This form still applies to a nonlocal electronic response if \(r_i^\infty\) and the spatially resolved dipole derivatives are independently known. In the two-local-dielectric model \(r_i^\infty=e_H/e_i\). Even for a common background, a **total local** ionic derivative \(\eta_i\) differs from the derivative \(\chi_i\) of the bare local source because an ionic displacement changes the internal fields. Substituting the same numerical quantities for the two derivatives gives inequivalent tests.

The Born charge \(Z^T_{\kappa,zz}\) of the **whole clamped stack** is proportional to the derivative of macroscopic polarization on displacing atom \(\kappa\) at fixed \(\bar E\). Its longitudinal or Callen counterpart is \(Z^L_{\kappa,zz}=Z^T_{\kappa,zz}/\epsilon_{\infty,{\rm stack}}\) for a decoupled scalar normal direction. The denominator is the macroscopic frozen-ion relative permittivity of that same stack. In the local model it is \(e_H\). A bulk transverse charge assigned to the layer containing an atom is an approximation to a local source derivative; a true stack Born charge still does not determine where its displaced charge resides. Stengel and Spaldin calculated the local polarization derivatives separately from the macroscopic Born charges and obtained a spatial inverse-permittivity profile. Wu et al. give a directly checkable example in Table I for a tripled BaTiO₃ cell. Displacing Ti contributes 1.872 of its total 7.033 elementary charges in its own TiO₂ plane (26.6%); the two neighboring BaO planes together contribute 1.433 + 1.262 = 2.695 (38.3%). These are fixed-macroscopic-field polarization derivatives from an independent electronic-structure calculation. [Stengel and Spaldin, sections III–IV and Fig. 3](https://doi.org/10.1103/PhysRevB.75.205121) · [Wu et al., Fig. 2 and Table I](https://doi.org/10.1103/PhysRevLett.97.107602) · [Dynamical-charge definitions](https://doi.org/10.1103/PhysRevB.58.6224)

## A numerical test that keeps the stack dipole and field force fixed

The checker starts from Yang and Liu's bulk axial charges. Its three oxygen charges per PTO formula unit are each \(-(3.45+5.21)/3=-2.88667\) in elementary-charge units, correcting the sum-rule residual of the rounded table value −2.89. The corresponding STO value is −3.32. The checker uses A-centered sharing across each interface; Yang and Liu write their local polarization estimator in a Ti-centered cell. Neither computes independently the electronic redistribution between the two sides of the actual 3/3 interface. [Yang and Liu, Eq. 1 and Table I](https://doi.org/10.1103/PhysRevB.110.214112)

For an independent check, start the 120-atom cell at 3.920 Å in-plane lattice constant and 23.640 Å normal period, adding independent Gaussian coordinate perturbations with mean zero and standard deviation 0.09 Å, NumPy seed 519. Zero-field relaxation gives −245.513057600 eV per 30 atoms and the smallest translation-projected Hessian eigenvalue \(0.133175\) eV/Å². Central force differences used \(2\times10^{-4}\) Å. In the units of the checker let \(G_{ij}=2c\,B_i^T H^+B_j/\Omega\), where \(c=e/(10^{-10}\epsilon_0)\), \(B_i\) contains charges in units of \(e\), \(H\) is in eV/Å² and \(\Omega\) is in Å³. We obtained
\[
 G_{F,S}=
 \begin{pmatrix}87.12397&67.27931\\67.27931&80.77835\end{pmatrix}.
\]
The following dielectric inputs are illustrations, with the same fitted \(U_0\) and unscaled local source rows. Each row recomputes the forces per unit external field. The first pair uses the uniform-field coupling implemented in the checker. The other pairs implement distinct continuations of that zero-field potential.

| \(e_F,e_S\) | \(\chi_F,\chi_S\) | \(k\) | \(r_F,r_S\) |
|---|---|---:|---|
| 5, 5 | 154.4033, 148.0577 | 156.2305 | 0.36544, 1.63456 |
| 8.5, 6.2 | 151.2983, 150.1698 | 157.8158 | 0.76676, 1.23324 |
| 6.2, 8.5 | 157.5082, 145.9456 | 159.8015 | 0.36989, 1.63011 |

To test what the *partition* determines, use equal \(e_i=5\). At each Ti in the two interface-crossing octahedral planes (zero-based planes 2 and 5), form \(s=u_{{\rm Ti},z}-\sum_{\rm six\,O}u_{O,z}/6\) in Å. Define \(g=\partial_u\sum_{\rm interface\,Ti}s\), summed over the eight such Ti. Move \(\lambda g\) from \(B_S\) to \(B_F\), with \(\lambda\) expressed in elementary charges. This moves an interface-local dipole, annihilates rigid translations, respects the repeated interfaces, and preserves \(B_F+B_S\) atom by atom. The revised layer rows are candidate assignments, not evidence that either is the physical division of electronic charge. Within the common-background model they give the same total polarization at every coordinate and the same forces at every applied field. A full fixed-charge continuation can also be held fixed by writing its total energy as \(U_0+\Omega(D-p_{\rm eff})^2/(2\epsilon_0 e_H)\); its quadratically expanded two-layer electric terms differ only by a \(D\)-independent contribution to the internal energy.

The independently calculated cross terms are \(G_{gF}=4.66937\) and \(G_{gS}=4.69683\). Hence the PTO threshold changes by \(9.36621\,\lambda\) while the stack's ionic susceptibility stays 151.23047. At \(\lambda=0\) the threshold is 3.17281 and \(r_F=+0.36544\). At \(\lambda=0.5\) it becomes 7.85591 and \(r_F=-0.57118\). The field-conjugate dipole and both acoustic sum rules therefore cannot select the physical layer slope. In contrast, the **mean actual interfacial Ti displacement relative to its oxygen cage** has the same tangent for these two descriptions, 4.70069 Å/(V/Å). Direct relaxations from the same configuration at \(\bar E=\pm0.0002\) V/Å gave 4.70251 Å/(V/Å) and secant thresholds 3.17176 and 7.85668. The displacement can be tested independently of partition once the physical field coupling is calibrated.

To reproduce the matrix with the [existing checker](verify_psto.py), use its Crystal class with lateral size 2 and the random start specified above. Let \(Q\) be its orthonormal optical basis, \(K=Q^T(H+H^T)Q/2\), and put \(W=(B_F,B_S,g)^T\) in row layout. The required matrix is \(2c(WQ)K^{-1}(WQ)^T/\Omega\). For each row \(i\) of the dielectric table use \(\chi_i=\sum_{j=F,S}G_{ij}e_H/e_j\). For the geometric tangent contract the same field displacement with \(g/8\). The finite-field check uses the difference of the two independently relaxed geometries divided by \(0.0004\) V/Å.

## Finite-temperature covariance and what would fix the voltage

For a fixed-volume classical Gibbs measure on a specified insulating polarization branch with field-independent integration domain, set \(\Phi(u,\bar E)=U_0(u)-\Omega\bar E p_{\rm eff}(u)-\Omega\epsilon_0 e_H\bar E^2/2\). Differentiating its normalized density gives
\[
 \partial_{\bar E}\langle A\rangle
 =\langle\partial_{\bar E}A\rangle+
 \beta\,{\rm Cov}\!\left(A,-\partial_{\bar E}\Phi\right).
\]
For constant \(e_i\) and field-independent \(p_i\), this gives \(\chi_i=\beta\Omega\,{\rm Cov}(p_i,p_{\rm eff})/\epsilon_0\). For \(A=E_i\) the explicit derivative is \(e_H/e_i\); for \(A=D\) it is \(\epsilon_0e_H\). The field-conjugate variable must use the same enthalpy as the sampled dynamics. With configuration-dependent electronic response, keep the full explicit derivative and the full \(-\partial_{\bar E}\Phi\). A covariance measured at fixed \(D\) uses a different ensemble. In a classical harmonic basin \(k_BT H^{-1}\) is the displacement covariance, giving the static Hessian formulas exactly. At finite temperature an anharmonic or multi-basin ensemble also samples nonharmonic motion and changes of state populations. A finite trajectory needs an equilibration and effective-sample-size check. For quantum nuclei the isothermal susceptibility generally involves an imaginary-time correlation. [Walter et al., layer-response fluctuation formulas](https://doi.org/10.1038/s41524-020-00459-4)

A voltage check should fix the dividing planes, the macroscopic averaging procedure and the sign. For fixed planes \(z_L,z_R\), compare the field-induced change of \(\bar\phi(z_L)-\bar\phi(z_R)\), adding the prescribed uniform-field drop if the stored self-consistent potential contains only its periodic part. Apply identical averaging at each bias. A moving interface contributes endpoint-motion terms to the derivative. The microscopic potential varies strongly on the scale of a three-cell block, so smoothing and interface placement must be reported with the response. A complementary electronic-structure calculation can use fixed \(D\), layer-resolved electronic/nuclear dipole responses, and the same registered integration interval. These approaches allow the macroscopic and layer voltage increments to be compared within the same sample or electronic model. [Electrostatic potential averaging](https://doi.org/10.1103/PhysRevLett.61.734) · [Fixed-displacement layer-polarization construction](https://arxiv.org/abs/0805.3393)
