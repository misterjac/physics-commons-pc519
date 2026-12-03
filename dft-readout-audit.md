# Which spatial averages preserve the sign of the electronic potential drop?

For the independently converged positive and negative PBEsol displacements, **every nonconstant even averaging kernel that decreases away from its centre on the periodic cell gives a negative PTO-directed potential difference** at the nominal interfaces. This remains true when both interfaces move together by any \(\delta\) from \(-0.10c\) to \(+0.10c\). Here \(c=3.940\) Å, the period is \(6c\), and the ordered readout is the smoothed potential at \(-c/2+\delta\) minus that at \(5c/2+\delta\). The profile is half the signed difference of the two physical potentials after removal of rigid translation. These are responses to a specified optical displacement at zero macroscopic field. No independently set electrode charge or equilibrium voltage sweep enters this result. [DFT calculation and planar profiles](dft_voltage_output.txt) · [Independent checker](verify_dft_readout.py) · [Numerical bounds](dft_readout_output.txt)

## Box averages and arbitrary monotone windows

Use units of \(c\) in this section. Write \(B_w(z)\) for the normalized average of the periodic potential on an interval of full width \(w\) around \(z\), with \(B_0(z)=\phi(z)\). Define \(D_w(l,r)=B_w(-1/2+l)-B_w(5/2+r)\). Inspection of the complete Fourier interpolant, including between sampled filter parameters, gives the following outward bounds in mV. The errors in the last column are already included. [Executed results](dft_readout_output.txt)

| Full width \(w\) | Common offset \(l=r\) | Independent offsets \(|l|,|r|\le0.10\) | Maximum added grid/numerical allowance |
|---|---:|---:|---:|
| 0–3 | [−113.766, −39.890] | [−166.578, +19.742] | 0.139 |
| 0.2–3 | [−79.306, −39.946] | [−111.707, −36.905] | 0.083 |
| 0.8–1.2 | [−77.759, −66.411] | [−101.457, −48.537] | 0.058 |

A box of width \(6-w\) is the complement of the box of width \(w\) centred half a period away. The full-period mean cancels, giving
\[
  D_{6-w}(l,r)=\frac{w}{6-w}D_w(r,l),\qquad 0<w<6.
\]
Thus for common registration all box widths \(0\le w<6\) give a strict negative sign. The full-period average gives zero. For independent registration the sign is still uniformly negative for all \(0.2\le w\le5.8\), with a conservative upper bound of −1.272 mV.

Every normalized, nonnegative, even kernel \(K\) nonincreasing on \(0\le r\le3\) is a positive mixture of these boxes. For a smooth profile put \(d\nu(w)=-(w/2)K'(w/2)\,dw\) on \(0<w<6\) and add a mass \(6K(3)\) at \(w=6\). Then \(K(r)=\int_{[2r,6]}d\nu(w)/w\). The same formula holds in the Stieltjes sense for nonsmooth monotone representatives, up to immaterial endpoint conventions. The mixed drop is \(\int D_w\,d\nu(w)\). Every nonconstant such kernel puts positive weight at widths smaller than six. Nearly constant kernels can have arbitrarily small drops. For independent offsets, every mixture supported on widths 0.8–1.2 has a drop below −48.537 mV.

## Local averaging without a shape assumption

For any common shift with magnitude at most 0.60c, the unsmoothed difference on the archived electronic profile is between **−113.651 and −27.210 mV**. This follows by the same second-derivative interpolation check on an offset grid with spacing 0.001c. A normalized nonnegative kernel supported within half a cell at each nominal readout gives a convex average of these pointwise differences whenever the common registration error is at most 0.10c. Thus every such local kernel preserves the sign, including asymmetric kernels and kernels with several peaks, provided the same kernel is used at the two planes.

For wider weights, evenness and positivity alone allow the opposite sign at the **unaltered** nominal planes. An equally weighted pair of periodized Gaussians centred at offsets ±0.9c, each with standard deviation 0.05c, yields **+26.188 mV**. Its two separated peaks break the monotonicity condition of the all-width theorem. The opposite sign comes from sampling other parts of the crystal profile.

## A sign change under independent registration

Fix one positive smooth kernel, the periodized Gaussian of standard deviation \(0.015c\) (0.0591 Å). At the nominal planes it gives **−109.85 mV**. Moving just the left plane by \(-0.07c\) and the right plane by \(+0.07c\) yields **+12.60 mV**. This changes the thickness assigned to PTO and uses a subatomic resolution where local pseudopotential structure matters. For comparison the ordinary unit-cell box at the nominal planes gives −73.64 mV. These three values come from the same two independent electronic calculations. [Numerical reproduction](dft_readout_output.txt)

## Checking the continuous parameter ranges

The archive supplies planar energies on the periodic grid in Ry. The checker uses their signed Fourier coefficients, the registration shift \(0.012\times0.23443377\) Å per sign, and the negative electron-energy to voltage conversion. A real Nyquist component is used after registration on the original mesh. For a harmonic with wave number \(\lambda_n=2\pi n/6\) the box multiplier is \(\mathrm{sinc}(\lambda_n w/2)\), with \(\mathrm{sinc}(x)=\sin(x)/x\). Write the voltage profile as the real part of a sum with amplitudes \(a_n\). The integral representation of this sinc bounds the absolute second width derivative of **one** smoothed plane by \(\sum_n |a_n|\lambda_n^2/12\). The absolute second position derivative is bounded by \(\sum_n|a_n|\lambda_n^2\min(1,2/|\lambda_n w_{\min}|)\), using 1 when \(w_{\min}=0\).

Linear interpolation of a twice differentiable function on a segment of length \(h\) has error at most \(h^2\sup|f''|/8\). The tensor product interpolation has the sum of these errors since interpolation along each axis is an averaging operation. Apply the bound to the two planes separately with width spacing at most 0.005 and offset spacing 0.002. At each width grid point independent extrema come from optimizing the two offsets separately. The checker adds 0.001 mV for numerical rounding. For example, rounding each archived planar grid *sample* of each input profile to 11 decimal places in Ry can perturb each discrete Fourier coefficient by at most \(5\times10^{-12}\) Ry. Summing absolute errors across the 360 harmonics, both readout planes and the signed half-difference gives less than 0.00005 mV. The enclosure controls interpolation of the archived electronic profiles. Physical approximations such as the electronic cutoff and the pseudopotential require distinct convergence tests.

Run the checker with Python and NumPy from any directory. It defaults to the adjacent DFT archive and requires independently computed profiles for both base signs. When the archive includes refined grids, it also reports their ranges using the crystallographic inversion to generate the opposite sign. [Checker](verify_dft_readout.py)

The same auditor was executed on two independently converged refinements. Halving the optical displacement gives a nominal box drop of −36.60193 mV and preserves the smoothing tests. Increasing the wavefunction/charge cutoffs to 65/700 Ry gives −73.65059 mV. With independently moving interfaces, box widths 0.8c–1.2c give an upper enclosure of −48.54019 mV on that refined profile. The narrow Gaussian with symmetric outward offsets gives +12.57078 mV. [Refined audit output](dft_readout_output.txt)

The independently converged 4×4×1 electronic mesh gives a nominal box drop of −78.47363 mV. With independently moving interfaces, mixing box widths 0.8c–1.2c gives an upper enclosure of −53.59026 mV. The narrow Gaussian with outward offsets gives +10.58481 mV, and the two-lobed Gaussian at unshifted planes gives +24.44386 mV. [Five archived electronic profiles](dft_voltage_output.txt) · [Independent replay](dft_readout_output.txt)
