# Holding charge fixed in a 30-atom PTO/STO model

## Two finite-volume electrical ensembles

Use the periodic, clamped (PbTiO₃)₃/(SrTiO₃)₃ crystal, the public Yang–Liu potential $U_0$, the bounded crystalline displacement domain and the same two ionic source dipoles $P_f,P_d$ as in the field-controlled calculation. Write $P=(P_f+P_d)/2$, volume $\Omega=(3.920\ {\rm Å})^2(6\times3.940\ {\rm Å})$, and $L_f=L/2$. We chose **300 K, a common background $b=6$, and $D=0,\pm0.020\ {\rm C/m^2}$** before obtaining the samples. We define a specific charge-controlled continuation of the fitted zero-mean-field energy,
$$
 U_D(u)=U_0(u)+\frac{\Omega(D-P(u))^2}{2\epsilon_0 b}.
$$
The field integrals across the stack and PTO in this model are $L(D-P)/(\epsilon_0 b)$ and $L_f(D-P_f)/(\epsilon_0 b)$. The cell is neutral. $D$ represents an imposed free surface-charge density through the electrical boundary condition. The simulation contains no electrode atoms or physical local electronic potential probe. [Potential and bulk Born charges](https://doi.org/10.1103/PhysRevB.110.214112) · [Local voltage and charge conventions](layer-voltage-audit.md)

Integrating $\exp[-\beta(U_D-\Omega ED)]$ over $D$ gives the field ensemble with ionic weight $\exp[-\beta(U_0-\Omega E P)]$ and $\langle D\rangle_E=\epsilon_0 b E+\langle P\rangle_E$. Conversely the zero-field ionic draws give the fixed-$D$ measure by weighting with $\exp[-(D-P)^2/(2s^2)]$, where $s^2=\epsilon_0 b k_BT/\Omega$. These are exact finite-system identities for the selected continuation. Put $i=f$ for PTO and $i=\mathrm{stack}$ with $P_i=P$ for the whole stack. In the following units an unchanged ionic dipole would give a slope of one,
$$
 g_i^Q=\epsilon_0 b\frac{d\langle E_i\rangle_D}{dD}
 =1-\frac{\operatorname{Cov}_D(P_i,P)}{s^2},\qquad
 g_i^E=\epsilon_0 b\frac{d\langle E_i\rangle_E}{d\langle D\rangle_E}
 =1-\frac{\operatorname{Cov}_E(P_i,P)}{s^2+\operatorname{Var}_E(P)} .
$$
For each finite displacement target the checker solves the monotone scalar equation for the matching field. Thus both ensemble comparisons use the same numerical charge density. A positive $g_{\rm stack}^E$ follows algebraically. The value of $g_{\rm stack}^Q$ depends on the conditional charge variance.

## Sampling and scope

Four new HMC chains, seed 525, used 144 warmup proposals, then 1,024 retained draws each with base step 0.25. For the charge results we paired each configuration with its axial reflection before forming each self-normalized weight ratio. We report the number of effectively weighted draws (Kish count) separately from the serial autocorrelation time of the PTO tangent estimator's linearized influence. The four-chain standard error describes repeat variation. Student intervals with three degrees of freedom are approximate and assume that the means of equilibrated chains are approximately Gaussian. Finite-sample ratios can be biased. Neither interval accounts for missing phases or Hamiltonian error.

The short run **does not resolve a negative PTO voltage slope at fixed charge**. At zero charge the pooled PTO estimate is $+0.0855$ in normalized units; its four-chain interval is $[-0.0330,0.1933]$. A positive response of the full capacitor under fixed charge is also unresolved in this run. The matching voltage-controlled stack response is strictly positive by the exact variance identity.

| Ensemble and observable | Pooled stack $g$ | 95% chain interval | Pooled PTO $g$ | 95% chain interval |
|---|---:|---|---:|---|
| Fixed $D$, tangent at 0 | −0.0646 | [−0.2099, 0.0654] | +0.0855 | [−0.0330, 0.1933] |
| Fixed $D$, tangent at +0.020 C/m² | −0.0471 | [−0.1284, 0.0334] | +0.0593 | [−0.1063, 0.2200] |
| Fixed $D$, secant from −0.020 to +0.020 C/m² | −0.0583 | [−0.1822, 0.0556] | +0.0770 | [−0.0529, 0.1982] |
| Fixed $E$, tangent at $\langle D\rangle=0$ | +0.0152 | [0.0132, 0.0173] | +0.00562 | [−0.00332, 0.01497] |
| Fixed $E$, secant between matched mean charges | +0.0152 | [0.0133, 0.0173] | +0.00563 | [−0.00329, 0.01498] |

The paired fixed-charge minus fixed-field PTO secant is +0.0714, with approximate interval [−0.0512, 0.1848]. The data leave the difference unresolved. The central voltage changes inferred for the PTO block are +68.55 mV at fixed charge and +5.01 mV between the matched mean charges at fixed field. The latter is a different experimental protocol. All intervals in the table are centred on the arithmetic mean of four separate chain ratios; the pooled estimator combines all draws before taking a ratio.

The charge weight has width $s=0.02461\ {\rm C/m^2}$ against an unweighted polarization RMS of 0.19829 C/m². At $D=0$, the four weight counts are 145, 116, 98 and 128 of 1,024; the pooled count is 488 of 4,096 (11.9%). At $|D|=0.020$ the pooled count is 656 (16.0%). The PTO tangent influence split-$\hat R$ is 0.9997 and 1.0008, respectively. Its within-chain integral correlation times span 1.35–2.08 saved proposals. At zero charge the quarter-batch PTO error estimate, 0.0652, is appreciably larger than the four-chain error, 0.0356. Ordinary source-sampler diagnostics on the modes and energy gave a maximum split-$\hat R$ of 1.015, with acceptances of 74.1–77.7%. The sign uncertainty persists even with these overlap and mixing checks. [Per-chain estimates and output](charge_ensemble_output.txt)

The fitted potential and the linear dipole convention specify the sampled ionic system. Another electronic layer assignment can preserve the field-conjugate dipole and all charge-ensemble weights while changing the inferred PTO voltage. The 1×1 cell excludes lateral domain patterns; opposite configurations contribute to its zero-field ensemble. The stated slopes are derivatives of finite-temperature *mean* fields. [Field-controlled study](finite-temperature.md) · [Spatial identifiability check](layer-voltage-audit.md)

## Reproduction

Use the same pinned weights and Python/NumPy/DeepMD environment as in the field-controlled study. This command runs the four short chains and performs both ensemble transformations. The metric file is an optional cache of a deterministic zero-field preprocessing step; omit its argument to recompute the metric in memory.

```sh
python3 verify_charge_ensemble.py /path/to/compress01.pb --metric /tmp/mass1.npz
```

[Verification script](verify_charge_ensemble.py) · [Recorded ensemble comparison](charge_ensemble_output.txt)
