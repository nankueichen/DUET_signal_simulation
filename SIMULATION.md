# How DUET generates two signals

[Repository home and Figure 1](README.md#one-excitation-two-echoes) · [Structural DUET](#structural-duet) · [Dynamic DUET](#dynamic-duet) · [Checks](#numerical-checks) · [References](#references)

This guide adapts Sections 1 and 2 of the Supporting Information for *Steady-State Dual-Contrast Echo-Planar Technique for Imaging Cerebrospinal Fluid Spaces and Signal Dynamics*, by Nan-kuei Chen and Qiuting Wen. Each section links the acquisition, calculations and predicted signals to the corresponding MATLAB lines.

## Structural DUET

### 1.1 Why two echoes differ

In Figure 1A–B, two eight-line EPI trains sample the signal on opposite sides of an unbalanced partition gradient. FISP (SSFP-FID) samples transverse magnetization that is in phase before the gradient. PSIF (SSFP-Echo) samples magnetization that the gradient brings back into phase. The shortest refocused pathway starts one excitation earlier, so it spans 32 + 23.5 = 55.5 ms. Additional pathways can spend time as longitudinal magnetization.

We used an extended phase graph (EPG) to follow those pathways across repetitions [1]. The question is whether relaxation and diffusion alone can explain why the second echo preserves more of the CSF signal than of the gray or white matter signal.

### 1.2 Tissue properties common to both simulations

[MATLAB inputs](duet_inputs.m#L5-L10) · [Conversion to seconds and calls to the model](run_duet.m#L15-L27)

| Nonexchanging pool | T₁ (ms) | T₂ (ms) | D (10⁻³ mm²/s) | Relative proton density |
|:--|--:|--:|--:|--:|
| Cerebrospinal fluid (CSF) | 4300 | 2000 | 3.0 | 1.000 |
| Gray matter (GM) | 1331 | 80 | 0.8 | 0.837 |
| White matter (WM) | 832 | 70 | 0.7 | 0.691 |
| Arterial-like blood | 1779 | 160 | 1.3 | — |
| Venous-like blood | 1694 | 50 | 1.3 | — |

The GM and WM T₁ values come from Wansapura et al. at 3 T [2]. We used a CSF T₂ of 2 s [3] and representative blood relaxation and diffusion parameters [4–6]. The blood rows describe stationary pools with different relaxation times. Relative proton densities estimated from water content [7] enter only the tissue-to-CSF comparison. The corresponding blood entries are undefined.

**Units.** The MATLAB input table stores T₁ and T₂ in milliseconds and D in mm²/s. The solver accepts times in seconds. For CSF, pass `4.3`, `2.0` and `0.003`, respectively.

### 1.3 From one RF pulse to the next

**Initialization and excitation** · [State definitions](duet_epg.m#L6-L13) · [Equilibrium and RF rotation](duet_epg.m#L37-L50)

Let Fₖ and Zₖ be the signed Fourier coefficients of transverse magnetization (Mₓ + iMᵧ) and longitudinal magnetization. Initialize Z₀ = M₀ = 1 and all other states to zero. Each instantaneous, constant-phase RF pulse rotates magnetization about x through α = 40°. Superscript + denotes the state immediately after the pulse. With c = cos α and s = sin α, the update is

```math
\begin{aligned}
F_k^+ &= \tfrac{1+c}{2}F_k + \tfrac{1-c}{2}F_{-k}^* - i s Z_k,\\
Z_k^+ &= -\tfrac{i s}{2}(F_k-F_{-k}^*) + c Z_k .
\end{aligned}
```

The asterisk means complex conjugation. In MATLAB, `conj(flipud(F))` pairs each signed order k with its conjugate partner at −k.

**Diffusion during the gradient** · [Structural timing and 32 offsets](duet_inputs.m#L12-L25) · [Pathway attenuation](duet_epg.m#L15-L35)

The 0.90 ms triangular lobe advances each transverse order by one. Its area corresponds to 851.52 cycles/m, or q = 2π × 0.85152 rad/mm. Its start time t, measured from the RF center, is 14.70 ms plus one of 32 offsets in acquisition order. The complete list is in [lines 13–15](duet_inputs.m#L13-L15).

For a symmetric gradient of duration τ, the three terms below integrate squared spatial frequency before, during and after the lobe. The constant m₂ is the mean squared fraction of accumulated gradient area during the lobe. A triangular lobe gives 23/60 and a rectangular lobe gives 1/3.

```math
A_k=\exp\left\{-Dq^2\left[t k^2+\tau(k^2+k+m_2)+(\mathrm{TR}-t-\tau)(k+1)^2\right]\right\}.
```

**Sampling both echoes** · [Echo extraction](duet_epg.m#L52-L59)

The postpulse order k = 0 produces FISP at 8.5 ms. Order −1 reaches zero through the lobe and produces PSIF at 23.5 ms. Its spatial frequency then remains zero, so the last term in the attenuation integral vanishes for this pathway.

```math
S_{\mathrm{FISP}}=|F_0^+|e^{-\mathrm{TE}_1/T_2},\qquad
S_{\mathrm{PSIF}}=|F_{-1}^+|A_{-1}e^{-\mathrm{TE}_2/T_2}.
```

**Propagation** · [Relaxation, order shift and recovery](duet_epg.m#L61-L68)

To reach the next excitation, shift transverse orders by one and leave longitudinal orders in place. Only the zero-order longitudinal state recovers toward equilibrium.

```math
\begin{aligned}
F_{k+1}^{\mathrm{next}} &= F_k^+ A_k e^{-\mathrm{TR}/T_2},\\
Z_k^{\mathrm{next}} &= Z_k^+ e^{-\mathrm{TR}/T_1-Dq^2k^2\mathrm{TR}}
 + \delta_{k0}(1-e^{-\mathrm{TR}/T_1}).
\end{aligned}
```

For structural DUET, retain orders −60 through +60 and discard terms outside that range. Repeat the 32 timings for 2,048 repetitions at TR = 32 ms. Average the magnitudes over the final 32 repetitions, covering one complete timing cycle.

### 1.4 Structural predictions

**Table S1** · [Full precision CSV](reference/structural_DUET_EPG.csv) · [Plotting code](duet_figures.m#L37-L55)

| Pool | FISP (% M₀) | PSIF (% M₀) | PSIF/FISP | PSIF/FISP with D = 0 |
|:--|--:|--:|--:|--:|
| CSF | 17.777 | 16.852 | 0.948 | 0.959 |
| GM | 8.302 | 4.238 | 0.510 | 0.512 |
| WM | 11.088 | 4.981 | 0.449 | 0.450 |
| Arterial-like | 9.727 | 6.802 | 0.699 | 0.703 |
| Venous-like | 5.268 | 1.914 | 0.363 | 0.365 |

**Two ways to compare signal.** Within a tissue, PSIF/FISP measures the fraction of first-echo signal retained on the second echo. Proton density cancels. With diffusion included, CSF retains 94.8%, GM 51.0% and WM 44.9%. Setting D to zero keeps the same gradient moment and increases modeled CSF retention to 95.9%.

Within an echo, the comparison in manuscript Figure 2B uses CSF as the reference. Multiply each signal per unit M₀ by its relative proton density, then divide by the scaled CSF signal in that same echo. [See the normalization in MATLAB](run_duet.m#L29-L36).

| Tissue | FISP (% of FISP CSF) | PSIF (% of PSIF CSF) |
|:--|--:|--:|
| GM | 39.09 | 21.05 |
| WM | 43.10 | 20.43 |

For example, on FISP the modeled GM signal is 100 × 0.837 × 8.302 / 17.777 ≈ 39.1% of CSF. The lower panel uses this normalization.

[![Structural DUET predictions. Panel A compares both echoes as percentages of each pool’s M₀. Panel B compares gray and white matter with CSF in the same echo.](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Structural_predictions.png)](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Structural_predictions.png)

[Open the structural predictions at full resolution](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Structural_predictions.png) · [Direct GitHub link](https://raw.githubusercontent.com/nankueichen/DUET_signal_simulation/911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Structural_predictions.png)

## Dynamic DUET

### 2.1 What changes at TR = 200 ms?

[Dynamic parameters](duet_inputs.m#L27-L38) · [Nominal b check](verify_duet.m#L8-L10) · [Figure 1C–E](README.md#one-excitation-two-echoes)

Figure 1C follows the echoes across two repetitions. **FISP (SSFP-FID)** is sampled 30 ms after the current RF pulse. **PSIF (SSFP-Echo)** is sampled at 170 ms, 30 ms before the next pulse. Its shortest refocused pathway starts at the preceding excitation and spans 200 + 170 = 370 ms.

Figure 1D shows a single repetition with a 40° pulse and two 32-line single-shot EPI trains. We replaced the trapezoid (9.9 ms plateau and two 0.1 ms ramps) with an equal-area, 10 ms rectangular lobe centered 100 ms after excitation. The model uses t = 0.095 s, τ = 0.010 s, m₂ = 1/3 and G = 0.00376968354 T/m. Panels C and D show this amplitude rounded to **3.77 mT/m**. The corresponding nominal **b = 20 s/mm²** applies to the shortest refocused PSIF pathway.

The two gradient lobes in Figure 1C have the same physical polarity and are separated by 200 ms. For the shortest refocused pathway, the intervening excitation reverses their relative phase contribution. With γ = 2π × 42.576 × 10⁶ rad/s/T, convert q to rad/mm and use the separation Δ = TR.

```math
q=\gamma G\tau/1000,\qquad b=q^2(\Delta-\tau/3)\approx20\ \mathrm{s/mm^2}.
```

This b value describes one pathway. Other pathways can include longitudinal storage and experience different diffusion weightings [8, 9]. The solver applies the order-dependent attenuation in Section 1.3 at every repetition. For this acquisition, it retains orders −40 through +40 for 1,000 repetitions and records the two magnitudes in the last repetition.

#### Interpreting the two echoes

The labels in Figure 1C identify the echo pathways. The symmetric 30 ms intervals give a static frequency offset equal time to accumulate phase in opposite directions. If the distribution of static offsets is independent of gradient-induced dephasing, the corresponding magnitude attenuation is common to the two echoes. This symmetry does not imply identical physiological responses.

Balanced SSFP can detect blood oxygenation level–dependent (BOLD) responses ([Wu et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17260379/), [Wu et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24320535/), [Miller, 2012](https://pubmed.ncbi.nlm.nih.gov/22036996/)). In nonbalanced SSFP at 7 T, [Goa et al., 2014](https://doi.org/10.3389/fnins.2014.00049) observed visual activation in both echoes. A BOLD contribution to gray matter FISP is therefore plausible, and PSIF may also carry BOLD contrast. These studies used different acquisitions and do not establish the size of a BOLD response in this 3 T protocol.

In CSF, long-lived transverse magnetization can carry phase across repetitions. Through-plane motion and time-varying B₀ can therefore modulate both echoes. Resting fluctuations alone cannot distinguish these contributions from BOLD. The MATLAB code here predicts steady-state magnitudes for **stationary spins** with relaxation and molecular diffusion. It does not simulate activation, bulk flow or time-varying off-resonance.

### 2.2 Dynamic predictions

**Table S2** · [Full precision CSV](reference/dynamic_DUET_EPG.csv) · [Signal retention in MATLAB](run_duet.m#L38-L39)

| Pool | FISP (% M₀) | PSIF (% M₀) | PSIF/FISP | Retained (%) |
|:--|--:|--:|--:|--:|
| CSF | 17.927 | 10.607 | 0.59170 | 59.17 |
| GM | 18.105 | 0.15633 | 0.00863 | 0.863 |
| WM | 22.503 | 0.08824 | 0.00392 | 0.392 |
| Arterial-like | 18.358 | 1.41276 | 0.07696 | 7.696 |
| Venous-like | 12.306 | 0.00865 | 0.00070 | 0.070 |

Ratios use unrounded magnitudes. For CSF, 10.61% is the PSIF signal relative to its own M₀, whereas 59.2% describes how much of its FISP signal remains. The small GM and WM values are easier to compare on the logarithmic scale in Figure S1A, where each major tick represents a factor of ten.

### 2.3 How sensitive is PSIF to blood T₂?

[106-point T₂ sweep](run_duet.m#L41-L50) · [Figure S1 plotting code](duet_figures.m#L10-L35) · [CSV](reference/dynamic_T2_sweep.csv)

In Figure S1B, T₂ varies from 40 to 250 ms in 2 ms steps while T₁ stays at 1,750 ms and D at 0.0013 mm²/s. At T₂ values of 50, 100, 160 and 250 ms, the predicted PSIF magnitudes are 0.00853%, 0.347%, 1.42% and 3.42% of M₀. The fixed T₁ explains the slight difference from the two blood rows in Table S2.

[![Figure S1. Dynamic FISP and PSIF magnitudes on a logarithmic scale and simulated PSIF as a function of blood T₂.](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Figure_S1_dynamic.png)](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Figure_S1_dynamic.png)

[Open Figure S1 at full resolution](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Figure_S1_dynamic.png) · [Direct GitHub link](https://raw.githubusercontent.com/nankueichen/DUET_signal_simulation/911eb03da61e3ec8378cfd1bddfeef647540ad6d/figures/Figure_S1_dynamic.png)

### Try a different T2

Run this example in MATLAB to isolate one parameter without editing the defaults. Each row gives T₂ in ms, the two echo magnitudes as percentages of M₀ and the percentage retained. The 2,000 ms row should reproduce CSF in Table S2.

```matlab
[pools, ~, d] = duet_inputs;
csf = pools(pools.pool == "CSF", :);
for T2ms = [1500 2000 2500]
    y = duet_epg(d, csf.T1_ms/1000, T2ms/1000, csf.D_mm2_s);
    disp([T2ms, 100*y, 100*y(2)/y(1)])
end
```

## Numerical checks

Run `run_duet` with the default inputs and output folder, followed by `verify_duet`.

| Check | Passing criterion |
|:--|:--|
| [Reference tables](verify_duet.m#L12-L35) | Tissue names and missing values match the Python reference calculations. Every numeric difference is below 10⁻⁹ in its reported units. |
| [Convergence](verify_duet.m#L37-L60) | Increasing structural orders to ±90 and repetitions to 4,096 changes magnitudes by less than 10⁻⁸ M₀. Increasing dynamic orders to ±80 and repetitions to 2,000 changes them by less than 10⁻¹⁰ M₀. |
| [Independent Bloch solution](verify_duet.m#L63-L85) | With diffusion disabled, structural magnitudes agree within 10⁻⁸ M₀ with a steady-state calculation averaged over 2,048 equally spaced phases. |

The checks test numerical implementation. The calculation assumes instantaneous RF rotations, uniform fields and five independent stationary pools. It includes molecular diffusion along the specified gradient and omits other gradient moments, bulk flow, intravoxel field variation, transmit-field variation, partial volume and noise. It uses T₂ relaxation without separate T₂* dephasing. It does not model pulsatile CSF motion, flowing blood or cardiac and respiratory time courses. The results describe an idealized steady state.

## References

1. Weigel M. [Extended phase graphs: dephasing, RF pulses, and echoes - pure and simple](https://pubmed.ncbi.nlm.nih.gov/24737382/). J Magn Reson Imaging. 2015.
2. Wansapura JP et al. [NMR relaxation times in the human brain at 3.0 tesla](https://pubmed.ncbi.nlm.nih.gov/10232510/). J Magn Reson Imaging. 1999.
3. Daoust A et al. [Transverse relaxation of cerebrospinal fluid depends on glucose concentration](https://pubmed.ncbi.nlm.nih.gov/28782676/). Magn Reson Imaging. 2017.
4. Shimada K et al. [In vivo measurement of longitudinal relaxation time of human blood by inversion-recovery fast gradient-echo MR imaging at 3T](https://pubmed.ncbi.nlm.nih.gov/23269013/). Magn Reson Med Sci. 2012.
5. Liu P, Uh J, Lu H. [Determination of spin compartment in arterial spin labeling MRI](https://pubmed.ncbi.nlm.nih.gov/20740655/). Magn Reson Med. 2011.
6. Funck C, Laun FB, Wetscherek A. [Characterization of the diffusion coefficient of blood](https://pubmed.ncbi.nlm.nih.gov/28940621/). Magn Reson Med. 2018.
7. Oros-Peusquens AM et al. [A single-scan, rapid whole-brain protocol for quantitative water content mapping with neurobiological implications](https://pubmed.ncbi.nlm.nih.gov/31920951/). Front Neurol. 2019.
8. Buxton RB. [The diffusion sensitivity of fast steady-state free precession imaging](https://pubmed.ncbi.nlm.nih.gov/8429788/). Magn Reson Med. 1993.
9. Tendler BC et al. [Modeling an equivalent b-value in diffusion-weighted steady-state free precession](https://pubmed.ncbi.nlm.nih.gov/31922283/). Magn Reson Med. 2020.
