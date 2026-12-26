# DUET signal simulation

**How much cerebrospinal fluid signal survives into the second echo?** This MATLAB package follows magnetization across repeated excitations to predict both echoes of structural and dynamic DUET MRI. It reproduces the simulations in Sections 1 and 2 of the Supporting Information.

> **Steady-State Dual-Contrast Echo-Planar Technique for Imaging Cerebrospinal Fluid Spaces and Signal Dynamics**  
> Nan-kuei Chen and Qiuting Wen · Manuscript in preparation

[Run the simulations](#run-the-simulations) · [Sequence diagram](#one-excitation-two-echoes) · [Structural model](SIMULATION.md#structural-duet) · [Dynamic model](SIMULATION.md#dynamic-duet) · [Numerical checks](SIMULATION.md#numerical-checks)

## Run the simulations

Download the repository with **Code → Download ZIP**, extract it, and open the folder containing [run_duet.m](run_duet.m) in MATLAB. Run these two commands in order.

```matlab
[structural, dynamic, sweep] = run_duet;
checks = verify_duet;
```

Tested in MATLAB R2025b using base MATLAB. All inputs are included. No MRI data, Pulseq installation or scanner files are required.

- `run_duet` returns three tables and writes CSV tables and PDF and PNG plots to `results/`. Running it again replaces those outputs.
- `verify_duet` checks the default results against [reference simulations](reference/), tests convergence and compares the diffusion-free structural calculation with an independent Bloch solution. A successful run prints `All checks passed.`

## What the model predicts

The table gives **100 × PSIF/FISP** for each tissue. For example, the structural CSF signal goes from 17.78% to 16.85% of its own equilibrium magnetization (M₀), so the second echo retains 94.8% of the first.

| Predicted signal retained | Structural DUET | Dynamic DUET, b = 20 s/mm² |
|:--|--:|--:|
| Cerebrospinal fluid (CSF) | 94.8% | 59.2% |
| Gray matter | 51.0% | 0.86% |
| White matter | 44.9% | 0.39% |

The longer interval before refocusing in dynamic DUET substantially attenuates signals from tissues with short T₂. The two protocols also differ in diffusion weighting. These are stationary-pool simulations. They do not predict the amplitude or timing of physiological fluctuations.

[See all five pools, including blood, and the equations behind each result →](SIMULATION.md)

## One excitation, two echoes

Each repetition acquires a **FISP (SSFP-FID)** echo before an unbalanced gradient and a **PSIF (SSFP-Echo)** signal after it. PSIF includes magnetization excited in preceding repetitions. This is why the refocused pathway can be much older than the time since the latest RF pulse.

| Sequence feature | Structural DUET | Dynamic DUET |
|:--|:--|:--|
| Acquisition | 3D segmented EPI | Single-slice, single-shot EPI |
| Flip angle and TR | 40°, 32 ms | 40°, 200 ms |
| FISP and PSIF after the current RF pulse | 8.5 and 23.5 ms | 30 and 170 ms |
| Shortest refocused pathway | 55.5 ms | 370 ms |
| Modeled gradient | Triangular partition lobe | Through-plane lobe, nominal b = 20 s/mm² |

**Figure 1C** identifies the echoes by their steady-state pathways. **FISP (SSFP-FID)** is sampled 30 ms after the current RF pulse. **PSIF (SSFP-Echo)** is sampled 30 ms before the next pulse, or 170 ms after the current pulse. Its shortest refocused pathway begins at the preceding excitation and spans 370 ms.

Both echoes may carry blood oxygenation level–dependent (BOLD) contrast. Motion and changes in the magnetic field can also modulate both signals, especially in CSF. [What the echo labels mean](SIMULATION.md#interpreting-the-two-echoes) explains why the timing diagram cannot assign a unique mechanism to either echo.

**Figure 1D** shows one 200 ms repetition. The [dynamic simulation](duet_inputs.m#L27-L38) uses a **3.77 mT/m** through-plane gradient centered 100 ms after each RF pulse. The two same-polarity lobes in panel C give a nominal **b = 20 s/mm²** for the shortest refocused PSIF pathway. [Other pathways experience different diffusion weightings.](SIMULATION.md#dynamic-duet)

[![Figure 1. Structural and dynamic DUET. Panel C shows FISP (SSFP-FID), PSIF (SSFP-Echo) and the two through-plane gradient lobes across consecutive repetitions.](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@becd5107d7d8c5a8aeb42c2140a5816d87d00712/figures/Figure_1.png)](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@becd5107d7d8c5a8aeb42c2140a5816d87d00712/figures/Figure_1.png)

[Open Figure 1 at full resolution](https://cdn.jsdelivr.net/gh/nankueichen/DUET_signal_simulation@becd5107d7d8c5a8aeb42c2140a5816d87d00712/figures/Figure_1.png) · [View this revision on GitHub](https://github.com/nankueichen/DUET_signal_simulation/blob/becd5107d7d8c5a8aeb42c2140a5816d87d00712/figures/Figure_1.png)

## Explore the code

| Question | Start here |
|:--|:--|
| Where are relaxation times, diffusivities and sequence timings set? | [duet_inputs.m](duet_inputs.m#L5-L38) |
| How does each pathway evolve and contribute to the echoes? | [duet_epg.m](duet_epg.m#L15-L68) |
| How are the tables normalized and the blood T₂ sweep computed? | [run_duet.m](run_duet.m#L15-L50) |
| How do I reproduce the two simulation plots? | [duet_figures.m](duet_figures.m#L9-L55) |
| How do I check numerical accuracy? | [verify_duet.m](verify_duet.m#L8-L60) |

For a short experiment, [vary tissue T₂ while holding the sequence fixed](SIMULATION.md#try-a-different-t2). The [simulation guide](SIMULATION.md) includes the default values, code links, assumptions and references. The repository contains only simulation materials and a sequence schematic.
