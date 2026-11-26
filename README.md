# BIOE 472 – How Do Differences in the Electrophysiological Properties and Persistent Inward Currents of Soleus and Tibialis Anterior Motoneurons Affect Their Firing Rates?


**Models of the Nervous System | University of Illinois Chicago**  
Gianluigi D'Antonio

## Project overview

This MATLAB project investigates how differences in the intrinsic electrophysiological properties of soleus (SOL-like) and tibialis anterior (TA-like) motoneurons influence their response to persistent inward current mechanisms.

Two single-compartment, conductance-based motoneuron models are independently calibrated to experimental electrophysiological targets from Hadzipasic et al. (2014), with the persistent sodium current (NaP) and calcium-activated nonspecific cation current (CAN) disabled. The ionic equations are adapted from Molkov et al. (2025).

After calibration, NaP and CAN are introduced individually and together without refitting the models. The simulations compare firing frequencies, spike-frequency adaptation, poststimulus firing, and recruitment–derecruitment hysteresis. A joint conductance sweep then investigates how these responses change as both conductances increase.

Throughout this project, **PIC-free** refers specifically to NaP and CAN being disabled. The L-type calcium current (CaL) remains active, together with the other baseline currents.

## Requirements

- MATLAB
- Signal Processing Toolbox (`findpeaks`)

The simulations use `ode15s` for numerical integration and `fminsearch` for parameter optimization.

## Project structure

```text
BIOE472_SOL_TA_PIC/
├── main.m                       # Run all simulations and export results
├── dyn.m                        # Six-state motoneuron equations
├── run_protocol.m               # Current steps, ramps, and settling
├── passive_response.m           # Passive membrane response
├── measure_response.m           # Firing rates and spike measurements
├── compare_PIC.m                # Individual and combined NaP/CAN addition
├── plot_ramp_FI.m               # Ascending and descending f-I curves
├── fitting_SOL/
│   └── main_fitting.m           # Independent SOL-like fitting
├── fitting_TA/
│   └── main_fitting.m           # Independent TA-like fitting
├── calibration/
│   ├── SOL_like.mat             # Saved SOL-like fit and diagnostics
│   └── TA_like.mat              # Saved TA-like fit and diagnostics
└── results/                     # Output figures and CSV summaries
```

## How to run

Open the project folder as the Current Folder in MATLAB and run:

```matlab
main
```

The script loads the two saved calibrations and executes the complete analysis:

1. PIC-free baseline simulations.
2. Individual and combined addition of NaP and CAN.
3. Ascending and descending current ramps.
4. Joint NaP/CAN conductance sweep.

Results are exported automatically to `results/`.

### Repeating the fitting

The calibrated parameters are included in `calibration/`, so refitting is not required to reproduce the reported simulations. To repeat the calibration, run each independent script from the project root:

```matlab
run('fitting_SOL/main_fitting.m')
run('fitting_TA/main_fitting.m')
main
```

Each fitting script contains its own optimization routine, parameter initialization, and rheobase search. Rerunning either script overwrites its corresponding saved calibration. The optimization is computationally more expensive than running the simulations and may converge to a different valid parameter set.

## 1. Motoneuron model and calibration

Both models share a six-state Hodgkin–Huxley-type formulation. The state variables are membrane voltage, intracellular calcium concentration, CaL activation and inactivation, fast sodium inactivation, and delayed-rectifier potassium activation.

The seven ionic currents are NaF, NaP, Kdr, CaL, KCa, CAN, and leak. The calcium state is driven by CaL influx and an effective decay term with a time constant of 250 ms. KCa and CAN have opposing calcium-dependent effects on membrane voltage.

The model is integrated with `ode15s` using a relative tolerance of 1e-8, an absolute tolerance of 1e-10, and a maximum internal step of 0.1 ms.

### Electrophysiological targets

The models represent cluster 1 and cluster 3 from Hadzipasic et al. (2014), which are associated with the slow- and fast-firing motoneuron populations, respectively. These are representative SOL-like and TA-like phenotypes, not models of every motoneuron innervating either muscle.

| Property | SOL-like | TA-like |
|---|---:|---:|
| Resting membrane potential (mV) | -70.3 | -74.2 |
| Input resistance (MΩ) | 95.4 | 48.0 |
| Membrane time constant (ms) | 8.9 | 4.9 |
| First instantaneous frequency, FIF (Hz) | 45.9 | 340.6 |
| Final instantaneous frequency, SSF (Hz) | 31.9 | 74.6 |
| FIF/SSF | 1.44 | 4.57 |

### Fitting procedure

Both NaP and CAN are disabled during fitting. Three parameters are optimized: the fast sodium inactivation rate multiplier (`hRate`), the delayed-rectifier potassium activation rate multiplier (`nRate`), and the maximal calcium-activated potassium conductance (`gKCa`).

For each candidate, the leak reversal potential is calculated to obtain the target resting voltage at zero applied current. The leak conductance is adjusted using the membrane time constant, and the effective electrical area is calculated from the target input resistance. Passive properties are estimated using a small 300 ms hyperpolarizing step of -0.05 µA/cm².

The numerical rheobase is determined by bracketing and bisection of the current required to elicit at least one spike during a 500 ms pulse. The firing response is then evaluated at three times that candidate's rheobase.

Optimization is performed in log-parameter space using eight independent starting points per phenotype. The objective is the sum of squared logarithmic errors in FIF and SSF. Candidates must produce at least three spikes during stimulation and remain silent before the pulse. The valid solution with the lowest objective is saved.

### Selected fits

| Parameter | SOL-like | TA-like |
|---|---:|---:|
| hRate | 0.8747 | 14.7238 |
| nRate | 0.3159 | 24.5335 |
| gKCa (mS/cm²) | 0.2702 | 2.0398 |
| Leak conductance (mS/cm²) | 0.1013 | 0.1775 |
| PIC-free rheobase (µA/cm²) | 0.8574 | 3.0488 |
| Pulse current density (µA/cm²) | 2.5723 | 9.1465 |

Both selected fits reproduce the experimental FIF and SSF targets to the precision shown above. The passive properties are calibration constraints, not independent validation measurements. Different parameter sets can reproduce the same firing targets, so the selected values should not be interpreted as unique estimates of physiological channel properties.

## 2. Individual and combined PIC addition

After fitting, the following four conditions are tested independently for each phenotype.

| Condition | gNaP (mS/cm²) | gCAN (mS/cm²) |
|---|---:|---:|
| Both OFF | 0 | 0 |
| NaP ON | 0.01 | 0 |
| CAN ON | 0 | 1.05 |
| Both ON | 0.01 | 1.05 |

All other parameters remain unchanged, including the leak reversal potential. The nominal NaP and CAN conductances are model choices, not phenotype-specific experimental measurements.

Each PIC-enabled configuration first settles for 2000 ms at zero injected current. The recorded pulse protocol then consists of:

| Phase | Duration | Applied current density |
|---|---:|---:|
| Prestimulus | 1500 ms | 0 |
| Stimulation | 500 ms | 3 × PIC-free rheobase |
| Recovery | 1800 ms | 0 |

The pulse current is held constant across conditions within each phenotype. Adding NaP or CAN may change resting voltage and rheobase, so the stimulus is not necessarily three times the rheobase of the modified model.

### Firing measurements

- **FIF:** instantaneous firing rate from the first complete interspike interval during the pulse.
- **SSF:** instantaneous firing rate from the last complete interspike interval during the pulse.
- **FIF/SSF:** adaptation ratio. Values above 1 indicate a lower final than initial rate, while values below 1 indicate acceleration.
- **Spike counts:** peaks before, during, and after the pulse, including late poststimulus counts.
- **Last poststimulus spike:** time of the last detected peak relative to pulse offset.

Spikes are identified as voltage peaks above 0 mV and are assigned to protocol phases by peak time. The afterdischarge screening flag requires zero recorded prestimulus spikes, at least three poststimulus spikes, and at least one peak 500 ms or more after stimulus offset. Spikes during the optional settling period are reported separately.

### Results of nominal conductance addition

| Model | Condition | FIF (Hz) | SSF (Hz) | Pulse spikes | Post spikes |
|---|---|---:|---:|---:|---:|
| SOL | Both OFF | 45.90 | 31.90 | 18 | 0 |
| SOL | NaP ON | 46.63 | 32.66 | 19 | 0 |
| SOL | CAN ON | 51.61 | 71.16 | 32 | 82 |
| SOL | Both ON | 52.35 | 72.67 | 33 | 87 |
| TA | Both OFF | 340.60 | 74.60 | 61 | 0 |
| TA | NaP ON | 349.81 | 83.07 | 66 | 0 |
| TA | CAN ON | 344.19 | 106.41 | 79 | 0 |
| TA | Both ON | 353.35 | 116.51 | 84 | 0 |

NaP alone increases firing in both models. Adding CAN produces a larger effect on the late firing rate. In the SOL-like model, CAN reverses adaptation into firing-rate acceleration and produces prolonged poststimulus firing. In the TA-like model, adaptation is reduced, but firing stops after the pulse under the nominal conductances.

## 3. Current ramp and firing-rate hysteresis

The ramp compares the PIC-free and nominal Both ON configurations of each phenotype. Both configurations receive the same waveform within that phenotype:

1. Zero current for 3.5 s.
2. Linear transition to -2 × PIC-free rheobase over 1 s.
3. Hold at the minimum current for 1.2 s.
4. Ascending ramp to +3 × PIC-free rheobase over 10 s.
5. Descending ramp to -2 × PIC-free rheobase over 10 s.
6. Final hold at the minimum current for 0.5 s.

Instantaneous firing rates are plotted against the mean injected current between consecutive spike peaks. Intervals are evaluated separately on the ascending and descending branches.

Recruitment current is estimated from the first ascending spike, and derecruitment current from the last descending spike. Their difference, ΔI = I_recruitment − I_derecruitment, is positive when firing persists to a lower current during descent. If firing occurs during either low-current hold, ΔI is undefined because the protocol has not bracketed recruitment and derecruitment.

| Model | Condition | Recruitment (µA/cm²) | Derecruitment (µA/cm²) | ΔI (µA/cm²) |
|---|---|---:|---:|---:|
| SOL | Both OFF | 1.129 | 1.344 | -0.215 |
| SOL | Both ON | 0.658 | -0.604 | 1.262 |
| TA | Both OFF | 5.481 | 6.262 | -0.782 |
| TA | Both ON | 4.190 | 4.987 | -0.797 |

With both currents enabled, the SOL-like model exhibits positive recruitment–derecruitment hysteresis and continues firing during the descending ramp at zero applied current, with an estimated rate of 48.85 Hz. The nominal TA-like model does not exhibit positive recruitment–derecruitment hysteresis under this protocol.

## 4. Joint PIC conductance sweep

The final section of `main.m` increases NaP and CAN by the same factor while keeping each phenotype's fitted baseline parameters and pulse current fixed.

```matlab
scales = [0 0.25 0.5 0.75 1 1.5 2 4 6 8 10];
```

For every scale, the conductances are set to:

- gNaP = scale × 0.01 mS/cm²
- gCAN = scale × 1.05 mS/cm²

Scale 0 is the PIC-free baseline and scale 1 is the nominal Both ON condition. Each configuration with scale greater than zero receives the same zero-current settling period used for the pulse comparisons.

### Results

| Behavior | SOL-like | TA-like |
|---|---:|---:|
| First gain with poststimulus spikes | 0.75× (7 spikes) | 6× (598 spikes) |
| First gain meeting the afterdischarge criterion | 1× | 6× |
| First gain with prestimulus spikes | 4× | 10× |

The SOL-like model shows prolonged afterdischarge at gains of 1×, 1.5×, and 2×. The TA-like model meets the same criterion at 6× and 8×. These are sampled gains, not exact transition thresholds. The complete spike counts for all 22 simulations are available in `PIC_gain_sweep.csv`.

At high gains, spontaneous firing and very high firing rates can occur. In these cases, poststimulus spikes alone cannot establish stimulus-evoked persistent activity. The sweep is an exploratory sensitivity analysis, rather than a physiologically calibrated conductance range.

## Output files

Running `main.m` generates the following files in `results/`:

| File | Description |
|---|---|
| `PICfree_baseline_summary.csv` | Calibrated parameters, passive properties, rheobase, and firing metrics |
| `SOL_like_PICfree.png` | SOL-like baseline voltage, instantaneous rate, and applied current |
| `TA_like_PICfree.png` | TA-like baseline voltage, instantaneous rate, and applied current |
| `PIC_addition_summary.csv` | Numerical results of all eight nominal PIC conditions |
| `PIC_addition_voltage.png` | Voltage traces for the four conditions of each phenotype |
| `PIC_addition_frequency.png` | Instantaneous firing rates during stimulation |
| `PIC_addition_postspikes.png` | Poststimulus spike raster over the full 1.8 s recovery |
| `PIC_ramp_FI_10000ms.csv` | Recruitment, derecruitment, ΔI, and firing metrics |
| `PIC_ramp_FI_10000ms.png` | Ascending and descending firing-rate curves |
| `PIC_gain_sweep.csv` | Spike counts and afterdischarge flags across joint gains |
| `PIC_gain_sweep.png` | Prestimulus, pulse, and poststimulus spike counts across gains |

The voltage comparison displays -100 to 1000 ms relative to pulse onset, whereas its poststimulus counts refer to the entire 1800 ms recovery period. The raster illustrates the complete recovery window relative to pulse offset.

The numerical values presented in this README refer to the supplied saved calibrations and MATLAB output CSV files. Rerunning the fitting can change the selected parameters and subsequent simulations.

## Interpretation and limitations

The results show that equal added NaP and CAN conductances can produce different firing dynamics in the two calibrated phenotypes. A possible explanation is the different balance between the depolarizing CAN current and the opposing KCa current, together with the differences in baseline kinetics and passive properties.

- The model is spatially lumped and does not capture the dendritic distribution of PICs.
- Calcium dynamics are represented by a single effective state rather than explicit intracellular stores.
- Experimental calibration targets were not obtained in verified NaP/CAN-null motoneurons. The PIC-free baselines are computational counterfactuals.
- The three optimized parameters are not uniquely identifiable from FIF and SSF. Conductance values and kinetic multipliers should not be interpreted as measured biological differences.
- The comparison does not isolate the effect of each fitted parameter. The two phenotypes also receive different absolute current densities because the pulse is normalized to their respective rheobases.
- Finite-duration afterdischarge and ramp hysteresis are consistent with bistable behavior but do not formally prove the coexistence of two stable states at constant input.

## References

1. Hadzipasic, M., et al. (2014). *Selective degeneration of a physiological subtype of spinal motor neuron in mice with SOD1-linked ALS*. Proceedings of the National Academy of Sciences, 111(47), 16883–16888. [doi:10.1073/pnas.1419497111](https://doi.org/10.1073/pnas.1419497111)
2. Molkov, Y. I., et al. (2025). *Ionic mechanisms underlying bistability in spinal motoneurons: insights from a computational model*. Frontiers in Cellular Neuroscience, 19, 1710893. [doi:10.3389/fncel.2025.1710893](https://doi.org/10.3389/fncel.2025.1710893)
3. Graham, J., Booth, V., & Jung, R. (2005). *Modeling motoneurons after spinal cord injury: persistent inward currents and plateau potentials*. Neurocomputing, 65–66, 719–726. [doi:10.1016/j.neucom.2004.10.067](https://doi.org/10.1016/j.neucom.2004.10.067)
4. Heckman, C. J., Johnson, M., Mottram, C., & Schuster, J. (2008). *Persistent inward currents in spinal motoneurons and their influence on human motoneuron firing patterns*. The Neuroscientist, 14(3), 264–275. [doi:10.1177/1073858408314986](https://doi.org/10.1177/1073858408314986)

Graham et al. provide the conceptual motivation for adding persistent inward currents to a baseline model and examining hysteresis. The present implementation follows Molkov et al. for the ionic equations and adds NaP and CAN, rather than Graham et al.'s persistent sodium and calcium currents.
