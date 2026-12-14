# A Lightweight Method for Parameter Estimation of the Cole-Impedance Model

GNU Octave and embedded C code, measured data, microcontroller logs and results for the
paper "A Lightweight Method for Parameter Estimation of the Cole-Impedance Model" by
M. Simić, L. Milić and G. M. Stojanović (Faculty of Technical Sciences, University of
Novi Sad).

The method estimates the four parameters of the Cole impedance model (R∞, R0, C, α) from
measured resistance, reactance and frequency without initial values, without iterative
optimization and without specialized software:

1. the characteristic frequency is estimated in two steps: the index of the reactance
   maximum, i_m = argmax Xi, is found, and f̂c is refined by a least-squares parabola
   Xi ≈ a + b·ui + c·ui², ui = ln(fi / f_im), through all points within ±0.3 decade of
   f_im (at least i_m − 1, i_m, i_m + 1), f̂c = f_im·exp(−b / (2c)); the discrete value
   f_im is kept if the maximum is at the first or last point, if c ≥ 0, or if the vertex
   lies outside the fitted points;
2. α is swept over αk = kΔα, k = 1, ..., M, with M = 1/Δα (the grid ends at αM = 1);
3. for each αk, R∞ and R0 are obtained in closed form for every frequency point and
   averaged over all N points (Eqs. (6) and (7) of the paper);
4. the candidate with the smallest MARD_R + MARD_X (Eq. (8)) gives α̂, R̂∞ and R̂0;
5. C follows from Ĉ = 1 / [(R̂0 − R̂∞)(2π f̂c)^α̂] (Eq. (9)).

The estimation of f̂c is O(N), the sweep is O(NM), and the workload is known in advance.
The same algorithm runs in GNU Octave (`functions/cole_estimate_lightweight.m`, option
`fc_window_dec = 0.3`) and on an nRF52840 microcontroller
(`arduino/Cole_estimator/Cole_estimator.ino`, `FC_WINDOW_DEC 0.3f`).

## Requirements

- GNU Octave (tested with 9.4.0 on Debian 13) with the Qt graphics toolkit (standard
  Octave installation); no additional Octave packages
- Optional, for the DearEIS verification: Python 3 with pyimpspec (see below)
- Optional, for the embedded results: Seeed XIAO BLE Sense (nRF52840), Arduino IDE
  (tested with 1.8.19), Seeed nRF52 mbed-enabled boards core 2.9.2, U8g2 library,
  SSD1306 128×64 OLED display (I2C)

## Quick start

In GNU Octave, in the repository folder:

```
RUN_ALL
```

`RUN_ALL` runs all scripts in the order listed below and writes every table, figure and
analysis to `results/`. The console output is saved in `results/RUN_ALL_log.txt`. An
existing `results/` folder is first moved to `results_archive/`. Steps whose inputs are
missing are reported as skipped. Every script can also be run on its own.

All GNU Octave results except the execution times are deterministic and are reproduced exactly.
The pyimpspec fits from individual initial values (`cnls_verification_DearEIS_all_starts.csv`)
can differ with the Python version and platform, without changing the results reported in Sec. III-A.
The execution times depend on the computer and its state; see the next section.

The `results/` folder in this repository contains the output of the run used for the
paper (`RUN_ALL` of 09-Dec-2026 11:38:57, GNU Octave 9.4.0). The files
`synthetic_accuracy_TableI.csv` and `Fig2a-d_*.pdf` were regenerated on 14-Dec-2026 with
`synthetic_accuracy_TableI_Fig2.m`; their values are identical to those of the RUN_ALL run
(`RUN_ALL_log.txt`).

## Conditions used for the paper (PC execution times)

The run used for the paper was started from a terminal on Debian 13 (Intel Core
i5-13420H, 4 performance and 4 efficiency cores, 12 threads), on mains power, with no
other user applications running:

```
sudo cpupower frequency-set -g performance      # CPU frequency governor
cd /path/to/this/repository
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
systemd-inhibit --what=idle:sleep --why="Octave benchmark" \
  taskset -c 2 octave --no-gui --eval "RUN_ALL"
sudo cpupower frequency-set -g powersave        # restore the default governor
```

- `taskset -c 2` pins Octave to one performance core (on the i5-13420H, logical CPUs
  0-7 are performance cores and 8-11 efficiency cores; check
  `/sys/devices/cpu_core/cpus` and `/sys/devices/cpu_atom/cpus` on other hybrid CPUs).
- Use `octave --no-gui`, not `octave-cli`: `octave-cli` has no Qt graphics toolkit and
  cannot print the figures of `synthetic_accuracy_TableI_Fig2.m` (Fig. 2).
- `pc_timing.m` writes the conditions of the run (OS, kernel, CPU affinity, governor,
  turbo, mains power, load average, thread settings) to `results/pc_environment.txt`.
  The line "Logical cores" reports the number of cores available to the Octave process,
  i.e. 1 when it is pinned with `taskset`.

## Scripts

| Script | Content | Paper | Output in `results/` |
|---|---|---|---|
| `export_mcu_headers.m` | synthetic datasets and the 100 CNLS initial values as C headers for the microcontroller | Sec. III-C | `arduino/Cole_estimator/data_Z*.h`, `cnls_starts_Z*.h` |
| `synthetic_accuracy_TableI_Fig2.m` | Z1-Z3 with known parameters: absolute relative deviations and MARD of the proposed method (Δα = 0.01, 0.001) and of the CNLS reference | Table I, Fig. 2 | `synthetic_accuracy_TableI.csv`, `Fig2a_histogram_Z1.pdf`, `Fig2b-d_Nyquist_Z*.pdf` |
| `cnls_verification_DearEIS.m` | CNLS reference verified with pyimpspec (fitting engine of DearEIS) from the same 100 initial values (skipped without Python/pyimpspec) | Sec. III-A | `cnls_verification_DearEIS.csv`, `..._all_starts.csv`, `..._versions.txt` |
| `apple_estimates_TableII.m` | edible and rotten apple regions: parameters and MARD of the proposed method (Δα = 0.001) and of CNLS | Table II | `apple_estimates_TableII.csv`, `apple_edible.mat`, `apple_rotten.mat` |
| `apple_nyquist_Fig3.m` | measured and fitted Nyquist plots of the apple regions (needs `data/edible_apple.png`, `data/rotten_apple.png`) | Fig. 3 | `Fig3_apple_nyquist.png` |
| `mcu_time_memory_TableIII.m` | microcontroller: execution time of the proposed method, CNLS with 100 starts and worst-case time for 99 % success, memory of both firmware builds (needs `data/MCU_log.txt`, `data/MCU_memory.txt`) | Table III, Sec. III-C | `mcu_proposed_time.csv`, `mcu_cnls_time.csv`, `mcu_memory.csv` |
| `pc_timing.m` | execution time in GNU Octave: 1 warm-up and 20 timed runs per configuration, median, IQR, minimum, maximum, linear fits, benchmark conditions | Sec. III-A | `pc_timing.csv`, `pc_timing_raw.csv`, `pc_environment.txt` |
| `fc_peak_resolution_and_range.m` | accuracy of the refined f̂c and of the parameters versus N (perturbed data), resolution of the reactance peak (noiseless data, with the largest grid error of the discrete maximum for comparison), peak near or outside the measured range | Sec. III-A | `fc_peak_resolution_and_range.csv` |
| `noise_robustness.m` | relative noise of 0.1-2 %, 100 realizations per dataset, noise level and Δα: mean and standard deviation of the relative deviations | Sec. III-A | `noise_robustness.csv` |
| `criterion_comparison.m` | MARD criterion versus the unweighted and the modulus-weighted criteria on an extended range where X approaches zero, relative and additive noise, 200 realizations | Sec. III-A | `criterion_comparison.csv` |
| `alpha_step_tradeoff.m` | accuracy versus Δα (0.01, 0.001, 0.0001) and the contributions of α, f̂c and R1 to the error of C | Sec. III-A, III-C | `alpha_step_tradeoff.csv` |

Shared functions are in `functions/`. Common settings (noise of the synthetic data,
CNLS protocol) are in `functions/cole_settings.m`.

Some numbers in the text of the paper are derived directly from these outputs, e.g. the
speed-up factors (from `mcu_cnls_time.csv`), the differences between the two methods for
the apple regions (from `apple_estimates_TableII.csv`) and the largest interquartile
range relative to the median (from `pc_timing.csv`).

## Synthetic datasets

Defined in `functions/cole_dataset.m` and generated by `functions/cole_synthetic.m`
with truncated Gaussian relative noise (standard deviation 0.5 %, truncation at ±2 %,
`rng(0, 'twister')`):

| Dataset | R∞ (Ω) | R0 (Ω) | C | α | Frequencies |
|---|---|---|---|---|---|
| Z1 | 470 | 1470 | 4.70 nF | 1.0 | 5-100 kHz, linear, 1 kHz step, N = 96 |
| Z2 | 84.40 | 123.60 | 2.31 µF | 0.747 | 3 kHz-1 MHz, logarithmic, N = 256 |
| Z3 | 3235.10 | 5205.33 | 9.737 nF | 0.73 | 3 kHz-1 MHz, logarithmic, N = 17 |

For Z3, R∞, R0 and α are the average values for 9 females reported by Anusha et al.
(I2MTC 2017), and C is chosen so that fc = 460.8 kHz.

## Reference CNLS

Complex nonlinear least squares following the multistart protocol of T. J. Freeborn,
Pers. Ubiquit. Comput. 23 (2019) 279-285:

- Levenberg-Marquardt (`functions/cole_fit_cnls.m`; the same algorithm on the
  microcontroller, `arduino/Cole_estimator/cole_cnls.h`)
- unweighted objective: sum of (R − R̂)² + (X − X̂)²
- constraints: R∞ ≥ 0, R1 > 0, 10⁻³ ≤ α ≤ 1 (active-set treatment of the bounds);
  C is parametrized as ln C
- stopping: at most 3000 model evaluations, step tolerance 1e-10, objective
  tolerance 1e-6
- 100 random initial values (`functions/cole_cnls_random_starts.m`, seed 1): R∞0 and
  R10 log-uniform in (1 Ω, 10 kΩ), C0 log-uniform in (0.01 nF, 1 mF), α0 uniform in
  (0, 1); the same values are used in GNU Octave, on the microcontroller and in pyimpspec
- the converged fit with the lowest objective is retained; a start "reaches the best
  fit" if its objective is within 1e-4 (relative) of the lowest one

## DearEIS verification

`cnls_verification_DearEIS.m` fits the Cole model with pyimpspec, the fitting engine of
DearEIS (`python/dearEIS_fit.py`), from the same 100 initial values (methods `leastsq`
and `least_squares`, weight `unity`, `max_nfev = 3000`, other settings default) and
compares the objective with that of the reference CNLS. Installation (Debian/Ubuntu),
with the package versions used for the paper:

```
python3 -m venv ~/venv-eis
~/venv-eis/bin/pip install pyimpspec==5.3.0 lmfit==1.3.4 scipy==1.18.1 numpy==2.5.5
```

The results were obtained with Python 3.13.5. The path of the Python interpreter is set
in the first lines of the script (`python_cmd`, default `~/venv-eis/bin/python`); adapt
it to your installation. The package versions used in a run are written to
`results/cnls_verification_DearEIS_versions.txt`.

## Microcontroller

`arduino/` contains three copies of the same sketch (proposed method and CNLS in single
precision), each with the CNLS solver (`cole_cnls.h`) and the data headers, and each
already set to the configuration used for the paper. The settings are at the top of each
sketch. The headers are written by `export_mcu_headers.m` to `arduino/Cole_estimator/`;
the folders `Cole_estimator_A/` and `Cole_estimator_B/` contain copies of the same headers.

| Folder | Settings | Used for |
|---|---|---|
| `Cole_estimator/` | `RUN_ALL_DATASETS 1`, `RUN_PROPOSED 1`, `RUN_CNLS 1`, `USE_OLED 1`, `ALPHA_STEPS {0.01f, 0.001f, 0.0001f}` | execution times (Table III, Sec. III-C) |
| `Cole_estimator_A/` | `RUN_ALL_DATASETS 0`, `DATASET 3`, `RUN_PROPOSED 1`, `RUN_CNLS 0`, `USE_OLED 1`, `ALPHA_STEPS {0.01f}` | build A: memory of the proposed method, Fig. 4 |
| `Cole_estimator_B/` | `RUN_ALL_DATASETS 0`, `DATASET 3`, `RUN_PROPOSED 0`, `RUN_CNLS 1`, `USE_OLED 1` | build B: memory of CNLS (`ALPHA_STEPS` is not used in this build) |

1. Execution times: upload `Cole_estimator/Cole_estimator.ino` and copy the complete
   Serial Monitor output to `data/MCU_log.txt`.
2. Memory: open `Cole_estimator_A.ino` and `Cole_estimator_B.ino` and press Verify
   (no upload is needed). Write `A`, the two memory lines printed by the Arduino IDE,
   `B` and its two lines into `data/MCU_memory.txt`. Both builds contain only dataset
   Z3, so their difference is due to the estimator and, for build B, the 100 × 4 stored
   initial values (1600 B).
3. Fig. 4: upload build A and photograph the display (expected: Rinf = 3240.02,
   R0 = 5206.52, C(nF) = 9.790, Alpha = 0.73).

Only the estimator calls are timed; printing and the display are outside the timed
sections. The compiler settings of the core were not changed. The microcontroller log
prints α with four decimals, so the relative deviations of α computed from the log can
differ from Table I in the second decimal for the CNLS fits.

The CNLS cost is printed with `Serial.print`, which prints `ovf` for values above about
4.29e9. This occurs for 4 starts that converged to poor local minima (Z1: start 67; Z2:
starts 67, 78, 92). `mcu_time_memory_TableIII.m` reads these values as NaN, which does not
affect p, k99 or the times in Table III.

## Data

- `data/healthy_apple_AD5933.txt`, `data/unhealthy_apple_AD5933.txt`: edible and rotten
  apple regions measured with a custom 4-wire AD5933-based system; columns: frequency
  (kHz), R (Ω), X = −Im{Z} > 0 (Ω); 96 points, 5-100 kHz
- `data/edible_apple.png`, `data/rotten_apple.png`: photographs used in Fig. 3
- `data/MCU_log.txt`, `data/MCU_memory.txt`: microcontroller output used for Table III

## License

MIT License, see `LICENSE`.
