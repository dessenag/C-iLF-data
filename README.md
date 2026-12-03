# Data supporting: Complex-valued data partitioning for experimental modal analysis with the Loewner Framework

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24777748.svg)](https://doi.org/10.5281/zenodo.24777748)

**Author:** Gabriele Dessena <a href="https://orcid.org/0000-0001-7394-9303"><img src="https://upload.wikimedia.org/wikipedia/commons/0/06/ORCID_iD.svg" alt="ORCID iD" width="16" height="16"></a> [0000-0001-7394-9303](https://orcid.org/0000-0001-7394-9303)

Department of Aerospace Engineering, [Universidad Carlos III de Madrid](https://ror.org/03ths8210), Spain

This repo contains the code and data for the preprint:

G. Dessena, M. Civera, and A. Marcos, "Complex-valued data partitioning for experimental modal analysis with the Loewner Framework," [arXiv:2612.02349](https://doi.org/10.48550/arXiv.2612.02349), 2026. Preprint.

When using the data in this repository, please always cite [1] and [2]; when running `Numerical/main.m`, which downloads and uses the complex-valued improved Loewner Framework code of [3], also cite [3]. The same content, with the schematics of the two systems, is in [README.pdf](/README.pdf).

The repository reproduces the numerical case study of Section 3 of [1] (Tables 1-2, Figures 3-20) and reports the modal parameters identified in the experimental case study of Section 4 (Tables 4-5, Figures 23-26). The numerical system is a six-degree-of-freedom (6-DoF) mass-spring-damper chain excited at mass 1 through a compliant mount, with the six absolute accelerations measured. The experimental system is the eight-degree-of-freedom (8-DoF) mass-spring system of the Los Alamos National Laboratory (LANL), excited at mass 1 by an impact hammer or an electrodynamic shaker. The LANL records, which the author retrieved from the LANL website on 15 May 2023 and which are no longer available there, are third-party data that the author has no permission to share.

## Repository structure

| Path | Description |
|---|---|
| [`Numerical/main.m`](/Numerical/main.m) | Script that reproduces the numerical case study of [1] and checks every result against the published values at the end; run it from the `Numerical` folder |
| [`Numerical/get_cilf.m`](/Numerical/get_cilf.m) | Called by `main.m`. If `iLF.m` and `stabilisation_diagram.m` of [3] are already on the MATLAB path, it uses them. Otherwise, on the first run, it downloads the latest release of [3] from Zenodo and copies `iLF.m` and `Utilities/stabilisation_diagram.m`, with their `LICENSE`, into `Numerical/C-iLF/`, which is not part of this repository; later runs use that folder. The results were verified with version [10.5281/zenodo.24757281](https://doi.org/10.5281/zenodo.24757281); delete `Numerical/C-iLF/` to fetch the latest release again |
| [`Numerical/data/benchmark_data.mat`](/Numerical/data/benchmark_data.mat) | FRFs (6 outputs x 1 input x 541 lines, 1-100 Hz) and IRFs (6 x 4096 samples) used in the paper, `data(s, q)` for excitation `s` (Impulse, Random, Sine, Pink) and noise condition `q` (NoNoise, SNR60dB, SNR40dB, SNR25dB, SNR10dB); `system` (mass, damping and stiffness matrices) and `baseline` (analytical natural frequencies, damping ratios and mode shapes, Table 1 of [1]) |
| [`Numerical/data/published_selection.mat`](/Numerical/data/published_selection.mat), [`published_selection.csv`](/Numerical/data/published_selection.csv) | The poles selected in the paper on the noise-free stabilisation diagrams (model order, natural frequency [Hz], damping ratio [-] and, in the `.mat` file, the mode shape), per excitation and method |
| [`Numerical/data/published_noise_tracking.mat`](/Numerical/data/published_noise_tracking.mat) | The noise maps of the paper (Figures 9-20 of [1]), per excitation and method, 6 modes x 4 SNR levels: signed relative errors of natural frequency and damping ratio [%] and MAC against the analytical modes; NaN marks a mode not recovered |
| `Numerical/*.m` | Functions called by `main.m`: `modal_identification.m`, `modal_stabilization.m`, `modal_noise_tracking.m`, `modal_timing.m` (pipeline steps); `modal_build_system.m`, `modal_simulate_data.m` (system and new realisations); `plot_*.m` (figures); `print_tables.m`, `check_against_paper.m`; `match_to_baseline.m`, `track_modes_vs_baseline.m`, `hankel_embed.m`, `frf_to_irf.m` (helpers) |
| `Numerical/lib/` | Identification routines and signal tools: `n4sid_fr.m`, `DMD_id.m`, `pLSCF_id.m`, `RFP_id.m`, `h1_frf.m`, `positiveFFT.m`, `white_wgn.m`, `bandlimited_wgn.m`, `pink_noise.m`, `MDOF_simulation_lsim.m`. The standard and complex-valued iLF (`iLF.m`) and the stabilisation diagram with pole selection (`stabilisation_diagram.m`) come from [3] through `get_cilf.m` |
| [`Experimental/Impulse_modalParam.xlsx`](/Experimental/Impulse_modalParam.xlsx), [`Random_modalParam.xlsx`](/Experimental/Random_modalParam.xlsx) | Modal parameters of the first five elastic modes of the undamaged LANL 8-DoF system identified in [1] from the impulse (hammer) and random (shaker, 6 V) records, one row per mode, one column per method: N4SID, DMD, pLSCF, RFP, iLF (standard) and C-iLF (complex-valued) |
| [`README.pdf`](/README.pdf) | This description as a formatted document, with the system schematics |

Each `.m` file opens with a header giving its syntax, inputs, outputs and dependencies.

### Sheets of the experimental workbooks

| Sheet | Content |
|---|---|
| Natural Frequencies | Columns Mode, Reference, N4SID, DMD, pLSCF, RFP, iLF, C-iLF; natural frequency [Hz] (Tables 4-5 of [1]) |
| Damping Ratios | Same column layout; damping ratio [-] |
| MAC (vs pLSCF) | Columns Mode, N4SID, DMD, RFP, iLF, C-iLF; MAC between the mode shape of each method and the pLSCF mode shape, which is the reference because no mode shapes of this system are available in the literature (Figures 24c and 26c of [1]) |
| Model Order | Model order of the stabilisation diagram at which each mode was selected |
| Mode Shapes (*method*) | 8 rows (masses 1-8) x 5 columns (modes), real-valued mode shapes, unit maximum amplitude, sign aligned with the pLSCF shape of the same mode (Figures 23 and 25 of [1]) |
| Mode Shapes (C-iLF) Re / Im | Real and imaginary parts of the complex C-iLF mode shapes, scaled so that the largest component is real, positive and of unit modulus |

The Reference column is the identification of Hemez and Doebling [4]: Table 1 of [4] ("identified values") for the impulse record; for the random record, the values identified at the same 6 V drive level without impact, read graphically from the level-dependence plots (Figures 7-8) of [4].

## The `main.m` script

| Setting | Values | Effect |
|---|---|---|
| `DATA` | `'stored'` (default), `'simulate'` | loads the FRFs and IRFs used in the paper, or simulates them again |
| `SEED` | `'paper'`, integer | with `DATA = 'simulate'`: `'paper'` regenerates the data of the paper exactly, whereas an integer gives a new realisation of the inputs and of the noise |
| `SELECTION` | `'review'` (default), `'manual'`, `'stored'` | `'review'` opens each noise-free stabilisation diagram with the poles of the paper already selected: press *Done* to accept them, or click and delete poles first; `'manual'` starts from an empty selection, as done for the paper; `'stored'` applies the published selection without opening any window, and is used automatically when MATLAB runs without a display |
| `RUN_TIMING` | `false`, `true` | runs the timing study of Table 2 (about 10 minutes; the times depend on the machine) |

The script runs in seven sections:

1. loads or simulates the FRFs and impulse response functions (IRFs);
2. identifies the modal parameters from each of the 4 excitations (impulse, random, swept sine, pink noise) x 5 noise conditions (noise-free, 60, 40, 25 and 10 dB SNR) with the six methods of [1]: N4SID, DMD, pLSCF, RFP, standard iLF and complex-valued iLF (C-iLF), over model orders 12:2:80;
3. builds the noise-free stabilisation diagrams (4 excitations x 6 methods) and selects one pole per mode on each of them;
4. tracks the analytical modes through the noisy conditions (Section 3.3 of [1]);
5. draws Figures 3-20 of [1] into `Figures/` (PDF) and `Figures/matlab/` (PNG and FIG), as listed below;
6. prints Table 1 of [1] and, with `RUN_TIMING = true`, runs the timing study of Table 2;
7. compares the noise-free selection and the noise maps with the published values (`data/published_*.mat`).

| Figure of [1] | Files in `Numerical/Figures/` |
|---|---|
| 3 | `Impulse_NoNoise_stab_modeshapes.pdf` |
| 4, 6, 7, 8 | `<Signal>_NoNoise_comparison_{fn,zeta,mac}.pdf` and `NoNoise_comparison_legend.pdf`, for Impulse, Random, Sine and Pink |
| 5 | `Impulse_NoNoise_Loewner_magnitude.pdf` |
| 9-11, 12-14, 15-17, 18-20 | `noise_<Signal>_<Method>_{fn_error,zeta_error,mac}.pdf`, for Impulse, Random, Sine and Pink |

## Requirements

`DATA = 'stored'` needs MATLAB only (R2021b or later; developed on R2025b). `DATA = 'simulate'` also needs the Control System, Signal Processing and Statistics and Machine Learning Toolboxes. The complete run takes about 13 minutes, plus the pole selection; it took 12.5 minutes on a workstation with 2 x Intel Xeon CPU E5-2673 v4 at 2.30 GHz (20 cores each), 288 GB of RAM and Windows 11 Pro (version 23H2). Unless C-iLF [3] is already on the MATLAB path, the first run needs an internet connection to download its code from Zenodo (`get_cilf.m`); without one, copy `iLF.m` and `Utilities/stabilisation_diagram.m` from [3] into `Numerical/C-iLF/`.

## Licence

This repository is released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0), see [LICENSE](/LICENSE), except the identification routines and signal tools in `Numerical/lib/`, which are released under the GNU General Public License v3.0, see [Numerical/lib/LICENSE](/Numerical/lib/LICENSE). The C-iLF files that `get_cilf.m` downloads into `Numerical/C-iLF/` are not part of this repository and remain under the GNU General Public License v3.0 of [3].

## Repository citation

G. Dessena, Data supporting: Complex-valued data partitioning for experimental modal analysis with the Loewner Framework. (2026). Department of Aerospace Engineering, Universidad Carlos III de Madrid. doi: [10.5281/zenodo.24777748](https://doi.org/10.5281/zenodo.24777748).

## Acknowledgements

The author would like to thank the Los Alamos National Laboratory and the authors of [4] for making the experimental data openly accessible. The Department of Aerospace Engineering at Universidad Carlos III de Madrid has been accredited as a Unit of Excellence "María de Maeztu", a distinction awarded by the Spanish State Research Agency for the period 01/01/2026-31/12/2031.

## References

1. G. Dessena, M. Civera, and A. Marcos, "Complex-valued data partitioning for experimental modal analysis with the Loewner Framework," arXiv:2612.02349, 2026. Preprint. doi: [10.48550/arXiv.2612.02349](https://doi.org/10.48550/arXiv.2612.02349).
2. G. Dessena, "Data supporting: Complex-valued data partitioning for experimental modal analysis with the Loewner Framework," Universidad Carlos III de Madrid, 2026. doi: [10.5281/zenodo.24777748](https://doi.org/10.5281/zenodo.24777748).
3. G. Dessena, "A tutorial for the complex-valued partitioning version of the improved Loewner Framework for modal analysis," Universidad Carlos III de Madrid, 2026. doi: [10.5281/zenodo.24756623](https://doi.org/10.5281/zenodo.24756623).
4. F. M. Hemez and S. W. Doebling, "Review and assessment of model updating for non-linear, transient dynamics," Mechanical Systems and Signal Processing, vol. 15, no. 1, pp. 45-74, 2001. doi: [10.1006/mssp.2000.1351](https://doi.org/10.1006/mssp.2000.1351).
