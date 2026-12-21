# Analysis code

Code supporting Korobkova & Dias, *GABAergic neurons of the zona incerta as a
sensory–motivational integration hub*.

The behavioural statistics and figures are produced by `../ZI_Motivation_clean.Rmd`
from the curated CSVs in `../data/`. The code here is everything upstream of
those CSVs, plus the photometry pipeline, which is not represented in the Rmd at
all.

Notebook outputs have been stripped (235 MB → 0.4 MB); re-run to regenerate.

Raw recordings are not in this repository. Paths at the top of each script point
to the acquisition folders and must be edited before re-running.

---

## photometry/

Fiber photometry — **Figures 3, 4, S5**.

### preprocessing/
Neurophotometrics FP300 recordings → z-scored ΔF/F and peri-event segments.
This implements the pipeline described in the Methods: edge cropping,
deinterleaving of LedState 2 (470 nm) and LedState 1 (415 nm isosbestic),
biexponential fit to the isosbestic with 4th-degree polynomial fallback,
Tukey-biweight robust alignment, ΔF/F = 100·(F470−fit)/fit, session-wide
z-scoring, and baseline-normalised peri-event extraction.

| File | Role |
|---|---|
| `NPM_analysis_optimized.ipynb` | **Reference implementation.** Reads TTL events from Input0 |
| `NPM_analysis_optimized_bnc1.ipynb` | Same, reading events from Input1 |
| `NPM_analysis_optimized_1to0.ipynb` | Falling-edge (1→0) events, e.g. lever retraction |
| `NPM_analysis_optimized_smooth.ipynb` | With additional smoothing |
| `NPM_analysis_optimized_1to0_smooth.ipynb` | Falling-edge + smoothing |

### averaging/
Cross-animal peri-event averaging and condition comparison. Note that
`fiber_photometry_multi_animal_average.ipynb` normalises **per trial** against
the pre-event baseline SD, which is not the session-wide z-scoring used in
`preprocessing/`; the two give different amplitude scales for the same data.

### sync_and_events/
Alignment of photometry to operant behaviour, and extraction of behavioural
event times.

| File | Role |
|---|---|
| `merging_fiber_and_operant.ipynb` | Merge photometry with PACKWIN operant records |
| `finding_time_code.ipynb` | Recover timestamps where BNC sync was unavailable |
| `label_fiber_by_behaviour.ipynb` | Label photometry frames by behavioural state |
| `labeling_rewarded_detector.ipynb` | Classify rewarded vs non-rewarded magazine entries |
| `extracting_irt.ipynb` | Inter-response times — produces `../data/opto_irt.csv` (**Fig. S6**) |

### matlab/
Earlier MATLAB implementation of the same preprocessing, used for the 2023–24
cohorts before the Python pipeline.

### superseded/
Earlier exploratory versions, retained for provenance. Not used for any figure
in the manuscript.

---

## waveform_analysis/

Peri-event waveform quantification added during revision, in response to the
reviewer request for waveform analysis of **Figure 3**.

| File | Role |
|---|---|
| `waveform_core.py` | Preprocessing (reproduces `NPM_analysis_optimized.ipynb`) and peri-event segment extraction |
| `waveform_params.py` | Per-trial waveform parameters; circular-shift permutation tests; hierarchical bootstrap |
| `run_analysis.py` | Per-dataset group traces, significance windows, per-animal response tests |
| `modality_comparison.py` | Press vs auditory vs visual on matched windows — peak amplitude, latency, fixed-interval decay slope |
| `reward_dip_analysis.py` | Pre-reward epoch, addressing the reviewer question on Fig. 3B |
| `fr1_per_animal_figure.py` | Per-animal delayed-FR1 panels under both normalisations |

Run `modality_comparison.py` with an optional post-event window in seconds
(default 1.0); all other scripts take no arguments.

`modality_comparison.py` writes the per-animal parameter table to
`../data/photometry_waveform_params.csv`. The statistics reported for those
parameters (Kruskal-Wallis across event types, pairwise Wilcoxon rank-sum tests
and rank-biserial effect sizes) are computed in `../ZI_Motivation_clean.Rmd`,
section 4, so that all inferential statistics in the manuscript are produced by
R; the Python scripts perform signal processing only.

---

## behaviour/

### optogenetics/
Lever-press rates by stimulation condition from raw PACKWIN exports —
**Fig. 6C, S8**. Upstream of `../data/opto_training.csv`,
`opto_training_progress.csv` and `opto_success.csv`.

Run `compute_pressing_rates.py` first; the `analyze_*` scripts consume its
output, and `analyze_opto_conditions_light1_only.py` restricts the analysis to
the rewarded (light1) cue.

### open_field_dlc/
DeepLabCut tracking output → locomotor and corner-occupancy measures —
**Fig. S1**. Upstream of `../data/open_field_gi.csv`.

### r_analyses/
Per-experiment R scripts that produced the curated CSVs in `../data/`.

| File | Figure |
|---|---|
| `pit_lmm_analysis.R` | **Fig. 5** — linear mixed-effects model, block × group × sex |
| `pit_gfp_epoch_analysis.R` | Fig. 5, GFP control epochs |
| `fr1_training_analysis.R` | Fig. S7 — FR1 acquisition, PIT cohort |
| `GI_fr1_training_analysis.R` | FR1 acquisition, inhibitory DREADD cohort |
| `GQ_fr1_training_analysis.R` | FR1 acquisition, excitatory DREADD cohort |
| `stress_fr1_training_analysis.R` | Fig. S4 — FR1 acquisition under chronic stress |
| `zi_publication_analysis.R` | Supplementary summary statistics |
| `pulling_dataset.py` | Assembles behavioural records for the photometry cohorts |

---

## Software

Python 3 with NumPy, SciPy, pandas, matplotlib (and numba for the optimised
notebooks). R 4.x with tidyverse, lme4, lmerTest, ggpubr, rstatix. MATLAB R2021b
or later for `photometry/matlab/`.
