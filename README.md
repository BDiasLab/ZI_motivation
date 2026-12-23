# ZI_motivation

Data and analysis code for:

**Demonstrating the ability of GABAergic cells in the zona incerta to modulate
motivation**
Laura Korobkova and Brian G. Dias

The study combines chemogenetic and optogenetic manipulation of GABAergic
neurons in the zona incerta (ZI) with fiber photometry, to test whether these
neurons integrate sensory information into motivational signals. vGAT-CRE mice
were tested on progressive-ratio and Pavlovian paradigms, after chronic
unpredictable stress, and during multimodal sensory stimulation.

## Repository layout

```
ZI_Motivation_clean.Rmd   behavioural statistics and figures
data/                     curated datasets read by the Rmd
code/                     analysis code upstream of those datasets
```

### `ZI_Motivation_clean.Rmd`

Reproduces the behavioural analyses and figures: progressive-ratio breakpoints
for the inhibitory and excitatory DREADD cohorts, the chronic-stress rescue,
open-field and memory controls, Pavlovian-to-instrumental transfer, the
optogenetic experiments, and the reward-discrimination photometry summary.

Open in RStudio and knit, or run the chunks directly. All input paths are
relative to the repository root, so set the working directory there.

### `data/`

Curated CSVs, one or more per experiment, plus `excluded_animals.csv` and
`subjects_summary.csv`. These are the processed outputs of the pipelines in
`code/`, not raw recordings.

`subjects_summary.csv` is written by the Rmd itself and will be regenerated
when the document is knit.

### `code/`

Everything upstream of `data/`, including the fiber photometry pipeline, which
the Rmd does not cover. Organised as:

| Directory | Contents |
|---|---|
| `photometry/preprocessing/` | Neurophotometrics recordings → z-scored ΔF/F and peri-event segments |
| `photometry/averaging/` | Cross-animal peri-event averaging and condition comparison |
| `photometry/sync_and_events/` | Photometry–operant synchronisation, event labelling, inter-response times |
| `photometry/matlab/` | Earlier MATLAB implementation, used for the 2023–24 cohorts |
| `photometry/superseded/` | Earlier exploratory versions, retained for provenance |
| `waveform_analysis/` | Peri-event waveform quantification added during revision |
| `behaviour/optogenetics/` | Lever-press rates by stimulation condition |
| `behaviour/open_field_dlc/` | DeepLabCut tracking → locomotor and corner-occupancy measures |
| `behaviour/r_analyses/` | Per-experiment R scripts that produced the curated CSVs |

See `code/README.md` for a file-by-file description and the figure each one
supports.

**Raw recordings are not included here.** Photometry recordings and operant
records are large and are archived separately; paths at the top of each script
point to the acquisition folders and must be edited before re-running. Notebook
outputs have been stripped to keep the repository small.

## Software

- **R** 4.x — tidyverse, lme4, lmerTest, ggpubr, rstatix, car
- **Python** 3 — NumPy, SciPy, pandas, matplotlib (numba for the optimised
  photometry notebooks)
- **MATLAB** R2021b or later, for `code/photometry/matlab/`

## License

Released under the MIT License; see [LICENSE](LICENSE).

The licence covers the code in this repository. The datasets in `data/` are
released alongside it for reuse with attribution to the paper.

## Contact

Questions about the data or code: korobkov@usc.edu
