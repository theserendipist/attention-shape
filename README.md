# 🎯 Attention Breadth Shape — (EEG & Eyetracking) Supplementary Code

MATLAB code for the EEG and eyetracking preprocessing, coherence analysis, and figure generation described in the accompanying paper.

## 📦️ Requirements

- MATLAB R2025b or later
- [FieldTrip toolbox](https://www.fieldtriptoolbox.org/) (for EEG preprocessing and bandpass filtering)
- [Edf2Mat toolbox](https://github.com/uzh/edf-converter) (for eyetracking `.edf` import)

## 🗃️ Repository structure

```
repo/
├── preprocessing/
│   ├── eeg_preprocessing.m             — EEG preprocessing pipeline (one participant at a time)
│   ├── eeg_preprocessing_summary.m     — Summarises bad channels and bad trials across participants
│   └── eyetracking_preprocessing.m     — Eyetracking: blink correction, saccade exclusion, averaging
│
├── analysis/
│   ├── coherenceAll.m                  — Coherence spectrogram per cue condition (vectorised)
│   ├── coherenceDifferences.m          — Pairwise cue-condition coherence differences
│   ├── coherenceOnset.m                — Coherence at tagged frequencies with early/late onset split
│   ├── trialwise.m                     — Trial-wise phase similarity at tagged frequencies
│   └── accuracy.m                      — Behavioural accuracy extraction across participants
│
├── plotting/
│   ├── plotDiffs.m                     — Grand average coherence traces and cue-difference plots
│   ├── plotOnset.m                     — Coherence traces split by trial onset timing
│   ├── plotSpectro.m                   — Time-frequency spectrograms
│   ├── plotTopo.m                      — Topographic maps of coherence
│   ├── plotTopoTrialwise.m             — Topomaps for trial-wise phase similarity
│   ├── plotTrialwiseAB.m               — Trial-wise phase similarity by attention condition
│   └── plotAccuracy.m                  — Behavioural accuracy plots
│
└── helpers/
    ├── coherence.m                     — Sliding-window coherence (vectorised)
    ├── blink_edge_correction.m         — Blink detection and edge interpolation for eyetracking
    ├── fastTEPSpow_LOO.m               — Phase similarity via leave-one-out cross-validation
    ├── OneDimClusterPermutation.m      — One-dimensional cluster permutation test
    ├── plot_topotemplate.m             — Topomap plotting helper
    ├── skymap.m                        — Custom colormap
    └── topotemplate.mat                — Electrode layout template
```

## 🚀 Setup

1. Clone or download this repository.
2. In each script you intend to run, edit the **Configuration** and/or **Settings** section at the top:
   - `dir_data` / `parent_folder` — set to the folder containing your participant subfolders (each named with the two-letter participant ID).
   - `dir_fieldtrip` / `addpath('<path_to_fieldtrip>')` — set to your FieldTrip installation root.
   - Any output paths (`dir_saving`, `output_file`, etc.).
3. Add the `helpers/` folder to your MATLAB path, or run scripts from the repo root so that the relative `../helpers/` path resolves correctly.

## 🗂️ Data structure expected by the scripts

```
<path_to_data>/
├── AA/
│   ├── AA_EEG.bdf               — raw EEG (BioSemi)
│   ├── data.mat                 — behavioural data
│   ├── AA_preprocessed.mat      — output of eeg_preprocessing.m
│   └── analysis/
│       └── coherence_data_all.mat   — output of coherenceAll.m
├── BB/
│   └── ...
└── ...
```

## 🔄 Analysis workflow

The typical order of execution is:

1. **`preprocessing/eeg_preprocessing.m`** — run once per participant to produce `<ID>_preprocessed.mat`.
2. **`preprocessing/eeg_preprocessing_summary.m`** — generates a summary table of preprocessing quality.
3. **`analysis/coherenceAll.m`** — computes coherence spectrograms; saves `coherence_data_all.mat` per participant.
4. **`analysis/coherenceDifferences.m`** — loads `coherence_data_all.mat`, computes cue-condition difference traces.
5. **`analysis/coherenceOnset.m`** — independently computes trial-balanced coherence at the tagged frequencies with an early/late onset split; saves `coherence_data_onset.mat`.
6. **`analysis/trialwise.m`** — trial-wise phase similarity.
7. **`analysis/accuracy.m`** — behavioural accuracy.
8. **`plotting/`** — any plotting script can be run after its corresponding analysis script has saved output.

Eyetracking preprocessing (`preprocessing/eyetracking_preprocessing.m`) is independent of the EEG pipeline and can be run at any point. However, it is recommended to be ran along with the EEG preprocessing in case participants need to be excluded from subsequent analysis steps.
