# PATS-TET ECG Artifact Suppression for sEMG

MATLAB code for ECG artifact suppression and high-fidelity surface EMG
reconstruction. The repository keeps the original comparison baselines
(TS, ATS, HP200, ATS+HP200, SWT, EKS2, EKS25, EMD and PATS) and adds a
transparent PATS-TET implementation aligned with the revised Measurement
manuscript.

## What Was Updated

- Added `pats_tet/`, an end-to-end PATS-TET module for one sEMG channel.
- Added sampling-rate-aware preprocessing:
  - `fs <= 250 Hz`: default 20-90 Hz band-pass, suitable for 200 Hz public data.
  - `fs > 250 Hz`: default 20-450 Hz band-pass, suitable for 1024 Hz recordings.
- Added robust adaptive PATS template subtraction with explicit `alpha`,
  `theta` and regulation-function logic.
- Added TET reconstruction using local kurtosis and Renyi entropy (`q = 2`).
- Added cardiac-periodicity reduction `DeltaPM` and optional reference-based
  `DeltaSNR` metrics.
- Added a synthetic demo that runs without private data.
- Updated `ecg_removal.m` to include `PATS-TET` in the comparison workflow.

## Quick Start

Run the synthetic demo first:

```matlab
cd examples
demo_pats_tet_synthetic
```

Expected console output includes `DeltaSNR`, `DeltaPM`, and the selected
preprocessing band. The demo also plots the reference clean EMG,
ECG-contaminated EMG, estimated ECG artifact and PATS-TET reconstruction.

## Use on One Signal

```matlab
addpath('analysis')
addpath('filters')
addpath('pats_tet')

fs = 1024;                  % or 200 for the public recordings
emg = raw_emg(:);           % ECG-contaminated sEMG
rPeaks = r_peak_mask(:);    % logical mask or sample indices

[cleanEmg, details] = pats_tet_filter_signal(emg, rPeaks, fs);
metrics = evaluate_reconstruction_metrics(emg, cleanEmg, rPeaks);
```

If a clean reference or controlled synthetic mixture target is available:

```matlab
metrics = evaluate_reconstruction_metrics(emg, cleanEmg, rPeaks, ...
    'Reference', reference_emg);
```

## Main Pipeline

The legacy end-to-end comparison script is still:

```matlab
ecg_removal
```

If the original private data are available, place them as either:

```text
../data/csv/subject1.csv
../data/csv/subject2.csv
```

or:

```text
../data/subject1.zip
../data/subject2.zip
```

The script writes output to `../results/`, and PATS-TET is included in the
plotted and quantitative comparisons. If these private files are not present,
`ecg_removal` automatically runs the reproducible synthetic PATS-TET demo
instead of failing at the data-loading step.

## Important Reproducibility Notes

- Do not apply a 20-450 Hz band-pass filter to 200 Hz data. The helper
  `default_pats_tet_options(fs)` prevents this by constraining the upper
  cutoff below the Nyquist frequency.
- `Accuracy` and `F1` should be treated as supplementary downstream
  quality-assessment metrics, not as primary evidence of artifact suppression.
- Primary signal-reconstruction outcomes are `DeltaSNR` and cardiac-periodicity
  reduction `DeltaPM`.
- Private self-collected raw data are not included. Use the synthetic demo or
  your own measured/synthetic mixtures for reproducible testing.

## Repository Layout

```text
analysis/                 Existing SNR, periodicity and plotting utilities
ecg_utils/                R-peak detection utilities
filters/                  Butterworth filtering and EMG envelope helpers
pats/                     Original model-based PATS implementation
pats_tet/                 Revised PATS-TET implementation
examples/                 Reproducible synthetic demo
template_subtraction/     TS and ATS baselines
ecg_removal.m             Legacy comparison script with PATS-TET added
```

## Citation Note

If this repository accompanies a manuscript or resubmission, cite the final
published article once available. Until then, describe it as MATLAB code for
the PATS-TET ECG artifact suppression and sEMG reconstruction framework.
