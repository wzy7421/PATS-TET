# Alignment With the Revised Manuscript

This code update follows the manuscript revisions made after review for
`MEAS-D-26-00315`.

## Reviewer-Driven Fixes Reflected in Code

1. **Sampling-rate consistency**
   - `default_pats_tet_options(200)` selects a 20-90 Hz passband.
   - `default_pats_tet_options(1024)` selects a 20-450 Hz passband.
   - This avoids the invalid 20-450 Hz filtering of 200 Hz signals.

2. **Reproducible PATS**
   - `pats_template_subtraction_revised.m` defines the adaptive template
     scaling coefficient `alpha`, robust residual threshold `theta`, and
     regulation function `f(mu, sigma^2, theta; t)`.

3. **Reproducible TET**
   - `tet_reconstruct.m` defines the slow component, fast component, FFT
     frames, Renyi entropy, kurtosis, transient score and reconstruction
     weighting.

4. **Metric interpretation**
   - `cardiac_periodicity_score.m` returns a unitless cardiac-periodicity
     score.
   - `evaluate_reconstruction_metrics.m` reports `DeltaPM` in dB as
     cardiac-periodicity reduction.
   - `DeltaSNR` is computed only when a clean reference is supplied.

5. **Data boundary**
   - Private self-collected raw data are intentionally not stored here.
   - `examples/demo_pats_tet_synthetic.m` provides a reproducible controlled
     mixture for code testing.

## Suggested Reporting Language

> The MATLAB implementation used dataset-specific preprocessing. Public
> 200 Hz recordings were filtered at 20-90 Hz, while 1024 Hz self-collected
> recordings were filtered at 20-450 Hz. PATS-TET reconstruction was performed
> by robust R-peak-aligned adaptive template subtraction followed by TET
> transient weighting based on Renyi entropy and kurtosis.
