# Analysis code

MATLAB scripts that recompute with SPM functions (SPM25, DCM12.5), from the files of this repository, the inputs of the
connectivity models and the statistics of the connectivity analysis reported in the paper. The main values are printed;
the tables of `dcmStatistics.m` are written to `code/results/`.

| Script | Analysis | SPM functions | In the paper |
|---|---|---|---|
| `dcmInputs.m` | Inputs of the participant-level DCMs of the reported model, rebuilt from the trial onsets and the number of volumes of each run, both run by run and as a single session with shifted onsets; number of input bins that differ from those of the DCMs (0 when built run by run) | `spm_get_ons`, `spm_load` | Methods |
| `dcmStatistics.m` | 1. Comparison of the six models of each set (time series adjusted and not adjusted for kinematics): fixed and random effects on the free energies of the participant-level DCMs, families of placements and codings, variance explained by each DCM; the reported model with and without the visual modulation of the M1 self-connection (time series not adjusted). 2. Bayesian contrasts between conditions on the posterior of the group-level model of the reported model, with the time series adjusted and not adjusted for kinematics. 3. Posterior correlations between the driving inputs and the modulations of the same node in the participant-level DCMs of the reported model | `spm_dcm_bmc`, `spm_BMS`, `spm_compare_families`, `spm_dcm_fmri_check`, `spm_Ncdf` (as in `spm_dcm_review`), `spm_cov2corr`, `spm_fieldindices` | Table 1; Supplementary Table 2; Results; Methods; Supplementary Note 1 |

Usage: in MATLAB, with SPM25 on the path, from the folder of the repository:

```matlab
cd code
dcmInputs
dcmStatistics
```

`dcmInputs` takes a few seconds, `dcmStatistics` a few minutes. Exceedance probabilities are estimated by sampling and can differ in the third decimal between runs. The code is released under the MIT License (see `LICENSE` in this folder).
