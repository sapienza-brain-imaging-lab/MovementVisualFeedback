# Active inference in human parieto-frontal circuits: subadditive integration of movement and its visual feedback

Data, results and analysis code accompanying Tani, M., Ferruzzi, S., Costanzo, R., Perrone, M., & Galati, G., *Active
inference in human parieto-frontal circuits: subadditive integration of movement and its visual feedback* (submitted).

Sapienza Brain Imaging Lab, Department of Psychology, Sapienza University of Rome.

All surface data are in fsLR 32k grayordinate space (CIFTI-2 `.dscalar.nii`, readable with Connectome Workbench or
nibabel). Twenty-four participants, coded sub-01 to sub-24.

The experiment crossed movement execution (Move, Stay) with visual feedback of the participant's own moving hand
(Visible, Invisible) in four conditions: Move Visible (MV, `move_visible`), Move Invisible (MI, `move_invisible`), Stay
Visible (SV, `stay_visible`; the virtual hand replays a movement executed by the same participant on an earlier MV
trial) and Stay Invisible (SI, `stay_invisible`).

## Contents

### `maps/` — unthresholded group-level maps

- `glm-fixed/`: main general linear model (the trials of each of the four conditions modeled with 2.5-s boxcars; error
  trials modeled separately; parametric modulation by the end of the reach, `reachingEnded`). For each condition (vs. the
  implicit baseline) and each contrast — main effect of movement (`MainEffectMovement`), main effect of hand visual
  feedback (`MainEffectVisualFeedback`), superadditive (`SuperadditiveInteraction`, [MV − MI] > [SV − SI]) and
  subadditive (`SubadditiveInteraction`) interaction, movement without visual feedback (`Move`, MI − SI), visual
  feedback without movement (`VisualFeedback`, SV − SI) and the pairwise comparisons between conditions (`MVvsMI`,
  `SIvsSV`, ...) — the `stat-t` map (one-sample t test across participants, 23 degrees of freedom) and the
  `stat-effect` map (group mean of the contrast, whose positive weights sum to 1 and negative weights to −1, so that,
  for example, the interaction map is (MV − MI − SV + SI)/2); `parameter-*` maps: parametric modulation by
  `reachingEnded` in MI, MV and SV.
- `glm-fixedKin/`: the same model with two additional regressors, used as a control for the kinematic differences
  between MV and MI: the duration of the grip phase (`kinGrasp`, from the end of the reach to the start of the movement
  back) and the curvature of the reach (`kinCurvature`), modeling the correctly executed MI and MV trials with the same
  2.5-s boxcars, scaled by the value of each trial and mean-centered across the MI and MV trials of the run
  (`regressor-*` maps).

### `regions/` — nodes of the connectivity models

- `group/`: group-level nodes in the left hemisphere: anterior superior parietal lobule (aSPL), anterior intraparietal
  sulcus (aIPS), dorsal and ventral premotor cortex (PMd, PMv), from the intersection of the main effects of movement
  and hand visual feedback, and primary motor cortex (M1), from the main effect of movement; each mask holds the t
  values of its vertices. `regions.tsv` gives the file, the label used in the paper, the definition and the name of the
  node in the dynamic causal models (`SPL` is the aSPL of the paper).
- `probabilistic/`: for the five nodes, the proportion of participants whose individual node (defined on the
  participant's own statistical maps) includes each vertex. `probabilistic.json` gives, for each node, the number of
  participants with an individual node (for the others, the group-level node was used) and the size of the nodes.

### `timeseries/` — regional time series of the connectivity models

For each participant, the first eigenvariate of each node (columns aSPL, aIPS, PMd, PMv, M1; repetition time 0.8 s;
the four runs concatenated), as entered in the dynamic causal models (`DCM.Y.y`), extracted from unsmoothed data
after regressing out the effects of no interest (error trials, nuisance regressors): `*_desc-dcmKin_timeseries.tsv`,
from which the two kinematic regressors of `maps/glm-fixedKin` (`kinGrasp`, `kinCurvature`; not orthogonalized) were
also regressed out, for the models with the suffix `KinVisM1`, including the reported one;
`*_desc-dcm_timeseries.tsv` for the other models. `*_desc-dcm_inputs.tsv`: the onset and duration (s, from the start
of the concatenated series) of every trial, errors included, of the three conditions that enter the models (MI, SV,
MV), as sampled in the inputs of the models (time bins of 0.05 s), the same for all models. `timeseries.json` gives the
region of each column. In the factorial models, the input of movement is MI + MV, that of hand visual feedback SV + MV,
and that of their interaction MV.

SPM specifies a DCM for task fMRI on a single session, so the four runs of each participant were concatenated. The runs
differ in length, because the intervals between trials are random. `runs.tsv` gives, for each run, the number of volumes
in the concatenated series (`volumes`), the position of the first one (`first_volume`) and the number of volumes removed
at the start of the run, acquired before the steady state of the signal (`removed_volumes`). The inputs were built run by
run with `spm_get_ons`, each run with its own number of volumes, and the confounds of each run (constant, nuisance
regressors and high-pass filter) were kept separate (`DCM.Y.X0`), as when runs are concatenated with SPM
(`spm_fmri_concatenate`). `code/dcmInputs.m` rebuilds the inputs of the reported model in this way.

### `dcm/` — dynamic causal models (SPM25, DCM12.5)

Two sets of six models, each crossing three placements of the driving inputs with two codings of the conditions.
Placements: both factors driving all four parieto-frontal nodes (`All`), movement driving the premotor and hand visual
feedback the parietal nodes (`Specific`), both factors driving the parietal nodes (`Parietal`). Codings: movement, hand
visual feedback and their interaction as inputs, with no driving input for the interaction (`factorial`), or MI, SV
and MV as inputs (`conditions`). The models with the suffix `KinVisM1` were fitted to the time series adjusted for
kinematics (`timeseries/*_desc-dcmKin_timeseries.tsv`), so that the differences in grip duration and reach curvature
between MV and MI cannot account for the modulations, and in them visual feedback can also modulate the
self-connection of M1. The models without suffix were fitted to the time series not adjusted for kinematics
(`timeseries/*_desc-dcm_timeseries.tsv`), without that modulation.

- `factorialAllKinVisM1/`: the model reported in the paper. `first-level/`: the DCM of each participant (`.mat`, with
  the parameter table `.tsv` and the model specification `.json`). `group/`: Parametric Empirical Bayes models with
  Bayesian model reduction and averaging (`*_peb.mat`, which contain the variables `GCM`, `PEB`, `BMR` and `BMA`) and
  the corresponding tables of the group parameters (`*_bmc.tsv`: Bayesian model average; `*_peb.tsv`: parameters of
  the PEB model), for the A, B and C matrices estimated together (`matricesABC`).
- `factorialSpecificKinVisM1/`, `factorialParietalKinVisM1/`, `conditionsAllKinVisM1/`, `conditionsSpecificKinVisM1/`,
  `conditionsParietalKinVisM1/`: the alternative models, with the DCM of each participant (`first-level/`), whose free
  energies enter the model comparison (Table 1).
- `factorialAll/`, `factorialSpecific/`, `factorialParietal/`, `conditionsAll/`, `conditionsSpecific/`,
  `conditionsParietal/`: the six models fitted to the time series not adjusted for kinematics, with the DCM of each
  participant (`first-level/`), for the model comparison of Supplementary Table 2.
- `factorialAllVisM1/`: the reported model fitted to the time series not adjusted for kinematics (Supplementary Note 1),
  with the same content as `factorialAllKinVisM1/`.

### `kinematics/` — trial-level behavioral data

`task-grasptracking_desc-kinematics_events.tsv`: one row per trial, with participant, run, trial number and
identifier, condition (`trial_type`: movement, visual feedback and grip type; the suffix `_err` marks errors), grip type
(`power`, `precision`), target position, onset and duration (s, as in the events files of the BIDS dataset), the trial
replayed in Stay Visible trials (`replicated_trial`), and the kinematic measures recorded with MOTUM: start, end and
duration of the reach and of the movement back (s from the trial onset); path length (m), average and peak velocity
(m/s), curvature index (path length divided by the straight-line distance between the endpoints) and maximum
deviation from the straight line (m) of the wrist, thumb and index finger, during the reach and during the movement
back; average, minimum and maximum aperture (m) between thumb and index finger and between wrist and index finger, and
the frame of minimum aperture. Kinematic measures are `n/a` for trials without movement.

### `code/` — analysis code

`dcmStatistics.m` (MATLAB, SPM25) recomputes with SPM functions, from the files of `dcm/`, the
statistics of the connectivity analysis reported in the paper (comparison of the six models of each set, Table 1 and
Supplementary Table 2; Bayesian contrasts between conditions and posterior correlations of the reported model, Results,
Methods and Supplementary Note 1). `dcmInputs.m` (MATLAB, SPM25) rebuilds with `spm_get_ons`, from the trial onsets and
the length of each run (`kinematics/`, `timeseries/runs.tsv`), the inputs of the reported model, and compares them with
those of its DCMs. See `code/README.md`.

## Software

fMRIPrep 25.0.0 for preprocessing; GLM and DCM estimation and all subsequent analyses with SPM25 (r25.01.02; DCM12.5)
in MATLAB 2025b. The models were specified through the MATLAB toolbox of the lab (matlab-bil-toolboxes), which calls the
functions of SPM without modifying them. Since commit 7962c37 (1 October 2026) the toolbox passes to `spm_get_ons` the
number of volumes of each run, and all the models of this repository were estimated after this change.

## Raw data

Raw and preprocessed image data are available upon request to the corresponding author (michelangelo.tani@uniroma1.it),
subject to a formal data-sharing agreement and to the approval of the requesting researcher's local ethics committee.

## License

The data and results in this repository are licensed under the Creative Commons Attribution-NonCommercial-NoDerivatives
4.0 International License (CC BY-NC-ND 4.0; see `LICENSE`); the code in `code/` under the MIT License (see
`code/LICENSE`). Please cite the paper when using these data or this code.
