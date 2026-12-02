function dcmInputs
% Inputs of the dynamic causal models, rebuilt with SPM (SPM25) from the trial onsets and the length of the runs.
% Run from anywhere (SPM25 on the MATLAB path): the paths are relative to the location of this file (code/).
%
% SPM specifies a DCM for task fMRI on a single session (spm_dcm_specify), so the four runs of each participant were
% concatenated. The runs differ in length, because the intervals between trials are random. The inputs were therefore
% built run by run, each run with its own number of volumes (spm_get_ons), and then concatenated like the time series.
% For each participant this function builds them in two ways and compares both with the inputs of the reported model
% (factorialAllKinVisM1, DCM.U.u):
% 1. run by run, as in the paper;
% 2. as a single session, with the onsets of each run shifted by the duration of the preceding runs, which is how runs
%    are concatenated in SPM (see spm_fmri_concatenate, whose second argument is the number of volumes of each run).
% The number of input bins (0.05 s) that differ from those of the reported model is printed: 0 in the first case. In the
% second case a few bins can differ, when an onset halfway between two bins is rounded the other way, or when a trial
% that the end of its run cuts short continues into the next run.
%
% Files: timeseries/runs.tsv (volumes of each run, and volumes removed at its start) and
% kinematics/task-grasptracking_desc-kinematics_events.tsv (onsets, from the first volume acquired in the run).

root   = fileparts(fileparts(mfilename('fullpath')));
runs   = spm_load(fullfile(root, 'timeseries', 'runs.tsv'));
trials = spm_load(fullfile(root, 'kinematics', 'task-grasptracking_desc-kinematics_events.tsv'));
TR     = 0.8;                                    % repetition time (s)
is     = @(condition) strncmp(trials.trial_type, condition, numel(condition));   % errors included ('_err')
MV     = is('move_visible');
MI     = is('move_invisible');
SV     = is('stay_visible');
name   = {'move', 'visible', 'interaction'};     % inputs of the model: movement, hand visual feedback, interaction
member = [MI | MV, SV | MV, MV];                 % trials that enter each input

fprintf('Input bins that differ from those of the reported model\n');
fprintf('participant   volumes of the runs     run by run   single session\n');
for i = unique(runs.participant)'
    n       = runs.volumes(runs.participant == i)';
    removed = runs.removed_volumes(runs.participant == i)';
    before  = [0, cumsum(n(1:end - 1))];         % volumes of the preceding runs
    [byRun, shifted] = deal(cell(numel(n), numel(name)));
    for r = 1:numel(n)
        for j = 1:numel(name)
            k             = trials.participant == i & trials.run == r & member(:, j);
            byRun{r, j}   = trials.onset(k) - TR * removed(r);
            shifted{r, j} = byRun{r, j} + TR * before(r);
        end
    end

    % 1. run by run
    u = cell(numel(n), 1);
    for r = 1:numel(n)
        u{r} = stimulusFunctions(byRun(r, :), name, n(r), TR);
    end
    u = cat(1, u{:});

    % 2. single session
    onsets = cell(1, numel(name));
    for j = 1:numel(name)
        onsets{j} = cat(1, shifted{:, j});
    end
    v = stimulusFunctions(onsets, name, sum(n), TR);

    % Inputs of the reported model
    S   = load(fullfile(root, 'dcm', 'factorialAllKinVisM1', 'first-level', ...
        sprintf('sub-%02d_task-grasptracking_space-fsLR_dcm.mat', i)), 'DCM');
    DCM = S.DCM;
    if iscell(DCM), DCM = DCM{1}; end            % the pipeline saves DCM as a 1x1 cell
    assert(isequal(DCM.U.name(:), name(:)) && DCM.v == sum(n), 'sub-%02d: inputs or volumes do not match.', i);
    fprintf('sub-%02d        %s   %10d   %14d\n', i, sprintf('%4d ', n), nnz(u ~= DCM.U.u), nnz(v ~= DCM.U.u));
end
end


function u = stimulusFunctions(onsets, name, nscan, TR)
% Boxcars of 2.5 s sampled in 16 bins per volume, built by SPM (volumes x 16 bins by inputs)
SPM.nscan     = nscan;
SPM.xBF.T     = 16;
SPM.xBF.dt    = TR / SPM.xBF.T;
SPM.xBF.UNITS = 'secs';
for j = 1:numel(name)
    SPM.Sess.U(j) = struct('name', {name(j)}, 'ons', onsets{j}, 'dur', repmat(2.5, size(onsets{j})), ...
        'orth', true, 'P', struct('name', 'none', 'h', 0));
end
U = spm_get_ons(SPM, 1);
u = [U.u];
u = u(33:end, :);                                % spm_get_ons adds 32 bins before the first volume
end
