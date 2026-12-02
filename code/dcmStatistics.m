function dcmStatistics
% Group-level DCM statistics reported in the paper, recomputed with SPM (SPM25) from the files of this repository.
% Run from anywhere (SPM25 on the MATLAB path): the paths are relative to the location of this file (code/).
% The main values are printed; the tables are written to code/results.
%
% The reported model (factorialAllKinVisM1) was estimated on time series from which the trial-wise kinematic
% covariates (grip duration, reach curvature) were regressed out; the same model space was also estimated on the time
% series not adjusted for kinematics (the six models without suffix, and factorialAllVisM1).
%
% All the statistics are Bayesian and are computed by SPM functions:
% 1. Model comparison (Table 1 and Supplementary Table 2). Free energies of the participant-level DCMs of the six
%    models (placement of the driving inputs x coding of the conditions) of each model space, fixed and random
%    effects: spm_dcm_bmc, which calls spm_BMS (expected frequencies, exceedance and protected exceedance
%    probabilities, Bayesian omnibus risk). Families of models with the same placement or the same coding:
%    spm_compare_families (random effects, equal family priors). Variance explained by each participant-level DCM:
%    spm_dcm_fmri_check.
% 2. Conditions (Results; Supplementary Note 1). For the reported model, estimated on time series adjusted and not
%    adjusted for kinematics: change in coupling in MI, SV and MV relative to baseline (SI), difference between MV and
%    MI, and interaction (MV - MI - SV), from the posterior density of the contrast c under the group-level model before
%    reduction, N(c'Ep, c'Cp c), as in the 'contrast of connections' option of spm_dcm_review: probability that the
%    contrast has the sign of its mean.
% 3. Driving inputs and modulations (Methods). Median across participants of the posterior correlation (spm_cov2corr
%    of the posterior covariance of each participant-level DCM, DCM.Cp) between the modulations of the
%    parietal-to-premotor connections of the reported model and the driving inputs of their target.
% Exceedance probabilities are estimated by sampling (spm_gamrnd, a compiled routine with its own random number
% generator), so they can differ in the third decimal between runs.
% SPM figures are not drawn (cmdline default).
%
% Regions (order of the DCM matrices): 1 aSPL ('SPL' in the DCMs), 2 aIPS, 3 PMv, 4 PMd, 5 M1.
% Inputs: 1 movement, 2 visual feedback, 3 interaction (factorial models, including the reported one); 1 MI, 2 SV,
% 3 MV (condition-wise models).
% B(target, source, input), C(region, input).

root        = fileparts(fileparts(mfilename('fullpath')));
out         = fullfile(root, 'code', 'results');
if ~exist(out, 'dir'), mkdir(out); end
selected    = 'factorialAllKinVisM1';                % reported model (time series adjusted for kinematics)
uncorrected = 'factorialAllVisM1';                   % the same model, time series not adjusted for kinematics
spaces      = {'adjusted',   {'factorialSpecificKinVisM1', 'factorialParietalKinVisM1', 'factorialAllKinVisM1', ...
                              'conditionsSpecificKinVisM1', 'conditionsParietalKinVisM1', 'conditionsAllKinVisM1'}
               'unadjusted', {'factorialSpecific', 'factorialParietal', 'factorialAll', ...
                              'conditionsSpecific', 'conditionsParietal', 'conditionsAll'}};
peb         = @(m, d) fullfile(root, 'dcm', m, 'group', sprintf('task-grasptracking_space-fsLR_desc-%s_peb.mat', d));
reg         = {'aSPL', 'aIPS', 'PMv', 'PMd', 'M1'};
cmdline     = spm_get_defaults('cmdline');
spm_get_defaults('cmdline', true);
restore     = onCleanup(@() spm_get_defaults('cmdline', cmdline));

%% 1. Model comparison, in each model space
for s = 1:size(spaces, 1)
    models = spaces{s, 2};
    fid = fopen(fullfile(out, sprintf('model_comparison_%s.tsv', spaces{s, 1})), 'w');
    fprintf('\n1. MODEL COMPARISON, time series %s for kinematics (spm_dcm_bmc, spm_BMS)\n', ...
        strrep(spaces{s, 1}, 'unadjusted', 'not adjusted'));
    [GCM, ve] = freeEnergies(root, models);
    [post, expr, xp, pxp, bor, F] = spm_dcm_bmc(GCM);
    [~, best] = max(F, [], 2);
    sF  = sum(F, 1);
    fprintf(fid, 'model\tsummed_F_minus_best\tparticipants_best\tfixed_effects_posterior\texpected_frequency\texceedance_probability\tprotected_exceedance_probability\tvariance_explained_median\tvariance_explained_min\tvariance_explained_max\n');
    for m = 1:numel(models)
        v = [median(ve(:, m)) min(ve(:, m)) max(ve(:, m))];
        fprintf(fid, '%s\t%.1f\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.1f\t%.1f\t%.1f\n', models{m}, sF(m) - max(sF), sum(best == m), post(m), expr(m), xp(m), pxp(m), v);
        fprintf('   %-27s summed F %8.1f   best in %2d   r = %.3f   xp = %.3f   pxp = %.3f   variance explained %.1f%% (%.1f-%.1f)\n', ...
            models{m}, sF(m) - max(sF), sum(best == m), expr(m), xp(m), pxp(m), v);
    end
    fprintf('   Bayesian omnibus risk %.3f\n', bor);
    fprintf(fid, 'Bayesian omnibus risk\t%.3f\n', bor);
    partitions = {'placement', [1 2 3 1 2 3], {'specific', 'parietal', 'full'}
                  'coding',    [1 1 1 2 2 2], {'factorial', 'condition-wise'}};
    fprintf(fid, '\npartition\tfamily\texpected_frequency\texceedance_probability\tparticipants_best\n');
    for p = 1:size(partitions, 1)
        family = struct('infer', 'RFX', 'partition', partitions{p, 2}, 'names', {partitions{p, 3}});
        family = spm_compare_families(F, family);
        for k = 1:numel(family.names)
            nb = sum(ismember(best, find(family.partition == k)));
            fprintf(fid, '%s\t%s\t%.3f\t%.3f\t%d\n', partitions{p, 1}, family.names{k}, family.exp_r(k), family.xp(k), nb);
            fprintf('   family %-9s %-14s r = %.3f   xp = %.3f   best model in %2d participants\n', partitions{p, 1}, family.names{k}, family.exp_r(k), family.xp(k), nb);
        end
    end
    k = [3 6];                                       % full placement: factorial and condition-wise coding
    [~, ~, ~, pxp2, bor2] = spm_dcm_bmc(GCM(:, k));
    d  = F(:, k(2)) - F(:, k(1));                    % log Bayes factor, condition-wise vs factorial coding
    sg = sign(sum(d));                               % coding favoured by the summed free energy
    ds = sort(sg * d, 'descend');
    coding = partitions{2, 3}{(sg > 0) + 1};
    fprintf('   full placement, factorial vs condition-wise coding: pxp %.3f vs %.3f, Bayesian omnibus risk %.3f\n', pxp2, bor2);
    fprintf('   log Bayes factor above 3: condition-wise coding in %d participants, factorial in %d\n', sum(d > 3), sum(d < -3));
    fprintf('   log Bayes factor (condition-wise - factorial): summed %.1f, median %.1f; summed %.1f without the three participants most in favour of the %s coding\n', ...
        sum(d), median(d), sg * sum(ds(4:end)), coding);
    fprintf(fid, '\nfull placement\tprotected_exceedance_probability\tparticipants_log_bayes_factor_above_3\n');
    fprintf(fid, '%s\t%.3f\t%d\n%s\t%.3f\t%d\nBayesian omnibus risk\t%.3f\n', models{k(1)}, pxp2(1), sum(d < -3), models{k(2)}, pxp2(2), sum(d > 3), bor2);
    fprintf(fid, 'log Bayes factor (condition-wise - factorial)\tsummed\tmedian\tsummed without the three participants most in favour of the %s coding\n\t%.1f\t%.1f\t%.1f\n', ...
        coding, sum(d), median(d), sg * sum(ds(4:end)));
    if strcmp(spaces{s, 1}, 'unadjusted')        % the visual modulation of the gain of M1, added to the selected model
        [G, v2] = freeEnergies(root, {uncorrected});
        G2 = [GCM(:, 3) G];
        [~, ~, ~, pxp3, bor3, F3] = spm_dcm_bmc(G2);
        d = F3(:, 2) - F3(:, 1);
        v = [median(v2) min(v2) max(v2)];
        fprintf('   %s vs %s: summed log Bayes factor %.1f, higher in %d participants, pxp %.3f vs %.3f, Bayesian omnibus risk %.3f; variance explained %.1f%% (%.1f-%.1f)\n', ...
            uncorrected, models{3}, sum(d), sum(d > 0), pxp3(2), pxp3(1), bor3, v);
        fprintf(fid, '\n%s vs %s\tsummed_log_bayes_factor\tparticipants_higher\tprotected_exceedance_probability\tBayesian_omnibus_risk\tvariance_explained_median\tvariance_explained_min\tvariance_explained_max\n', uncorrected, models{3});
        fprintf(fid, '\t%.1f\t%d\t%.3f\t%.3f\t%.1f\t%.1f\t%.1f\n', sum(d), sum(d > 0), pxp3(2), bor3, v);
    end
    fclose(fid);
end

%% 2. Reported model, time series adjusted and not adjusted for kinematics: contrasts between conditions
fc = fopen(fullfile(out, 'contrasts.tsv'), 'w');
fprintf(fc, 'model\tconnection\tcontrast\tvalue\tposterior_probability\n');
rows = {'aSPL', 'PMd'; 'aIPS', 'PMv'; 'PMd', 'aSPL'; 'PMv', 'aIPS'; 'aSPL', 'aSPL'; 'aIPS', 'aIPS'; ...
        'PMd', 'PMd'; 'PMv', 'PMv'; 'M1', 'M1'; 'PMd', 'M1'; 'PMv', 'M1'};
cons = {'MI', [1 1]; 'SV', [1 2]; 'MV', [1 1; 1 2; 1 3]; 'MV-MI', [1 2; 1 3]; 'MV-MI-SV', [1 3]};   % factorial coding
for m = {selected, uncorrected}
    S  = load(peb(m{1}, 'matricesABC'), 'PEB');
    np = numel(S.PEB.Pnames);
    qE = full(spm_vec(S.PEB.Ep));
    qC = full(S.PEB.Cp);
    B  = @(from, to, k) find(strcmp(S.PEB.Pnames, sprintf('B(%d,%d,%d)', find(strcmp(reg, to)), find(strcmp(reg, from)), k)));
    fprintf('\n2. CONDITIONS, %s: change in coupling relative to SI and differences (Bayesian contrasts, as in spm_dcm_review)\n', m{1});
    for r = 1:size(rows, 1)
        for c = 1:size(cons, 1)
            w = zeros(np, 1);
            for t = 1:size(cons{c, 2}, 1)
                i = B(rows{r, 1}, rows{r, 2}, cons{c, 2}(t, 2));
                w(i) = w(i) + cons{c, 2}(t, 1);
            end
            if ~any(w), continue, end
            Ec = w' * qE;                                              % posterior density of the contrast: N(Ec, Vc)
            Vc = w' * qC * w;
            PP = 1 - spm_Ncdf(0, Ec, Vc);                              % P(contrast > 0), as in spm_dcm_review
            if Ec < 0, PP = 1 - PP; end                                % probability of the sign of the mean
            fprintf(fc, '%s\t%s->%s\t%s\t%.4f\t%.4f\n', m{1}, rows{r, 1}, rows{r, 2}, cons{c, 1}, Ec, PP);
            fprintf('   %4s -> %-4s %-9s %7.3f   P = %.3f\n', rows{r, 1}, rows{r, 2}, cons{c, 1}, Ec, PP);
        end
    end
end
fclose(fc);

%% 3. Reported model: posterior correlations between the driving inputs and the modulations of the same node
% B(target, source, input) of the parietal-to-premotor connections (aSPL->PMd: B(4,1,k); aIPS->PMv: B(3,2,k)) and
% C(target, input) of the driving inputs of their target; the interaction has no driving input of its own
f     = dir(fullfile(root, 'dcm', selected, 'first-level', 'sub-*_dcm.mat'));
pairs = {'aSPL->PMd', 1, 1, 'B(4,1,1)', 'C(4,1)'; 'aSPL->PMd', 2, 2, 'B(4,1,2)', 'C(4,2)'
         'aIPS->PMv', 1, 1, 'B(3,2,1)', 'C(3,1)'; 'aIPS->PMv', 2, 2, 'B(3,2,2)', 'C(3,2)'
         'aSPL->PMd', 3, 1, 'B(4,1,3)', 'C(4,1)'; 'aSPL->PMd', 3, 2, 'B(4,1,3)', 'C(4,2)'
         'aIPS->PMv', 3, 1, 'B(3,2,3)', 'C(3,1)'; 'aIPS->PMv', 3, 2, 'B(3,2,3)', 'C(3,2)'};
r     = zeros(numel(f), size(pairs, 1));
for i = 1:numel(f)
    DCM = loadDCM(fullfile(f(i).folder, f(i).name));
    R   = spm_cov2corr(full(DCM.Cp));
    for p = 1:size(pairs, 1)
        r(i, p) = R(spm_fieldindices(DCM.Ep, pairs{p, 4}), spm_fieldindices(DCM.Ep, pairs{p, 5}));
    end
end
inputs = DCM.U.name;
fid = fopen(fullfile(out, 'posterior_correlations.tsv'), 'w');
fprintf(fid, 'connection\tmodulating_input\tdriving_input_of_target\tmedian_r\tmin_r\tmax_r\n');
fprintf('\n3. POSTERIOR CORRELATION between modulation and driving input of the target node, %s (median across participants)\n', selected);
for p = 1:size(pairs, 1)
    v = [median(r(:, p)) min(r(:, p)) max(r(:, p))];
    fprintf(fid, '%s\t%s\t%s\t%.3f\t%.3f\t%.3f\n', pairs{p, 1}, inputs{pairs{p, 2}}, inputs{pairs{p, 3}}, v);
    fprintf('   %-10s modulation by %-12s driving input of %-8s r = %5.2f (%5.2f to %5.2f)\n', pairs{p, 1}, ...
        inputs{pairs{p, 2}}, inputs{pairs{p, 3}}, v);
end
fclose(fid);
fprintf('\nTables written to %s\n', out);
end


function [GCM, ve] = freeEnergies(root, models)
% participants x models cell array of structures with the free energy of each participant-level DCM (spm_dcm_bmc),
% and percentage of variance explained by each DCM (spm_dcm_fmri_check, without graphics)
first = @(m) dir(fullfile(root, 'dcm', m, 'first-level', 'sub-*_dcm.mat'));
f0  = first(models{1});
GCM = cell(numel(f0), numel(models));
ve  = zeros(numel(f0), numel(models));
for m = 1:numel(models)
    f = first(models{m});
    assert(isequal({f.name}, {f0.name}), 'The models do not have the same participants.');
    for i = 1:numel(f)
        DCM = loadDCM(fullfile(f(i).folder, f(i).name));
        GCM{i, m} = struct('F', DCM.F);
        DCM = spm_dcm_fmri_check(DCM, true);
        ve(i, m) = DCM.diagnostics(1);
    end
end
end


function DCM = loadDCM(file)
S   = load(file, 'DCM');
DCM = S.DCM;
if iscell(DCM), DCM = DCM{1}; end                % the pipeline saves DCM as a 1x1 cell
end

