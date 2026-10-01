%% =========================================================================
%  IV (Iris Volume) Incremental Predictive Value Analysis for PACD
%  Main analysis script
%
%  WORKFLOW:
%    1. Edit the CONFIG section below (file path, column-name mapping,
%       diagnosis-label mapping). Leave everything else untouched on
%       first run.
%    2. Run this script (F5, or "Run" button, or type main_analysis in
%       the Command Window while your current folder is this project
%       folder). On the FIRST run, if CONFIG is incomplete, the script
%       will print your file's actual column names / diagnosis values
%       and then STOP -- use that printout to finish the CONFIG section.
%    3. Once CONFIG is complete, the script runs the full analysis:
%       Table 1, Model 1 (baseline) vs Model 2 (+IV), DeLong test,
%       bootstrap optimism-corrected AUC, NRI/IDI with bootstrap CI,
%       sensitivity analysis excluding PAC/PACG, ordinal regression on
%       3-level disease stage, ROC + bootstrap-distribution figures.
%       All numeric results are saved as .csv files and all figures as
%       .png files in the `results/` subfolder, and a full summary is
%       printed to the Command Window.
%
%  This MATLAB implementation is the independent cross-check of the primary
%  Python pipeline (Code/pipeline/run_all.py). It reads the de-identified
%  dataset through a relative path.
%
%  REQUIREMENTS: MATLAB Statistics and Machine Learning Toolbox
%  (uses fitglm, mnrfit, ttest2, chi2cdf/fishertest, perfcurve, prctile).
% =========================================================================

clear; clc; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));

%% ------------------------- CONFIG: EDIT THIS SECTION ----------------------
cfg = struct();

% Full path to your data file. Use forward slashes even on Windows, e.g.
% 'C:/Users/yourname/Documents/keep_eye.csv'
cfg.csv_path = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Data', 'deidentified', 'pacd_iv_analysis_dataset.csv');  % de-identified dataset, relative path

% Map each analysis variable to the EXACT column name in your CSV.
% Run the script once with placeholders left as 'EDIT_ME' to see the
% real column list printed to the Command Window, then fill these in.
cfg.col.IV        = 'IV_mm3';   % iris volume (mm^3)
cfg.col.AD        = 'AD_mm';      % anterior chamber depth (mm)
cfg.col.LT        = 'LT_mm';    % lens thickness (mm)
cfg.col.AL        = 'AL_mm';         % axial length (mm)
cfg.col.PD        = 'PD_mm';        % pupil diameter (mm)
cfg.col.Age       = 'age_years';          % age (years)
cfg.col.Sex       = 'sex';          % sex/gender (will be recoded to 0/1 below)
cfg.col.diagnosis = 'group3';        % the categorical diagnosis / group column (1=NPACS, 2=PACS, 3=PAC/PACG)

% How raw values of the Sex column map to 0/1. Edit after checking the
% Step-0 printout of unique values (e.g. if raw values are 'M'/'F', set
% cfg.sex_male_label = 'M';  cfg.sex_female_label = 'F';)
cfg.sex_male_label   = 'male';
cfg.sex_female_label = 'female';
% Male coded as 1, female as 0 (standard convention; flip cfg.sex_code_male
% below if your downstream interpretation needs the opposite).
cfg.sex_code_male = 1;
cfg.sex_code_female = 0;

% How raw values of the diagnosis column map to the three disease-stage
% groups. List EVERY raw string/number that belongs to each group (check
% against the Step-0 printout of unique diagnosis values). Comparison is
% case-insensitive and whitespace-trimmed.
cfg.labels.NPACS    = {'1'};   % group3 = 1
cfg.labels.PACS     = {'2'};   % group3 = 2
cfg.labels.PAC_PACG = {'3'};   % group3 = 3 (PAC + PACG combined)

% Analysis settings (safe to leave as-is)
cfg.nboot       = 1000;
cfg.seed        = 2026;
cfg.results_dir = fullfile(fileparts(mfilename('fullpath')), 'results');
%% ---------------------------------------------------------------------

if ~exist(cfg.results_dir, 'dir'), mkdir(cfg.results_dir); end
diary(fullfile(cfg.results_dir, 'console_log.txt'));
fprintf('Run started: %s\n\n', datestr(now));

%% ===================== STEP 0: load data + config check ===================
fprintf('=== STEP 0: Loading data and checking CONFIG ===\n');
if ~isfile(cfg.csv_path)
    error('main_analysis:fileNotFound', ...
        'Cannot find file at cfg.csv_path = "%s". Edit the CONFIG section.', cfg.csv_path);
end

T_raw = readtable(cfg.csv_path, 'VariableNamingRule', 'preserve', 'TextType', 'string');
fprintf('Loaded %d rows, %d columns from: %s\n\n', height(T_raw), width(T_raw), 'Data/deidentified/pacd_iv_analysis_dataset.csv');
% --- Pre-analysis data-quality exclusions (see data dictionary) ---
dq = string(T_raw.data_quality_exclusion); dq(ismissing(dq)) = "";
n_quality_excluded = sum(strlength(strtrim(dq)) > 0);
T_raw = T_raw(strlength(strtrim(dq)) == 0, :);
fprintf('Excluded %d rows for data-quality reasons; %d rows remain.\n\n', n_quality_excluded, height(T_raw));
fprintf('Column names found in this file:\n');
disp(T_raw.Properties.VariableNames');

col_fields = fieldnames(cfg.col);
incomplete_cols = col_fields(structfun(@(x) isequal(x,'EDIT_ME'), cfg.col));
if ~isempty(incomplete_cols)
    fprintf(['\n*** CONFIG NOT YET COMPLETE ***\n', ...
        'The following cfg.col.* fields still say ''EDIT_ME'':\n']);
    fprintf('  %s\n', incomplete_cols{:});
    fprintf(['Compare the column list above to your CSV, fill in the\n', ...
        'CONFIG section at the top of main_analysis.m, and re-run.\n']);
    diary off;
    return;
end

missing_cols = col_fields(~ismember(struct2cell(cfg.col), T_raw.Properties.VariableNames));
if ~isempty(missing_cols)
    error('main_analysis:columnNotFound', ...
        ['The following configured column names were not found in the CSV:\n  %s\n', ...
         'Check spelling/capitalization against the column list printed above.'], ...
         strjoin(cellfun(@(f) sprintf('%s -> "%s"', f, cfg.col.(f)), missing_cols, 'UniformOutput', false), ', '));
end

fprintf('\nUnique values found in diagnosis column "%s":\n', cfg.col.diagnosis);
diag_raw = T_raw.(cfg.col.diagnosis);
disp(unique(diag_raw));

fprintf('\nUnique values found in sex column "%s":\n', cfg.col.Sex);
disp(unique(T_raw.(cfg.col.Sex)));

if isequal(cfg.labels.NPACS,{'EDIT_ME'}) || isequal(cfg.labels.PACS,{'EDIT_ME'}) || isequal(cfg.labels.PAC_PACG,{'EDIT_ME'})
    fprintf(['\n*** CONFIG NOT YET COMPLETE ***\n', ...
        'cfg.labels.NPACS / PACS / PAC_PACG still contain the placeholder ''EDIT_ME''.\n', ...
        'Compare the unique diagnosis values above to the CONFIG section, fill\n', ...
        'in every raw label that belongs to each group, and re-run.\n']);
    diary off;
    return;
end
if isequal(cfg.sex_male_label,'EDIT_ME') || isequal(cfg.sex_female_label,'EDIT_ME')
    fprintf(['\n*** CONFIG NOT YET COMPLETE ***\n', ...
        'cfg.sex_male_label / cfg.sex_female_label still say ''EDIT_ME''.\n', ...
        'Fill these in based on the sex column values printed above, and re-run.\n']);
    diary off;
    return;
end

fprintf('\nCONFIG looks complete. Proceeding with analysis.\n\n');

%% ===================== STEP 1: build analysis table ========================
fprintf('=== STEP 1: Deriving outcome variables and cleaning data ===\n');

n0 = height(T_raw);

T = table();
T.IV  = double(T_raw.(cfg.col.IV));
T.AD  = double(T_raw.(cfg.col.AD));
T.LT  = double(T_raw.(cfg.col.LT));
T.AL  = double(T_raw.(cfg.col.AL));
T.PD  = double(T_raw.(cfg.col.PD));
T.Age = double(T_raw.(cfg.col.Age));

% --- Sex recoding ---
% Recode to cfg.sex_code_male / cfg.sex_code_female (default 1/0)
% regardless of whether the raw column is string or numeric.
sex_raw = T_raw.(cfg.col.Sex);
sex_str = string(sex_raw);   % works for both cellstr/string and numeric
T.Sex = nan(n0,1);
T.Sex(strcmpi(strtrim(sex_str), strtrim(string(cfg.sex_male_label))))   = cfg.sex_code_male;
T.Sex(strcmpi(strtrim(sex_str), strtrim(string(cfg.sex_female_label)))) = cfg.sex_code_female;

% --- Diagnosis / outcome recoding ---
diag_str = string(diag_raw);
diag_str_norm = lower(strtrim(diag_str));

is_npacs    = ismember(diag_str_norm, lower(strtrim(string(cfg.labels.NPACS))));
is_pacs     = ismember(diag_str_norm, lower(strtrim(string(cfg.labels.PACS))));
is_pac_pacg = ismember(diag_str_norm, lower(strtrim(string(cfg.labels.PAC_PACG))));

unmatched = ~(is_npacs | is_pacs | is_pac_pacg);
if any(unmatched)
    fprintf('WARNING: %d rows have a diagnosis value that did not match any configured label.\n', sum(unmatched));
    fprintf('Unmatched raw values (unique): \n');
    disp(unique(diag_str(unmatched)));
    fprintf('These rows will be excluded. If this is unexpected, fix cfg.labels.* above.\n\n');
end

% Binary outcome: PACD = 0 for NPACS, 1 for PACS+PAC/PACG combined
T.PACD = nan(n0,1);
T.PACD(is_npacs) = 0;
T.PACD(is_pacs | is_pac_pacg) = 1;

% 3-level ordinal outcome for the supplementary analysis:
% 1 = NPACS (least severe), 2 = PACS, 3 = PAC/PACG combined (most severe)
T.group3 = nan(n0,1);
T.group3(is_npacs) = 1;
T.group3(is_pacs) = 2;
T.group3(is_pac_pacg) = 3;

% Flag for sensitivity analysis (rows belonging to PAC/PACG, to exclude)
T.is_PAC_PACG = is_pac_pacg;

% --- Listwise deletion on any missing value in required variables ---
required_vars = {'IV','AD','LT','AL','PD','Age','Sex','PACD'};
miss_mask = false(n0,1);
for i = 1:numel(required_vars)
    miss_mask = miss_mask | isnan(T.(required_vars{i}));
end
n_excluded = sum(miss_mask);
T = T(~miss_mask, :);

fprintf('Total rows loaded:        %d\n', n0);
fprintf('Excluded (missing data):  %d\n', n_excluded);
fprintf('Analysis sample size:     %d\n', height(T));
fprintf('Outcome distribution: PACD=0 (NPACS) n=%d, PACD=1 (PACS+PAC/PACG) n=%d\n', ...
    sum(T.PACD==0), sum(T.PACD==1));
fprintf('  of which PACS n=%d, PAC/PACG n=%d\n\n', sum(T.group3==2), sum(T.group3==3));

%% ===================== STEP 2: standardize continuous predictors ==========
fprintf('=== STEP 2: Standardizing continuous predictors (z-scores) ===\n');
cont_vars = {'IV','AD','LT','AL','PD','Age'};
for i = 1:numel(cont_vars)
    v = cont_vars{i};
    mu = mean(T.(v)); sd = std(T.(v));
    T.([v '_z']) = (T.(v) - mu) / sd;
    fprintf('  %s: mean=%.3f, SD=%.3f\n', v, mu, sd);
end
fprintf('\n');

%% ===================== STEP 3: Table 1 baseline characteristics ===========
fprintf('=== STEP 3: Baseline characteristics (Table 1) ===\n');
table1 = make_table1(T, {'IV','AD','LT','AL','PD','Age','Sex'}, 'PACD');
disp(table1);
writetable(table1, fullfile(cfg.results_dir, 'table1_baseline_characteristics.csv'));

%% ===================== STEP 4: Model 1 (baseline) vs Model 2 (+IV) ========
fprintf('\n=== STEP 4: Fitting baseline (Model 1) and augmented (Model 2) models ===\n');
formula1 = 'PACD ~ AD_z + LT_z + AL_z + PD_z + Age_z + Sex';
formula2 = 'PACD ~ AD_z + LT_z + AL_z + PD_z + Age_z + Sex + IV_z';

mdl1 = fitglm(T, formula1, 'Distribution', 'binomial', 'Link', 'logit');
mdl2 = fitglm(T, formula2, 'Distribution', 'binomial', 'Link', 'logit');

fprintf('\n--- Model 1 (baseline) ---\n');
disp(mdl1.Coefficients);
fprintf('\n--- Model 2 (baseline + IV) ---\n');
disp(mdl2.Coefficients);

writetable(mdl1.Coefficients, fullfile(cfg.results_dir, 'model1_coefficients.csv'), 'WriteRowNames', true);
writetable(mdl2.Coefficients, fullfile(cfg.results_dir, 'model2_coefficients.csv'), 'WriteRowNames', true);

p1 = predict(mdl1, T);
p2 = predict(mdl2, T);

% Cross-check: our manual AUC vs MATLAB's built-in perfcurve, should match closely
[~,~,~,auc1_perfcurve] = perfcurve(T.PACD, p1, 1);
[~,~,~,auc2_perfcurve] = perfcurve(T.PACD, p2, 1);

%% ===================== STEP 5: DeLong test =================================
fprintf('\n=== STEP 5: DeLong test comparing Model 1 vs Model 2 AUC ===\n');
dl = delong_roc_test(T.PACD, p1, p2);
% delong_roc_test returns auc1-auc2 = Model1-Model2; flip to Model2-Model1
% to match the bootstrap convention (delta = Model2 - Model1).
dl.auc_diff = -dl.auc_diff;
dl.z        = -dl.z;
dl.ci95     = -fliplr(dl.ci95);
% --- QC sanity check (added after manuscript review) -----------------------
% dl.auc_diff must now equal Model2-Model1 in both sign and magnitude; verify
% this directly against the two independently reported AUCs so a stale build
% or a reintroduced sign error can never again silently propagate into the
% console log / CSV output without raising an error.
expected_sign = sign(dl.auc2 - dl.auc1);
if expected_sign ~= 0 && sign(dl.auc_diff) ~= expected_sign
    error('main_analysis:deltaAUCSignMismatch', ...
        ['Sign of dl.auc_diff (%.6f) does not match sign of AUC2-AUC1 ', ...
         '(%.6f - %.6f = %.6f). Do not trust downstream DeLong output -- ', ...
         'investigate before proceeding.'], dl.auc_diff, dl.auc2, dl.auc1, dl.auc2-dl.auc1);
end
% ----------------------------------------------------------------------------
fprintf('AUC Model 1 (baseline)     = %.4f  (perfcurve cross-check: %.4f)\n', dl.auc1, auc1_perfcurve);
fprintf('AUC Model 2 (baseline+IV)  = %.4f  (perfcurve cross-check: %.4f)\n', dl.auc2, auc2_perfcurve);
if abs(dl.auc1-auc1_perfcurve)>1e-6 || abs(dl.auc2-auc2_perfcurve)>1e-6
    warning('AUC cross-check mismatch between manual DeLong computation and perfcurve -- investigate before trusting results.');
end
fprintf('Delta AUC (Model2 - Model1) = %.4f\n', dl.auc_diff);
fprintf('DeLong Z = %.3f, p = %.4f\n', dl.z, dl.p);
fprintf('95%% CI (normal approx) for delta-AUC: [%.4f, %.4f]\n', dl.ci95(1), dl.ci95(2));

%% ===================== STEP 6: Bootstrap optimism-corrected AUC ============
fprintf('\n=== STEP 6: Bootstrap internal validation of delta-AUC (%d resamples) ===\n', cfg.nboot);
boot_auc = bootstrap_optimism_auc(T, formula1, formula2, 'PACD', cfg.nboot, cfg.seed);
fprintf('Apparent delta-AUC:            %.4f\n', boot_auc.delta_auc_apparent);
fprintf('Percentile bootstrap 95%% CI:   [%.4f, %.4f]\n', boot_auc.delta_auc_boot_ci(1), boot_auc.delta_auc_boot_ci(2));
fprintf('Mean bootstrap optimism:       %.4f\n', boot_auc.optimism_mean);
fprintf('Optimism-corrected delta-AUC:  %.4f\n', boot_auc.delta_auc_corrected);

%% ===================== STEP 7: NRI / IDI ====================================
fprintf('\n=== STEP 7: NRI and IDI with bootstrap 95%% CI ===\n');
nri_idi_boot = bootstrap_nri_idi(T, formula1, formula2, 'PACD', cfg.nboot, cfg.seed);
fprintf('Continuous NRI: %.4f, 95%% CI [%.4f, %.4f]\n', nri_idi_boot.nri_point, nri_idi_boot.nri_ci(1), nri_idi_boot.nri_ci(2));
fprintf('  Events    component (up-down among cases):    %.4f\n', nri_idi_boot.point_detail.nri_events_component);
fprintf('  Nonevents component (down-up among controls): %.4f\n', nri_idi_boot.point_detail.nri_nonevents_component);
fprintf('IDI: %.5f, 95%% CI [%.5f, %.5f]\n', nri_idi_boot.idi_point, nri_idi_boot.idi_ci(1), nri_idi_boot.idi_ci(2));

%% ===================== STEP 8: Sensitivity analysis (exclude PAC/PACG) ====
fprintf('\n=== STEP 8: Sensitivity analysis excluding PAC/PACG (NPACS vs PACS only) ===\n');
T_sens = T(~T.is_PAC_PACG, :);
fprintf('Sensitivity sample: n=%d (NPACS=%d, PACS=%d)\n', height(T_sens), sum(T_sens.PACD==0), sum(T_sens.PACD==1));

mdl1_sens = fitglm(T_sens, formula1, 'Distribution', 'binomial', 'Link', 'logit');
mdl2_sens = fitglm(T_sens, formula2, 'Distribution', 'binomial', 'Link', 'logit');
p1_sens = predict(mdl1_sens, T_sens);
p2_sens = predict(mdl2_sens, T_sens);
dl_sens = delong_roc_test(T_sens.PACD, p1_sens, p2_sens);
% flip to Model2 - Model1 (same as main analysis)
dl_sens.auc_diff = -dl_sens.auc_diff;
dl_sens.z        = -dl_sens.z;
dl_sens.ci95     = -fliplr(dl_sens.ci95);
% --- QC sanity check (same rationale as Step 5) ------------------------
expected_sign_sens = sign(dl_sens.auc2 - dl_sens.auc1);
if expected_sign_sens ~= 0 && sign(dl_sens.auc_diff) ~= expected_sign_sens
    error('main_analysis:deltaAUCSignMismatchSensitivity', ...
        ['Sign of dl_sens.auc_diff (%.6f) does not match sign of AUC2-AUC1 ', ...
         '(%.6f - %.6f = %.6f). Investigate before proceeding.'], ...
         dl_sens.auc_diff, dl_sens.auc2, dl_sens.auc1, dl_sens.auc2-dl_sens.auc1);
end
% -------------------------------------------------------------------------
fprintf('Sensitivity AUC Model 1: %.4f, Model 2: %.4f, delta-AUC: %.4f\n', dl_sens.auc1, dl_sens.auc2, dl_sens.auc_diff);
fprintf('Sensitivity DeLong Z=%.3f, p=%.4f\n', dl_sens.z, dl_sens.p);

%% ===================== STEP 9: Ordinal regression on 3-level severity =====
fprintf('\n=== STEP 9: Proportional-odds ordinal regression (NPACS<PACS<PAC/PACG) ===\n');
ord_predictors = {'IV_z','AD_z','LT_z','AL_z','PD_z','Age_z','Sex'};
ord_result = ordinal_regression_group3(T, ord_predictors, 'group3', 'AD_z', -1);
disp(ord_result.table);
writetable(ord_result.table, fullfile(cfg.results_dir, 'ordinal_regression_group3.csv'));

%% ===================== STEP 10: Figures =====================================
fprintf('\n=== STEP 10: Generating figures ===\n');

% --- ROC curves ---
[X1,Y1,~,~] = perfcurve(T.PACD, p1, 1);
[X2,Y2,~,~] = perfcurve(T.PACD, p2, 1);
fig1 = figure('Visible','off');
plot(X1,Y1,'LineWidth',1.8); hold on;
plot(X2,Y2,'LineWidth',1.8);
plot([0 1],[0 1],'k--');
xlabel('1 - Specificity'); ylabel('Sensitivity');
legend(sprintf('Model 1 (baseline), AUC=%.3f', dl.auc1), ...
       sprintf('Model 2 (+IV), AUC=%.3f', dl.auc2), ...
       'Location','southeast');
title('ROC curves: baseline vs baseline+IV');
grid on;
saveas(fig1, fullfile(cfg.results_dir, 'fig_roc_comparison.png'));
close(fig1);

% --- Bootstrap delta-AUC distribution ---
fig2 = figure('Visible','off');
histogram(boot_auc.boot_deltas, 40);
hold on;
xline(0, 'k--', 'LineWidth', 1.2);
xline(boot_auc.delta_auc_boot_ci(1), 'r--', 'LineWidth', 1.2);
xline(boot_auc.delta_auc_boot_ci(2), 'r--', 'LineWidth', 1.2);
xlabel('Bootstrap apparent \Delta AUC (Model 2 - Model 1)');
ylabel('Frequency');
title(sprintf('Bootstrap distribution of \\Delta AUC (n=%d resamples)', boot_auc.n_valid_boot));
saveas(fig2, fullfile(cfg.results_dir, 'fig_bootstrap_delta_auc.png'));
close(fig2);

fprintf('Figures saved to the results/ folder\n');

%% ===================== STEP 11: Save consolidated summary ==================
fprintf('\n=== STEP 11: Writing consolidated summary table ===\n');
Summary_Item = { ...
    'N analyzed'; 'N excluded (missing data)'; ...
    'AUC Model 1 (baseline)'; 'AUC Model 2 (+IV)'; 'Delta AUC (apparent)'; ...
    'DeLong Z'; 'DeLong p-value'; ...
    'Bootstrap 95% CI delta-AUC lower'; 'Bootstrap 95% CI delta-AUC upper'; ...
    'Optimism-corrected delta-AUC'; ...
    'NRI (continuous)'; 'NRI 95% CI lower'; 'NRI 95% CI upper'; ...
    'IDI'; 'IDI 95% CI lower'; 'IDI 95% CI upper'; ...
    'Sensitivity (excl. PAC/PACG) delta-AUC'; 'Sensitivity DeLong p-value'};
Summary_Value = [ ...
    height(T); n_excluded; ...
    dl.auc1; dl.auc2; dl.auc_diff; ...
    dl.z; dl.p; ...
    boot_auc.delta_auc_boot_ci(1); boot_auc.delta_auc_boot_ci(2); ...
    boot_auc.delta_auc_corrected; ...
    nri_idi_boot.nri_point; nri_idi_boot.nri_ci(1); nri_idi_boot.nri_ci(2); ...
    nri_idi_boot.idi_point; nri_idi_boot.idi_ci(1); nri_idi_boot.idi_ci(2); ...
    dl_sens.auc_diff; dl_sens.p];
summary_tbl = table(Summary_Item, Summary_Value);
disp(summary_tbl);
writetable(summary_tbl, fullfile(cfg.results_dir, 'summary_all_results.csv'));

fprintf('\n=== DONE. All results saved to the results/ folder ===\n');
fprintf('Run finished: %s\n', datestr(now));
diary off;
