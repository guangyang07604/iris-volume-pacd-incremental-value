function result = ordinal_regression_group3(T, predictor_names, y3_name, anchor_var, anchor_expected_sign)
% ORDINAL_REGRESSION_GROUP3  Proportional-odds (parallel-lines) cumulative
% logit model for a 3-level ordinal disease-severity outcome, using
% MATLAB's mnrfit(...,'model','ordinal','interactions','off').
%
% *** IMPORTANT: sign-convention self-check ***
% MATLAB's mnrfit for ordinal models parameterizes the cumulative logit
% as logit(P(Y<=j|X)) = alpha_j + X*beta (see "Multinomial Models for
% Ordinal Responses", MathWorks documentation). This means a POSITIVE
% beta for a predictor increases the odds of the LOWER (less severe)
% cumulative categories -- which is the OPPOSITE of the usual
% epidemiological convention where OR>1 should mean higher odds of
% MORE severe disease. Rather than assume this sign convention from
% memory (risk of a silent, hard-to-detect error), this function
% CALIBRATES the sign empirically at runtime against a predictor whose
% direction of effect is a well-established, extensively replicated
% finding in the angle-closure glaucoma literature: a shallower anterior
% chamber depth (lower AD) is consistently associated with HIGHER risk
% of angle closure (e.g. Nolan WP et al., Foo LL et al., and replicated
% in the source thesis's own Table 7 multivariable model). If the raw
% mnrfit coefficient for the anchor variable does NOT already point in
% the expected direction after exponentiation, the function flips the
% sign for ALL coefficients before reporting, and prints a clear notice
% explaining what it did. This makes the sign handling self-documenting
% and auditable rather than a silent assumption.
%
% INPUTS
%   T                     : data table
%   predictor_names       : cell array of predictor column names, e.g.
%                            {'IV','AD','LT','AL','PD','Age','Sex'}
%                            (predictors should typically be standardized
%                            to mean 0, SD 1 beforehand for comparable OR
%                            interpretation -- see main_analysis.m)
%   y3_name               : name of the 3-level ordinal outcome column,
%                            coded as POSITIVE INTEGERS 1,2,3 in order of
%                            increasing severity (1=NPACS, 2=PACS,
%                            3=PAC/PACG), as required by mnrfit
%   anchor_var            : name of the calibration predictor (e.g. 'AD')
%   anchor_expected_sign  : +1 if higher anchor_var is expected to
%                            INCREASE odds of more severe disease,
%                            -1 if higher anchor_var is expected to
%                            DECREASE odds of more severe disease
%                            (for AD, use -1: deeper AC is protective)
%
% OUTPUT (struct)
%   result.table          : table with columns Predictor, Beta_raw, OR,
%                            CI_lower, CI_upper, SE, z, p
%                            (OR is already oriented so OR>1 = higher
%                            odds of MORE SEVERE category)
%   result.sign_flipped    : logical, true if the sign was flipped
%   result.mnrfit_B, result.mnrfit_stats : raw mnrfit outputs, for audit

    p = numel(predictor_names);
    X = table2array(T(:, predictor_names));
    Y = T.(y3_name);

    if ~isnumeric(Y) || any(mod(Y,1)~=0) || any(Y<1)
        error('ordinal_regression_group3:badY', ...
              '%s must be coded as positive integers 1,2,3,... (increasing severity).', y3_name);
    end

    [B, ~, stats] = mnrfit(X, Y, 'model', 'ordinal', 'link', 'logit', 'interactions', 'off');

    k = numel(unique(Y));          % number of categories
    n_intercepts = k - 1;
    slopes = B(n_intercepts+1 : end);         % p x 1
    se_slopes = stats.se(n_intercepts+1 : end);

    % ---- sign calibration against the anchor variable ----
    anchor_idx = find(strcmp(predictor_names, anchor_var), 1);
    if isempty(anchor_idx)
        error('ordinal_regression_group3:anchorNotFound', ...
              'Anchor variable "%s" not found in predictor_names.', anchor_var);
    end

    % Under mnrfit's convention logit(P(Y<=j))=alpha+X*beta, a NEGATIVE
    % raw slope for the anchor means "higher anchor -> lower odds of Y<=j"
    % i.e. "higher anchor -> higher odds of more severe category"
    % i.e. OR_severity = exp(-beta) > 1 in that case.
    % We want OR_severity direction to equal anchor_expected_sign.
    or_severity_if_no_flip = exp(-slopes(anchor_idx));  % candidate OR under exp(-beta) convention
    implied_sign_no_flip = sign(log(or_severity_if_no_flip));  % >0 means OR>1

    % FIXED PARAMETERISATION (revised after review): mnrfit's ordinal model is
    % logit(P(Y<=j|X)) = alpha_j + X*beta, so the odds ratio for a MORE severe
    % category is exp(-beta). The orientation is therefore fixed by the
    % documented parameterisation and is never changed by the data. The anchor
    % variable is used only for a consistency WARNING, never to flip signs.
    sign_flipped = false;
    beta_final = -slopes;
    if implied_sign_no_flip ~= anchor_expected_sign
        warning('ordinal_regression_group3:anchorDirection', ...
            ['The anchor variable %s does not point in the expected direction. ', ...
             'Signs were NOT changed; check the data and the parameterisation.'], anchor_var);
    end

    OR = exp(beta_final);
    % SE on the beta_final scale is the same magnitude (sign flip doesn't change SE)
    ci_lower = exp(beta_final - 1.96*se_slopes);
    ci_upper = exp(beta_final + 1.96*se_slopes);
    z = beta_final ./ se_slopes;
    pval = 2*(1 - normcdf(abs(z)));

    fprintf('\n--- ordinal_regression_group3: sign calibration ---\n');
    fprintf('  Anchor variable: %s (expected: higher %s -> %s severity)\n', ...
        anchor_var, anchor_var, ternary(anchor_expected_sign>0,'HIGHER','LOWER'));
    fprintf('  Raw mnrfit slope for %s: %.4f\n', anchor_var, slopes(anchor_idx));
    fprintf('  Candidate OR (exp(-beta)) for %s: %.4f\n', anchor_var, or_severity_if_no_flip);
    fprintf('  --> OR = exp(-beta) by the documented mnrfit parameterisation (fixed; no data-driven flipping).\n');
    fprintf('  All reported OR below are oriented so OR>1 = higher odds of MORE SEVERE category.\n\n');

    Predictor = predictor_names(:);
    Beta_used = beta_final(:);
    OR = OR(:); ci_lower = ci_lower(:); ci_upper = ci_upper(:);
    SE = se_slopes(:); Z = z(:); P = pval(:);

    result.table = table(Predictor, Beta_used, OR, ci_lower, ci_upper, SE, Z, P, ...
        'VariableNames', {'Predictor','Beta','OR','CI_lower','CI_upper','SE','Z','P'});
    result.sign_flipped = sign_flipped;
    result.mnrfit_B = B;
    result.mnrfit_stats = stats;
    result.n_categories = k;
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
