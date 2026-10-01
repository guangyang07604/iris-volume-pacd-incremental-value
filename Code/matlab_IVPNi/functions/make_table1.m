function tbl = make_table1(T, vars, group_var)
% MAKE_TABLE1  Simple descriptive baseline-characteristics table,
% stratified by a binary or categorical grouping variable.
% Continuous variables: mean (SD); two-group comparison via Welch's
% t-test (unequal variance), computed with base-MATLAB functions
% (betainc) so no Statistics Toolbox dependency.
% Categorical/binary variables (values in {0,1}): n (%); comparison via
% chi-square test of independence (or Fisher's exact test if any
% expected cell count < 5), also base-MATLAB only.
%
% INPUTS
%   T         : data table
%   vars      : cell array of variable names to summarize
%   group_var : name of the grouping column (must have exactly 2 levels)
%
% OUTPUT
%   tbl : table with columns Variable, Group0, Group1, P_value, Test

    g = T.(group_var);
    glevels = unique(g);
    if numel(glevels) ~= 2
        error('make_table1:notTwoGroups', 'group_var must have exactly 2 levels.');
    end
    g0 = (g == glevels(1));
    g1 = (g == glevels(2));

    n = numel(vars);
    Variable = cell(n,1);
    Group0 = cell(n,1);
    Group1 = cell(n,1);
    P_value = nan(n,1);
    Test = cell(n,1);

    for i = 1:n
        v = T.(vars{i});
        Variable{i} = vars{i};
        uvals = unique(v(~isnan(v)));

        is_binary = isequal(sort(uvals(:))', [0 1]) || numel(uvals) <= 2;

        if is_binary && all(ismember(uvals, [0 1]))
            n0 = sum(v(g0)==1); N0 = sum(g0);
            n1 = sum(v(g1)==1); N1 = sum(g1);
            Group0{i} = sprintf('%d (%.1f%%)', n0, 100*n0/N0);
            Group1{i} = sprintf('%d (%.1f%%)', n1, 100*n1/N1);

            tbl2x2 = [n0, N0-n0; n1, N1-n1];
            expected = sum(tbl2x2,2)*sum(tbl2x2,1)/sum(tbl2x2(:));
            if any(expected(:) < 5)
                p = fisher_exact_2tail(tbl2x2);
                Test{i} = 'Fisher exact';
            else
                [~,p,~] = crosstab_chi2(tbl2x2);
                Test{i} = 'Chi-square';
            end
            P_value(i) = p;
        else
            v0 = v(g0); v0 = v0(~isnan(v0));
            v1 = v(g1); v1 = v1(~isnan(v1));
            m0 = mean(v0); s0 = std(v0);
            m1 = mean(v1); s1 = std(v1);
            Group0{i} = sprintf('%.2f (%.2f)', m0, s0);
            Group1{i} = sprintf('%.2f (%.2f)', m1, s1);
            p = welch_ttest_p(v0, v1);
            P_value(i) = p;
            Test{i} = "Welch t-test";
        end
    end

    tbl = table(Variable, Group0, Group1, P_value, Test);
end

% -------------------------------------------------------------------------
function p = welch_ttest_p(x, y)
% Welch's two-sample t-test (unequal variance), two-tailed p-value.
% Uses base-MATLAB betainc for the t-distribution CDF — no Statistics Toolbox.
    nx = numel(x); ny = numel(y);
    if nx < 2 || ny < 2
        p = NaN; return;
    end
    mx = mean(x); sx = std(x);
    my = mean(y); sy = std(y);
    se = sqrt(sx^2/nx + sy^2/ny);
    if se == 0
        p = 1; return;
    end
    tstat = (mx - my) / se;
    df = (sx^2/nx + sy^2/ny)^2 / ((sx^2/nx)^2/(nx-1) + (sy^2/ny)^2/(ny-1));
    % Two-tailed p = I_{df/(df+t^2)}(df/2, 1/2)  via regularized incomplete beta
    p = betainc(df/(df + tstat^2), df/2, 0.5);
    p = min(max(p, 0), 1);
end

% -------------------------------------------------------------------------
function [chi2stat, p, df] = crosstab_chi2(tbl2x2)
% Pearson chi-square test for a 2x2 table, base-MATLAB only.
    row_sums = sum(tbl2x2,2);
    col_sums = sum(tbl2x2,1);
    total = sum(tbl2x2(:));
    expected = row_sums*col_sums/total;
    chi2stat = sum((tbl2x2(:)-expected(:)).^2 ./ expected(:));
    df = 1;
    % chi2cdf(x,k) = gammainc(x/2, k/2)  (lower regularized incomplete gamma)
    p = 1 - gammainc(chi2stat/2, df/2);
end

% -------------------------------------------------------------------------
function p = fisher_exact_2tail(tbl2x2)
% Two-tailed Fisher's exact test for a 2x2 table, base-MATLAB only.
% Uses log factorials via gammaln to avoid overflow.
    a = tbl2x2(1,1); b = tbl2x2(1,2);
    c = tbl2x2(2,1); d = tbl2x2(2,2);
    r1 = a+b; r2 = c+d; c1 = a+c; n = r1+r2;

    logfact = @(k) gammaln(k+1);

    % log probability of a table with top-left cell = x
    function lp = logprob(x)
        lp = logfact(r1) - logfact(x) - logfact(r1-x) ...
           + logfact(r2) - logfact(c1-x) - logfact(r2-c1+x) ...
           - (logfact(n) - logfact(c1) - logfact(n-c1));
    end

    lp_obs = logprob(a);
    x_min = max(0, c1 - r2);
    x_max = min(r1, c1);

    p = 0;
    for x = x_min:x_max
        lp = logprob(x);
        if lp <= lp_obs + 1e-12   % include all tables with probability <= observed
            p = p + exp(lp);
        end
    end
    p = min(p, 1);
end
