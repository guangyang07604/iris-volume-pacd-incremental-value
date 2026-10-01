function result = bootstrap_nri_idi(T, formula1, formula2, y_name, nboot, seed)
% BOOTSTRAP_NRI_IDI  Percentile bootstrap confidence intervals for
% continuous NRI and IDI. Bootstrap CIs are used instead of the
% original Pencina (2008) analytic variance formula because the latter
% is known to be anti-conservative in some settings (Pencina et al.,
% Stat Med 2011;30:11-21). Each replicate refits BOTH models on the
% resample (so the CI reflects both model-fitting and metric-estimation
% uncertainty), consistent with the internal-validation logic used for
% the AUC bootstrap in BOOTSTRAP_OPTIMISM_AUC.m.
%
% INPUTS: same convention as BOOTSTRAP_OPTIMISM_AUC.m
%
% OUTPUT (struct)
%   result.nri_point, result.nri_ci   : point estimate + [2.5,97.5] percentile CI
%   result.idi_point, result.idi_ci   : point estimate + [2.5,97.5] percentile CI
%   result.boot_nri, result.boot_idi  : raw bootstrap vectors (for plotting)

    if nargin < 5 || isempty(nboot), nboot = 1000; end
    if nargin < 6 || isempty(seed),  seed  = 2026; end

    rng(seed);
    n = height(T);
    y_full = T.(y_name);

    mdl1_full = fitglm(T, formula1, 'Distribution', 'binomial', 'Link', 'logit');
    mdl2_full = fitglm(T, formula2, 'Distribution', 'binomial', 'Link', 'logit');
    p1_full = predict(mdl1_full, T);
    p2_full = predict(mdl2_full, T);
    m_point = nri_idi_metrics(y_full, p1_full, p2_full);

    boot_nri = nan(nboot,1);
    boot_idi = nan(nboot,1);
    failed = 0;

    for b = 1:nboot
        idx = randsample(n, n, true);
        Tb = T(idx,:);
        if numel(unique(Tb.(y_name))) < 2
            failed = failed + 1;
            continue;
        end
        try
            mdl1_b = fitglm(Tb, formula1, 'Distribution', 'binomial', 'Link', 'logit');
            mdl2_b = fitglm(Tb, formula2, 'Distribution', 'binomial', 'Link', 'logit');
            p1_b = predict(mdl1_b, Tb);
            p2_b = predict(mdl2_b, Tb);
            mb = nri_idi_metrics(Tb.(y_name), p1_b, p2_b);
            boot_nri(b) = mb.nri;
            boot_idi(b) = mb.idi;
        catch
            failed = failed + 1;
        end
    end

    valid = ~isnan(boot_nri);
    if failed > 0
        fprintf('  [bootstrap_nri_idi] %d/%d resamples skipped (fit failure or single-class outcome)\n', failed, nboot);
    end

    result.nri_point = m_point.nri;
    result.nri_ci = prctile(boot_nri(valid), [2.5, 97.5]);
    result.idi_point = m_point.idi;
    result.idi_ci = prctile(boot_idi(valid), [2.5, 97.5]);
    result.boot_nri = boot_nri(valid);
    result.boot_idi = boot_idi(valid);
    result.point_detail = m_point;
end
