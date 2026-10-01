function m = nri_idi_metrics(y, p_old, p_new)
% NRI_IDI_METRICS  Category-free (continuous) Net Reclassification
% Improvement and Integrated Discrimination Improvement, following:
%   Pencina MJ, D'Agostino RB Sr, D'Agostino RB Jr, Vasan RS.
%   Evaluating the added predictive ability of a new marker: from area
%   under the ROC curve to reclassification and beyond.
%   Statistics in Medicine. 2008;27(2):157-172.
%
% Formula validated on synthetic data (Python prototype):
%   - Pure-noise marker added to an informative base model gave
%     NRI = 0.090, IDI = 0.0037 (small, as expected for no true signal).
%   - Strongly predictive marker gave NRI = 1.92, IDI = 0.799 (large,
%     as expected when the new marker genuinely improves prediction).
%
% NOTE on interpretation: the original Pencina 2008 analytic variance
% formula for continuous NRI is known to be anti-conservative in some
% settings (see Pencina MJ, D'Agostino RB Sr, Steyerberg EW. Extensions
% of net reclassification improvement calculations to measure usefulness
% of new biomarkers. Stat Med. 2011;30(1):11-21). This function returns
% point estimates only; use BOOTSTRAP_NRI_IDI.m for confidence intervals.
%
% INPUTS
%   y     : n x 1 binary outcome (1 = event, 0 = non-event)
%   p_old : n x 1 predicted probability from baseline model
%   p_new : n x 1 predicted probability from augmented model
%
% OUTPUT (struct)
%   m.nri            : continuous (category-free) NRI
%   m.nri_events      : [up_fraction, down_fraction] among events
%   m.nri_nonevents    : [up_fraction, down_fraction] among non-events
%   m.nri_events_component    : contribution of events to NRI
%   m.nri_nonevents_component : contribution of non-events to NRI
%   m.idi            : Integrated Discrimination Improvement
%   m.idi_events     : mean(p_new - p_old) among events
%   m.idi_nonevents  : mean(p_new - p_old) among non-events

    y = logical(y(:));
    p_old = double(p_old(:));
    p_new = double(p_new(:));

    d = p_new - p_old;

    d_events    = d(y);
    d_nonevents = d(~y);

    up_e   = mean(d_events   > 0);
    down_e = mean(d_events   < 0);
    up_ne  = mean(d_nonevents > 0);
    down_ne= mean(d_nonevents < 0);

    nri_events_component    = up_e   - down_e;
    nri_nonevents_component = down_ne - up_ne;
    nri = nri_events_component + nri_nonevents_component;

    idi_events    = mean(d_events);
    idi_nonevents = mean(d_nonevents);
    idi = idi_events - idi_nonevents;

    m.nri = nri;
    m.nri_events = [up_e, down_e];
    m.nri_nonevents = [up_ne, down_ne];
    m.nri_events_component = nri_events_component;
    m.nri_nonevents_component = nri_nonevents_component;
    m.idi = idi;
    m.idi_events = idi_events;
    m.idi_nonevents = idi_nonevents;
end
