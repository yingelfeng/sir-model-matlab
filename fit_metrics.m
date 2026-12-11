function m = fit_metrics(weeklyCases, modelCases, weekEnd, params, N, splitDate)
%FIT_METRICS  Goodness of fit and peak errors for the weekly SIR fit.
%   Reported for all weeks and for weeks ending before / on-or-after splitDate.
r = modelCases - weeklyCases;
m.rmse = sqrt(mean(r.^2));
m.r2   = 1 - sum(r.^2) / sum((weeklyCases - mean(weeklyCases)).^2);
parts = {'early', weekEnd < splitDate; 'late', weekEnd >= splitDate};
for k = 1:2
    sel = parts{k, 2}; rk = r(sel); yk = weeklyCases(sel);
    m.(parts{k, 1}) = struct('rmse', sqrt(mean(rk.^2)), ...
        'r2', 1 - sum(rk.^2) / sum((yk - mean(yk)).^2), ...
        'reported', sum(yk), 'model', sum(modelCases(sel)), ...
        'first', weekEnd(find(sel, 1)), 'last', weekEnd(find(sel, 1, 'last')));
end
% Peak: weeks with the most reported and the most model cases
[m.obsPeak, iObs]   = max(weeklyCases);
[m.modelPeak, iMod] = max(modelCases);
m.obsPeakWeek     = weekEnd(iObs);
m.modelPeakWeek   = weekEnd(iMod);
m.peakTimingWeeks = iMod - iObs;
m.peakHeightPct   = 100 * (m.modelPeak - m.obsPeak) / m.obsPeak;
% Fragility check: day the model's infection rate peaks, and gap between its top two weeks
dt = 0.25; tFine = (0:dt:7*numel(weeklyCases))';
[~, j] = max(simulate_sir(params, tFine, N));
m.modelPeakDay = weekEnd(1) - days(6) + days(tFine(j) + dt/2);   % t = 0 is the Monday before the first week end
top = sort(modelCases, 'descend');
m.modelTop2GapPct = 100 * (top(1) - top(2)) / top(1);
end
