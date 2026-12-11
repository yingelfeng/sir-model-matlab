function [boot, nClipped] = bootstrap_sir(tEdges, weeklyCases, N, best, nBoot, blockLen)
%BOOTSTRAP_SIR  Moving-block residual bootstrap for beta, gamma and I0.
%   Each replicate is the fitted weekly curve plus the fit's residuals, resampled
%   in blocks of blockLen consecutive weeks (keeping their week-to-week
%   correlation) and clipped at 0. The model is refitted to each replicate from
%   the best-fit parameters. Call rng(...) first for reproducible results.
%   boot: one row per replicate (NaN if the refit failed). nClipped: values set to 0.
modelCases = simulate_sir(best.params, tEdges, N);
res = weeklyCases - modelCases;
n = numel(res);
startBest = [best.params(1:2), log10(best.params(3))];
P = nan(nBoot, 3); nClipped = 0;
for b = 1:nBoot
    first = randi(n - blockLen + 1, ceil(n / blockLen), 1);      % first week of each block
    idx = reshape((first + (0:blockLen-1))', [], 1);
    yStar = modelCases + res(idx(1:n));
    nClipped = nClipped + sum(yStar < 0);
    yStar = max(yStar, 0);
    try
        fb = fit_sir(tEdges, yStar, N, [], 30, startBest);
        P(b,:) = fb.params;
    catch                                    % replicate could not be fitted; left as NaN
    end
end
boot = array2table([P, P(:,1)./P(:,2)], 'VariableNames', {'beta','gamma','I0','R0'});
end
