%% run_spreadmodel.m
%{
SIR model fitted to Canada's Omicron wave (weekly reported COVID-19 cases, Dec 2021 - May 2022)
Author: Yingel Feng
Date: 2025-05-22

Inputs:   data/canada_owid_2021-11-01_2022-06-30.csv (OWID weekly case totals; see data/README.md)
Outputs:  printed fit, multistart summary, fit metrics and bootstrap 95% intervals;
          figures in figs/ (weekly_cases.png, fit_vs_data.png, bootstrap_beta_gamma.png)

Functions: sir_model, simulate_sir, fit_residuals, fit_sir, fit_metrics, bootstrap_sir
Runtime:   about 1.5-2 minutes (set nBoot = 0 to skip the bootstrap)

--- Revision History ---
2025-05-22: Initial commit with SIR model and import of data
2025-05-25: Fitted simulation model to real data with beta and gamma vals
2026-12-11: Weekly-incidence fit to a committed data extract; I0 fitted; lsqnonlin multistart;
            fit metrics and block-bootstrap intervals; figures saved to figs/; demo moved to demo_sir.m
%}

% --- Imports real data from Our World in Data ---
% Canada extract of the OWID file used for this project (see data/README.md)
dataFile = fullfile(fileparts(mfilename('fullpath')), 'data', 'canada_owid_2021-11-01_2022-06-30.csv');
data = readtable(dataFile);
canadaData = data(strcmp(data.location, 'Canada'), :);
N = canadaData.population(1);

% In this OWID version new_cases is a weekly total posted on Sundays (0 on other days).
% Fit the 26 weeks ending 5 Dec 2021 ... 29 May 2022.
firstWeekEnd = datetime(2021, 12, 5);
lastWeekEnd  = datetime(2022, 5, 29);
inWindow  = canadaData.date >= firstWeekEnd - days(6) & canadaData.date <= lastWeekEnd;
isSunday  = weekday(canadaData.date) == 1;
weekEnd     = canadaData.date(inWindow & isSunday);
weeklyCases = canadaData.new_cases(inWindow & isSunday);
assert(all(canadaData.new_cases(inWindow & ~isSunday) == 0) && all(diff(weekEnd) == days(7)), ...
    'Expected weekly totals on Sundays only');

% Model time: t = 0 at the start of the first week (assumed Mon 29 Nov 2021;
% WHO dates weekly totals by week end). Reporting delay is absorbed by the fitted I0.
tEdges = 7 * (0:numel(weeklyCases))';

% --- Fit beta, gamma and I0 (infected fraction at t = 0) by least squares from 60 starting guesses (about 40 s) ---
[best, starts] = fit_sir(tEdges, weeklyCases, N);
beta_fit = best.params(1); gamma_fit = best.params(2); I0_fit = best.params(3);
modelCases = simulate_sir(best.params, tEdges, N);
near = starts(best.nearBest, :);
fprintf('Method: %s. %d of %d starting guesses reached the best fit (SSE within 0.1%%); %d stopped at the evaluation limit, %d failed.\n', ...
    best.method, height(near), height(starts), sum(starts.exitflag == 0), sum(starts.exitflag == -99));
fprintf('Spread among those: beta %.4f-%.4f, gamma %.4f-%.4f /day\n', ...
    min(near.beta), max(near.beta), min(near.gamma), max(near.gamma));
fprintf('Best fit: beta = %.4f /day, gamma = %.4f /day, I0 = %.3g (%.0f people)\n', ...
    beta_fit, gamma_fit, I0_fit, I0_fit*N);
fprintf('beta/gamma = %.3f, 1/gamma = %.2f days\n', beta_fit/gamma_fit, 1/gamma_fit);
if best.atBound, warning('Best fit lies on a parameter bound; treat it as constrained.'); end

% --- Fit quality ---
m = fit_metrics(weeklyCases, modelCases, weekEnd, best.params, N, datetime(2022, 3, 6));
fprintf('\nFit quality (weekly reported cases)\n');
fprintf('  All %d weeks:              RMSE %6.0f cases/week, R^2 %6.3f\n', numel(weeklyCases), m.rmse, m.r2);
for part = {'early', 'late'}
    p = m.(part{1});
    fprintf('  %s to %s: RMSE %6.0f cases/week, R^2 %6.3f, model total %.0f%% of reported\n', ...
        string(p.first), string(p.last), p.rmse, p.r2, 100*p.model/p.reported);
end
fprintf('  Peak: reported week ending %s (%d), model week ending %s (%.0f)\n', ...
    string(m.obsPeakWeek), m.obsPeak, string(m.modelPeakWeek), m.modelPeak);
fprintf('  Peak timing error %+d week(s), peak height error %+.1f%%\n', m.peakTimingWeeks, m.peakHeightPct);
fprintf('  (Model infection rate peaks on %s; its top two weeks differ by %.1f%%, so weekly timing is fragile.)\n', ...
    string(m.modelPeakDay, 'yyyy-MM-dd'), m.modelTop2GapPct);

% --- Uncertainty: moving-block residual bootstrap (about 1-2 min; set nBoot = 0 to skip) ---
nBoot = 200; blockLen = 4;
if nBoot > 0
    rng(1);                                          % reproducible resampling
    [boot, nClipped] = bootstrap_sir(tEdges, weeklyCases, N, best, nBoot, blockLen);
    ok = ~isnan(boot.beta);
    ci = @(x) prctile(x(ok), [2.5 97.5]);
    fprintf('\nBootstrap 95%% intervals (%d of %d refits succeeded; %.0f%% of resampled values clipped at 0)\n', ...
        sum(ok), nBoot, 100*nClipped/(nBoot*numel(weeklyCases)));
    fprintf('  beta       %.4f  [%.4f, %.4f] /day\n', beta_fit, ci(boot.beta));
    fprintf('  gamma      %.4f  [%.4f, %.4f] /day\n', gamma_fit, ci(boot.gamma));
    fprintf('  beta/gamma %.4f  [%.4f, %.4f]\n', beta_fit/gamma_fit, ci(boot.R0));
    fprintf('  1/gamma    %.1f h  [%.1f, %.1f] h\n', 24/gamma_fit, fliplr(24 ./ ci(boot.gamma)));
    fprintf('  I0         %.0f people  [%.0f, %.0f]\n', I0_fit*N, N*ci(boot.I0));
    fprintf('  These describe how stable the fit is to resampled noise, not uncertainty in Omicron''s true R0.\n');
end


% --- Figures (saved to figs/) ---
figDir = fullfile(fileparts(mfilename('fullpath')), 'figs');
if ~isfolder(figDir), mkdir(figDir); end

f1 = figure;
plot(weekEnd, weeklyCases, 'r-o', 'LineWidth', 1.5);
xlabel('Week ending'); ylabel('Reported cases per week'); grid on;
title('Canada: weekly reported COVID-19 cases, Dec 2021 - May 2022');
exportgraphics(f1, fullfile(figDir, 'weekly_cases.png'), 'Resolution', 150);

f2 = figure;
plot(weekEnd, weeklyCases, 'ro', 'DisplayName', 'Reported weekly cases'); hold on;
plot(weekEnd, modelCases, 'b-', 'LineWidth', 2, ...
    'DisplayName', sprintf('Fitted SIR model (\\beta/\\gamma = %.3f)', beta_fit/gamma_fit));
xline(datetime(2022, 3, 2, 12, 0, 0), 'k--', {'First wave / later period'}, 'HandleVisibility', 'off');
xlabel('Week ending'); ylabel('Cases per week'); grid on; legend('Location', 'northeast');
title(sprintf('Fitted SIR model vs reported cases (R^2 = %.2f; first wave %.2f)', m.r2, m.early.r2));
exportgraphics(f2, fullfile(figDir, 'fit_vs_data.png'), 'Resolution', 150);

if nBoot > 0
    f3 = figure;
    scatter(boot.gamma(ok), boot.beta(ok), 15, 'filled', 'MarkerFaceAlpha', 0.5, 'DisplayName', 'Bootstrap refits'); hold on;
    plot(gamma_fit, beta_fit, 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r', 'DisplayName', 'Best fit');
    g = [min(boot.gamma(ok)), max(boot.gamma(ok))];
    plot(g, (beta_fit/gamma_fit)*g, 'k--', 'DisplayName', sprintf('\\beta = %.3f\\gamma', beta_fit/gamma_fit));
    xlabel('\gamma (per day)'); ylabel('\beta (per day)'); grid on; legend('Location', 'northwest');
    title('Bootstrap refits: only the ratio \beta/\gamma is well determined');
    exportgraphics(f3, fullfile(figDir, 'bootstrap_beta_gamma.png'), 'Resolution', 150);
end