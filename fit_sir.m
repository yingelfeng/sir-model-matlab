function [best, starts] = fit_sir(tEdges, weeklyCases, N, useLsqnonlin, maxStartSeconds, startGrid)
%FIT_SIR  Fit beta, gamma and I0 from a grid of 60 starting guesses (multistart).
%   Fitted parameters are p = [beta, gamma, log10(I0)] within wide bounds that keep
%   the solver away from nonsense values but do not impose biology, so the fit can
%   show where the SIR model fails. Uses lsqnonlin if available, else fminsearch
%   on log-transformed parameters (pass useLsqnonlin to force either).
%   A start that runs longer than maxStartSeconds (default 30) is abandoned.
%   startGrid (optional): rows of [beta0, gamma0, log10(I0_0)] to use instead of the default 60.
%   best: lowest-SSE fit and convergence summary. starts: one table row per start.
if nargin < 4 || isempty(useLsqnonlin)
    useLsqnonlin = license('test', 'Optimization_Toolbox') && exist('lsqnonlin', 'file') == 2;
end
if nargin < 5 || isempty(maxStartSeconds), maxStartSeconds = 30; end      % time budget per start (a normal start takes < 2 s)
lb = [1e-3, 1e-3, -9];                         % beta, gamma (/day), log10(I0)
ub = [50,   50,   -2];
scale = sqrt(sum(weeklyCases.^2));             % so solver tolerances are meaningful
resid = @(p) fit_residuals(p, tEdges, weeklyCases, N) / scale;

% Starting grid: gamma0 x R0_0 x log10(I0_0), with beta0 = R0_0 * gamma0
if nargin >= 6 && ~isempty(startGrid)
    grid = startGrid;
else
    [g0, r0, l0] = ndgrid([0.1 0.3 1 3 10], [1.05 1.2 1.5 2], [-6 -5 -4]);
    grid = [r0(:).*g0(:), g0(:), l0(:)];
end
n = size(grid, 1);
P = nan(n, 3); sse = nan(n, 1); flag = nan(n, 1);
for k = 1:n
    startClock = tic;
    budgeted = @(p) withinBudget(resid(p), startClock, maxStartSeconds);
    try
        if useLsqnonlin
            opts = optimoptions('lsqnonlin', 'Display', 'off', 'FunctionTolerance', 1e-12, ...
                                'StepTolerance', 1e-10, 'MaxFunctionEvaluations', 3000);
            [P(k,:), sse(k), ~, flag(k)] = lsqnonlin(budgeted, grid(k,:), lb, ub, opts);
        else
            toP  = @(q) [exp(q(1)), exp(q(2)), q(3)];
            opts = optimset('Display', 'off', 'TolX', 1e-8, 'TolFun', 1e-12, 'MaxFunEvals', 5000, 'MaxIter', 5000);
            [q, sse(k), flag(k)] = fminsearch(@(q) sum(budgeted(toP(q)).^2), ...
                                              [log(grid(k,1:2)), grid(k,3)], opts);
            P(k,:) = toP(q);
        end
        if ~isfinite(sse(k)), error('fit_sir:noFiniteFit', 'No finite fit from this start'); end
    catch                                       % time budget exceeded or no finite fit
        P(k,:) = NaN; sse(k) = NaN; flag(k) = -99;
    end
end
if all(isnan(sse))
    error('fit_sir:allFailed', 'No starting guess produced a finite fit; check the data and bounds.');
end
sse = sse * scale^2;                            % back to cases^2
starts = array2table([grid, P, sse, flag], 'VariableNames', ...
    {'beta0','gamma0','log10I0_0','beta','gamma','log10I0','SSE','exitflag'});
[best.SSE, i] = min(sse);                       % min ignores NaN
best.params   = [P(i,1), P(i,2), 10^P(i,3)];
best.exitflag = flag(i);
best.nearBest = abs(sse - best.SSE) <= 1e-3 * best.SSE;     % within 0.1% of best SSE
best.atBound  = useLsqnonlin && any(abs(P(i,:) - lb) < 1e-6 | abs(P(i,:) - ub) < 1e-6);
if useLsqnonlin
    best.method = "lsqnonlin (bounded)";
else
    best.method = "fminsearch (log-transformed)";
end
end

function r = withinBudget(r, startClock, maxSeconds)
%WITHINBUDGET  Abandon a start that has used more than maxSeconds.
if toc(startClock) > maxSeconds
    error('fit_sir:startTimeout', 'Start exceeded its %g s budget', maxSeconds);
end
end
