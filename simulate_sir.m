function weeklyInc = simulate_sir(params, tEdges, N, maxSeconds)
%SIMULATE_SIR  Solve the SIR model and return model incidence per interval.
%   params = [beta, gamma, I0], with I0 the infected fraction at t = 0.
%   tEdges = interval boundaries in days (e.g. 0:7:182).
%   weeklyInc(k) = N * infections between tEdges(k) and tEdges(k+1), from a
%   bookkeeping state C' = beta*S*I (cumulative infections). Returns Inf if a
%   solve takes longer than maxSeconds (default 3), so bad guesses cannot hang.
if nargin < 4, maxSeconds = 3; end
beta = params(1); gamma = params(2); I0 = params(3);
y0  = [1 - I0; I0; 0; 0];                                  % S, I, R, C
rhs = @(t, y) [sir_model(t, y(1:3), beta, gamma); beta*y(1)*y(2)];
t0  = tic;
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-12, ...
              'OutputFcn', @(t, y, flag) toc(t0) > maxSeconds);
[t, y] = ode45(rhs, tEdges, y0, opts);
if numel(t) ~= numel(tEdges)          % stopped by the time limit
    weeklyInc = inf(numel(tEdges) - 1, 1);
else
    weeklyInc = N * diff(y(:, 4));
end
end
