function r = fit_residuals(p, tEdges, weeklyCases, N)
%FIT_RESIDUALS  Model minus reported weekly cases, for p = [beta, gamma, log10(I0)].
r = simulate_sir([p(1), p(2), 10^p(3)], tEdges, N) - weeklyCases;
end
