%DEMO_SIR  Illustrative SIR run with textbook parameters (not fitted to data).
b = 0.3; g = 0.1;                     % per day; not named beta/gamma (MATLAB functions)
y0 = [0.954; 0.046; 0];               % S, I, R fractions (sum to 1)
[t, y] = ode45(@(t, y) sir_model(t, y, b, g), [0 180], y0);
figure;
plot(t, y(:,1), 'b', t, y(:,2), 'r', t, y(:,3), 'g', 'LineWidth', 2);
xlabel('Time (days)'); ylabel('Fraction of population');
legend('Susceptible', 'Infected', 'Recovered');
title('SIR model: illustrative run (\beta = 0.3, \gamma = 0.1 per day)'); grid on;
