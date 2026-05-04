%% Numerical Stability and Convergence Analysis
clear; clc; close all;

% 1. Model Parameters
beta = 0.5; gamma = 0.2; N = 10000; I0 = 50;
T_final = 20; % Shorter time to focus on the growth phase
h_values = [0.5, 0.25, 0.1, 0.05, 0.01]; % Different step sizes to test stability

% Define ODE: dI/dt = (beta - gamma)*I * [1 - (beta / ((beta - gamma)*N))*I]
f = @(I) (beta - gamma) * I * (1 - (beta / ((beta - gamma) * N)) * I);

errors_rk4 = [];
errors_ab2 = [];

for h = h_values
    t = 0:h:T_final;
    n = length(t);
    
    % Exact Solution for comparison
    term1 = (beta - gamma) * N;
    term2 = (term1 / I0) - beta;
    I_exact_end = term1 / (beta + term2 * exp(-(beta - gamma) * T_final));
    
    % --- RK4 Implementation ---
    I_rk = I0;
    for i = 1:n-1
        k1 = f(I_rk);
        k2 = f(I_rk + 0.5*h*k1);
        k3 = f(I_rk + 0.5*h*k2);
        k4 = f(I_rk + h*k3);
        I_rk = I_rk + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
    end
    errors_rk4 = [errors_rk4, abs(I_exact_end - I_rk)];
    
    % --- AB2 Implementation ---
    I_ab = [I0, I0 + h*f(I0)]; % Simple Euler start for AB2 stability test
    for i = 2:n-1
        I_next = I_ab(i) + (h/2) * (3*f(I_ab(i)) - f(I_ab(i-1)));
        I_ab = [I_ab, I_next];
    end
    errors_ab2 = [errors_ab2, abs(I_exact_end - I_ab(end))];
end

% 2. Plotting Stability and Convergence
figure('Color', 'w');
loglog(h_values, errors_rk4, 'ro-', 'LineWidth', 2); hold on;
loglog(h_values, errors_ab2, 'bs-', 'LineWidth', 2);
grid on;
title('Numerical Stability: Global Error vs. Step Size (h)');
xlabel('Step Size (h)'); ylabel('Global Error at T_{final}');
legend('RK4 (Slope \approx 4)', 'AB2 (Slope \approx 2)');