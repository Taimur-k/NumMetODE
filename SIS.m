%% SIS Model Numerical Comparison with Error Analysis
clear; clc; close all;

% 1. Parameters
beta = 0.5; gamma = 0.2; N = 10000; I0 = 50;
T_final = 60; h = 0.1;
t = 0:h:T_final;
n_steps = length(t);

% 2. Exact Solution for SIS
term1 = (beta - gamma) * N;
term2 = (term1 / I0) - beta;
I_exact = term1 ./ (beta + term2 * exp(-(beta - gamma) * t));

% 3. Numerical Setup
f = @(I) (beta - gamma) * I * (1 - (beta / ((beta - gamma) * N)) * I);
I_rk4 = zeros(1, n_steps); I_ab2 = zeros(1, n_steps);
I_rk4(1) = I0; I_ab2(1) = I0;

% 4. RK4 Loop
for i = 1:n_steps-1
    k1 = f(I_rk4(i));
    k2 = f(I_rk4(i) + 0.5*h*k1);
    k3 = f(I_rk4(i) + 0.5*h*k2);
    k4 = f(I_rk4(i) + h*k3);
    I_rk4(i+1) = I_rk4(i) + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
end

% 5. AB2 Loop
I_ab2(2) = I_rk4(2); 
for i = 2:n_steps-1
    I_ab2(i+1) = I_ab2(i) + (h/2) * (3*f(I_ab2(i)) - f(I_ab2(i-1)));
end

% 6. Error Analysis
err_rk4 = abs(I_exact - I_rk4);
err_ab2 = abs(I_exact - I_ab2);

% 7. Visualization
figure('Color', 'w');
subplot(2,1,1);
plot(t, I_exact, 'k', 'LineWidth', 2); hold on;
plot(t, I_rk4, 'r--', t, I_ab2, 'b:');
title('SIS Model Dynamics: Approach to Endemic Equilibrium');
legend('Exact', 'RK4', 'AB2'); grid on;

subplot(2,1,2);
semilogy(t, err_rk4 + eps, 'r', t, err_ab2 + eps, 'b');
title('SIS Numerical Error (Log Scale)');
xlabel('Time (days)'); ylabel('Absolute Error');
legend('RK4 Error', 'AB2 Error'); grid on;