%TEST_PLANT_DT Check the delayed DT model against a fine-grid CT simulation
%   of the linearized plant with a true Td measurement delay.
clear; clc;
p  = plant_params();
dt = plant_dt(p, 0, T=600e-6, Td=900e-6);

format long g
fprintf('T = %g us, Td = %g us, td = %g us\n', dt.T*1e6, dt.Td*1e6, dt.td*1e6);
Ad = dt.Ad, Bd = dt.Bd, Cd = dt.Cd, Dd = dt.Dd
format short

% ---- fine-grid "truth": exact ZOH propagation with step h ----
h    = 1e-6;                         % T/h and Td/h must be integers
nT   = round(dt.T / h);
nTd  = round(dt.Td / h);
N    = 12;                           % ISR samples
rng(1);
u    = 0.1 * randn(1, N);            % V, random piecewise-constant input
sysh = c2d(ss(dt.A, dt.B, dt.C, 0), h, 'zoh');
xf   = zeros(2, N*nT + 1);
xf(:, 1) = [1e-7; 0];
for j = 1:N*nT
    k = floor((j-1) / nT) + 1;       % ISR interval index (1-based)
    xf(:, j+1) = sysh.A * xf(:, j) + sysh.B * u(k);
end
x_at = @(t_idx) xf(:, t_idx + 1);    % state at time t_idx*h

% ---- DT model, started at k = 1 from the true states, then free-running ----
% 1-based: sample k is at time (k-1)*T; u(k) applies on [(k-1)T, kT)
k0 = 3;                              % first sample with u[k-2] and kT >= Td
X  = [x_at((k0-1)*nT); x_at((k0-2)*nT)];
y_true = nan(1, N);  y_dt = nan(1, N);
for k = k0:N
    y_true(k) = dt.C * x_at((k-1)*nT - nTd);
    y_dt(k)   = dt.Cd * X + dt.Dd * u(k-2);
    X = dt.Ad * X + dt.Bd * u(k);
end
err = max(abs(y_dt - y_true), [], 'omitnan') / max(abs(y_true), [], 'omitnan');
fprintf('DT model vs CT truth, max relative output error = %.2e\n', err);
