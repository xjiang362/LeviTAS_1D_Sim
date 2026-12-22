%% ==== Estimator comparison: pole placement, no delay (Td = 0) ====
% Same regulator (200 Hz x3) and estimator pole targets (500 Hz x2);
% only the estimator form differs.
clear; clc;

p_design = plant_params();         % model the controller is designed with
p_true   = p_design;               % plant actually simulated
p_true.m = 1.10 * p_design.m;      % 10% mass mismatch -> integral action

dtn = plant_dt_naive(p_design);    % delay-free model
T   = dtn.T;                       % s, ISR period

T_end   = 20e-3;                  % s
x0      = [p_true.g0-p_true.g_rest; 0];              % initial [z; z_dot]
noise_z = 0e-6;                  % m, sensor noise std
N       = round(T_end / T);
t       = (0:N-1) * T;

est = {'current', 'prediction'};
R   = cell(1, 2);
for i = 1:2
    ctrl = controller_design_naive_place(dtn, f_reg=200, f_int=200, f_est=500, ...
                                         estimator=est{i});

    % ---- eigenvalues of [x; sigma; ehat] (design model = true plant, Td = 0)
    e = eig(ctrl.Acl);
    fprintf('\n===== %s estimator =====\n', est{i});
    fprintf('K1 = %s,  K2 = %.6e,  L = %s\n', ...
        mat2str(ctrl.K1, 6), ctrl.K_sigma, mat2str(ctrl.Lc.', 6));
    fprintf('eig(Acl), z = %s\n', mat2str(e.', 4));
    fprintf('|z|      = %s\n', mat2str(abs(e.'), 4));
    fprintf('Hz       = %s\n', mat2str(abs(log(e.')) / (2*pi*T), 4));

    % ---- stability margins, loop broken at the plant input
    [GM, PM, f_pm, e_loop] = loop_margins_naive(ctrl);
    fprintf('closed loop used for margins, z = %s\n', mat2str(sort(e_loop).', 4));
    fprintf('gain range [%.3f %.3f],  PM = %.1f deg at %.1f Hz\n', ...
        max([GM(GM < 1), 0]), min([GM(GM > 1), Inf]), PM, f_pm);

    % ---- nonlinear simulation
    rng(0);                                        % same noise for both
    x  = x0;
    cs = struct('xbar', [0; 0], 'sigma', 0);
    [z, zh, V] = deal(zeros(1, N));
    contact = false;
    for k = 1:N
        y = x(1) + noise_z * randn;                % measurement, no delay
        [V(k), cs, xhat] = controller_step_naive(cs, y, ctrl);   % ISR
        z(k)  = x(1);
        zh(k) = xhat(1);
        [x, c] = plant_step(x, V(k), T, p_true);   % plant until next ISR
        contact = contact || c;
    end
    tail = t > T_end/2;
    fprintf('sim: contact = %d, 2nd half mean z = %.3e m, std z = %.3e m, V in [%.1f %.1f]\n', ...
        contact, mean(z(tail)), std(z(tail)), min(V), max(V));
    R{i} = struct('z', z, 'zh', zh, 'V', V);
end

% ---- plots ----
figure('Name', 'Estimator comparison', 'Color', 'w');
subplot(2,1,1);
for i = 1:2, plot(t*1e3, R{i}.z*1e6, 'LineWidth', 1.4); hold on; end
for i = 1:2, stairs(t*1e3, R{i}.zh*1e6, '--', 'LineWidth', 1.0); end
ylabel('z (\mum)'); grid on;
legend(["z, " + est, "z estimate, " + est], 'Location', 'best');
title(sprintf(['Pole placement (reg 200 Hz, est 500 Hz), T_{ISR} = %g \\mus, ' ...
    'T_d = 0, noise %g \\mum, plant mass +10%%'], T*1e6, noise_z*1e6));
subplot(2,1,2);
for i = 1:2, stairs(t*1e3, R{i}.V, 'LineWidth', 1.2); hold on; end
yline(dtn.V0, ':', 'V_0 (design)');
ylabel('V (V)'); xlabel('t (ms)'); grid on;
legend(est, 'Location', 'best');

% ---------------------------------------------------------------------
function [GM, PM, f_pm, e_loop] = loop_margins_naive(ctrl)
%LOOP_MARGINS_NAIVE Margins of the naive design on the delay-free plant,
%   loop broken at the plant input. Controller states [xbar; sigma], written
%   from controller_step_naive (saturation ignored, r = 0).
AD = ctrl.Ad;  BD = ctrl.Bd;  CD = ctrl.Cd;  T = ctrl.T;
L  = ctrl.Lc;  K1 = ctrl.K1;  K2 = ctrl.K_sigma;
n  = size(AD, 1);
if strcmp(ctrl.estimator, 'current')
    % xhat = (I - L CD) xbar + L y,  xbar+ = AD xhat + BD u
    E  = eye(n) - L*CD;
    Cu = [-K1*E, -K2];   Du = -K1*L;
    Ac = [AD*E + BD*Cu(1:n), BD*Cu(n+1); zeros(1, n), 1];
    Bc = [AD*L + BD*Du; T];
else
    % xhat = xbar,  xbar+ = AD xbar + BD u + L (y - CD xbar)
    Cu = [-K1, -K2];     Du = 0;
    Ac = [AD - L*CD + BD*Cu(1:n), BD*Cu(n+1); zeros(1, n), 1];
    Bc = [L; T];
end
Kc = ss(Ac, Bc, Cu, Du, T);              % y -> u
P  = ss(AD, BD, CD, 0, T);               % u -> y
m  = allmargin(-Kc * P);                 % negative-feedback loop gain
GM = m.GainMargin;
[PM, i] = min(abs(m.PhaseMargin));
f_pm = m.PMFrequency(i) / (2*pi);
e_loop = eig(feedback(P, Kc, +1));       % closed-loop eigenvalues (z-plane)
end
