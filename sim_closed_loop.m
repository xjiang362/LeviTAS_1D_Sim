%SIM_CLOSED_LOOP Nonlinear plant + DT LQR/LQE controllers with measurement delay.
%   ISR period T, total measurement delay Td: the ISR at t = kT reads z(kT - Td).
%   Compares the delay-compensated design (controller_design) against the
%   same LQR/LQE weights designed without delay (controller_design_nodelay).
clear; clc;

p_design = plant_params();         % model the controller is designed with
p_true   = p_design;               % plant actually simulated
p_true.m = 1.10 * p_design.m;      % 10% mass mismatch -> integral action

use_delay = false;                 % false: plant has no measurement delay (Td = 0)

dtd = plant_dt(p_design);          % delayed model; timing (T, Td) from plant_dt
T   = dtd.T;                       % s, ISR period
dtn = plant_dt_naive(p_design, T); % delay-free model

w = {'z_max', 1e-6, 'u_max', 20, 'f_int', 20, 'noise_std', 1e-6, 'dist_g', 0.1};
if use_delay
    Td = dtd.Td;                   % s, total measurement delay
    dt = dtd;                      % true plant for the eigenvalue analysis
    ctrls = {controller_design(dtd, w{:})};
    names = {'delay compensated (LQR/LQE)'};
else
    Td = 0;
    % Td = 0 plant in the same [x[k]; x[k-1]] form: y[k] = C x[k]
    n  = size(dtn.AD, 1);
    dt = dtn;
    dt.Ad = [dtn.AD, zeros(n); eye(n), zeros(n)];
    dt.Bd = [dtn.BD; zeros(n, 1)];
    dt.Cd = [dtn.C, zeros(1, n)];
    dt.Dd = 0;
    ctrls = {};  names = {};
end
ctrls = [ctrls, {controller_design_nodelay(dtn, w{:}), ...
         controller_design_naive_place(dtn, f_reg=200, f_int=200, f_est=500)}];
names = [names, {'naive LQR/LQE', 'naive pole placement'}];
nC = numel(ctrls);

% ---- report ----
hz = @(z) abs(log(z)) / (2*pi*T);  % continuous-equivalent |s|/2pi (Hz); Inf for z = 0
fprintf('T = %g us, Td = %g us, V0 = %.4f V\n', T*1e6, Td*1e6, dt.V0);
for i = 1:nC
    c  = ctrls{i};
    cl = closed_loop_analysis(dt, c);
    fprintf('\n===== %s =====\n', names{i});
    fprintf('K1 = %s,  K2 = %.6e,  K3 = %s\n', mat2str(c.K1, 6), c.K2, mat2str(c.K3, 6));
    fprintf('Lc = %s\n', mat2str(c.Lc.', 6));
    fprintf('design regulator poles  |z| = %s\n', mat2str(abs(c.poles_reg.'), 4));
    fprintf('                  (Hz)      = %s\n', mat2str(hz(c.poles_reg.'), 4));
    fprintf('design estimator poles  |z| = %s\n', mat2str(abs(c.poles_est.'), 4));
    fprintf('                  (Hz)      = %s\n', mat2str(hz(c.poles_est.'), 4));
    e = cl.eig(abs(cl.eig) > 1e-4);              % drop structural poles at z ~ 0
    fprintf('ACTUAL closed loop on true plant (Td = %g us) (eigenvalues with |z| > 1e-4):\n', Td*1e6);
    fprintf('   z   = %s\n', mat2str(e.', 4));
    fprintf('  |z|  = %s\n', mat2str(abs(e.'), 4));
    fprintf('  (Hz) = %s\n', mat2str(hz(e.'), 4));
    if cl.stable
        g = cl.GM;
        fprintf('  STABLE, gain range [%.3f %.3f], min PM = %.1f deg\n', ...
            max([g(g < 1), 0]), min([g(g > 1), Inf]), min(abs(cl.PM)));
    else
        fprintf('  UNSTABLE (max |z| = %.4f): margins not meaningful\n', max(abs(e)));
    end
end

% ---- simulation ----
T_end   = 120e-3;                  % s
x0      = [-2e-6; 0];              % true plant starts 2 um below target
noise_z = 0.1e-6;                  % m, sensor noise std
R = cell(1, nC);
for i = 1:nC
    rng(0);                        % same noise realization for all
    R{i} = run_sim(ctrls{i}, p_true, x0, T, Td, T_end, noise_z);
    fprintf('\n%s: contact = %d', names{i}, R{i}.contact);
    if ~R{i}.contact
        tail = R{i}.t > T_end/2;
        fprintf(', second half mean z = %.3e m, std z = %.3e m', ...
            mean(R{i}.z(tail)), std(R{i}.z(tail)));
    end
end
fprintf('\n');

% ---- plots ----
figure('Name', 'Closed loop', 'Color', 'w');
subplot(2,1,1);
for i = 1:nC
    plot(R{i}.t*1e3, R{i}.z*1e6, 'LineWidth', 1.4); hold on;
end
stairs(R{1}.t*1e3, R{1}.zh*1e6, '--', 'LineWidth', 1.0);
yline(p_true.z_max*1e6, 'k:', 'electrode');
ylabel('z (\mum)'); grid on;
legend(["z, " + string(names), "z estimate, " + names{1}], 'Location', 'best');
title(sprintf(['LQR/LQE, T_{ISR} = %g \\mus, T_d = %g \\mus, ' ...
    'noise %g \\mum, plant mass +10%%'], T*1e6, Td*1e6, noise_z*1e6));

subplot(2,1,2);
for i = 1:nC
    stairs(R{i}.t*1e3, R{i}.V, 'LineWidth', 1.2); hold on;
end
yline(dt.V0, ':', 'V_0 (design)');
ylabel('V (V)'); xlabel('t (ms)'); grid on;
legend(names{:}, 'Location', 'best');

%% ==== Estimator comparison: pole placement, no delay (Td = 0) ====
% Same regulator (200 Hz x3) and estimator pole targets (500 Hz x2);
% only the estimator form differs.
n0  = size(dtn.AD, 1);
dt0 = dtn;                                       % true plant with Td = 0
dt0.Ad = [dtn.AD, zeros(n0); eye(n0), zeros(n0)];
dt0.Bd = [dtn.BD; zeros(n0, 1)];
dt0.Cd = [dtn.C, zeros(1, n0)];
dt0.Dd = 0;

est   = {'current', 'prediction'};
cE    = cell(1, 2);  RE = cell(1, 2);
fprintf('\n\n######## Estimator comparison (pole placement, Td = 0) ########\n');
for i = 1:2
    cE{i} = controller_design_naive_place(dtn, f_reg=200, f_int=200, f_est=500, ...
                                          estimator=est{i});
    cl = closed_loop_analysis(dt0, cE{i});
    e  = cl.eig(abs(cl.eig) > 1e-4);
    g  = cl.GM;
    fprintf('\n===== %s estimator =====\n', est{i});
    fprintf('L = %s\n', mat2str(cE{i}.Lc.', 6));
    fprintf('design estimator poles |z| = %s (Hz %s)\n', ...
        mat2str(abs(cE{i}.poles_est.'), 4), mat2str(hz(cE{i}.poles_est.'), 4));
    fprintf('eig(Acl) from plant_dt_naive    = %s\n', mat2str(sort(abs(eig(cE{i}.Acl))).', 4));
    fprintf('ACTUAL closed loop |z|          = %s\n', mat2str(sort(abs(e)).', 4));
    if cl.stable
        fprintf('STABLE, gain range [%.3f %.3f], min PM = %.1f deg\n', ...
            max([g(g < 1), 0]), min([g(g > 1), Inf]), min(abs(cl.PM)));
    else
        fprintf('UNSTABLE (max |z| = %.4f)\n', max(abs(e)));
    end
    rng(0);
    RE{i} = run_sim(cE{i}, p_true, x0, T, 0, T_end, noise_z);
    tail = RE{i}.t > T_end/2;
    fprintf('sim: contact = %d, second half mean z = %.3e m, std z = %.3e m, V in [%.1f %.1f]\n', ...
        RE{i}.contact, mean(RE{i}.z(tail)), std(RE{i}.z(tail)), min(RE{i}.V), max(RE{i}.V));
end

figure('Name', 'Estimator comparison', 'Color', 'w');
subplot(2,1,1);
for i = 1:2
    plot(RE{i}.t*1e3, RE{i}.z*1e6, 'LineWidth', 1.4); hold on;
end
for i = 1:2
    stairs(RE{i}.t*1e3, RE{i}.zh*1e6, '--', 'LineWidth', 1.0);
end
ylabel('z (\mum)'); grid on;
legend(["z, " + est, "z estimate, " + est], 'Location', 'best');
title(sprintf(['Pole placement (reg 200 Hz, est 500 Hz), T_{ISR} = %g \\mus, ' ...
    'T_d = 0, noise %g \\mum, plant mass +10%%'], T*1e6, noise_z*1e6));
subplot(2,1,2);
for i = 1:2
    stairs(RE{i}.t*1e3, RE{i}.V, 'LineWidth', 1.2); hold on;
end
yline(dtn.V0, ':', 'V_0 (design)');
ylabel('V (V)'); xlabel('t (ms)'); grid on;
legend(est, 'Location', 'best');

% ---------------------------------------------------------------------
function r = run_sim(ctrl, p, x, T, Td, T_end, noise_z)
% Plant is advanced in sub-steps hb that divide both T and Td, so the
% delayed sample z(kT - Td) is available exactly from the history.
hb = gcd(round(T*1e9), round(Td*1e9)) * 1e-9;
nT = round(T / hb);
nD = round(Td / hb);
N  = round(T_end / T);
z_hist = zeros(1, N*nT + 1);       % z at times j*hb, j = 0..N*nT
z_hist(1) = x(1);
cs = controller_init(zeros(size(ctrl.Ad, 1), 1));
r.t = (0:N-1) * T;
[r.z, r.zh, r.y, r.V] = deal(zeros(1, N));
r.contact = false;
for k = 1:N
    j      = (k-1)*nT - nD;                            % history index of kT - Td
    r.y(k) = z_hist(max(j, 0) + 1) + noise_z*randn;    % before t = 0: initial z
    r.z(k) = x(1);
    [r.V(k), cs, Xhat] = controller_step(cs, r.y(k), ctrl);   % ISR
    r.zh(k) = Xhat(1) + ctrl.z_ref;
    for s = 1:nT                                       % plant runs until next ISR
        [x, c] = plant_step(x, r.V(k), hb, p);
        z_hist((k-1)*nT + s + 1) = x(1);
        r.contact = r.contact || c;
    end
end
end
