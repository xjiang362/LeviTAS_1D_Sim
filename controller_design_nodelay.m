function ctrl = controller_design_nodelay(dt, opts)
%CONTROLLER_DESIGN_NODELAY LQR + LQE designed WITHOUT delay compensation.
%   ctrl = controller_design_nodelay(dt)        dt = plant_dt(...)
%   ctrl = controller_design_nodelay(dt, z_max=..., u_max=..., ...)
%
%   Same weights as controller_design (Bryson Q/R, Qw/Rv), but the design
%   model ignores the measurement delay: y[k] = C x[k], no x[k-1] or past-
%   input states.
%
%   Regulator: dlqr on xi = [x; xI] (3 states)
%       xi[k+1] = [AD 0; -T C 1] xi[k] + [BD; 0] u[k]
%       Q = diag(1/z_max^2, 0, q_I),  R = 1/u_max^2,  q_I = (2*pi*f_int)^2/z_max^2
%       u = -K1 xhat - K2 xI       (K1 1x2, K2 1x1)
%   Estimator: current-form Kalman on (AD, BD, C), Lc 2x1.
%
%   Fields are compatible with controller_step / controller_init
%   (Dd = 0, K3 = [0 0]); start it with controller_init(zeros(2,1)).

arguments
    dt struct
    opts.z_max     (1,1) double = 1e-6
    opts.u_max     (1,1) double = 20
    opts.f_int     (1,1) double = 20
    opts.noise_std (1,1) double = 0.1e-6
    opts.dist_g    (1,1) double = 0.1
    opts.m         (1,1) double = NaN
    opts.g         (1,1) double = 9.8
    opts.V_min     (1,1) double = 0
    opts.V_max     (1,1) double = Inf
end

m = opts.m;
if isnan(m), m = dt.kv / dt.B(2); end
T  = dt.T;
AD = dt.AD;  BD = dt.BD;  C = dt.C;

% ---------------- LQR (no delay) ----------------
As = [AD, zeros(2,1); -T*C, 1];
Bs = [BD; 0];
q_z = 1 / opts.z_max^2;
q_I = (2*pi*opts.f_int)^2 * q_z;
Q = diag([q_z, 0, q_I]);
R = 1 / opts.u_max^2;
[K, ~, poles_reg] = dlqr(As, Bs, Q, R);

% ---------------- LQE (no delay, current form) ----------------
Qw = (opts.dist_g * m * opts.g / dt.kv)^2;
Rv = opts.noise_std^2;
P  = idare(AD', C', BD*Qw*BD', Rv);
Lc = P * C' / (C * P * C' + Rv);

% ---------------- pack (controller_step compatible) ----------------
ctrl.T     = T;
ctrl.Td    = 0;                       % design assumption
ctrl.z_ref = dt.z_ref;
ctrl.V0    = dt.V0;
ctrl.Ad = AD;  ctrl.Bd = BD;  ctrl.Cd = C;  ctrl.Dd = 0;
ctrl.As = As;  ctrl.Bs = Bs;
ctrl.Q  = Q;   ctrl.R  = R;
ctrl.Qw = Qw;  ctrl.Rv = Rv;
ctrl.K  = K;
ctrl.K1 = K(1:2);
ctrl.K2 = K(3);
ctrl.K3 = [0 0];
ctrl.Lc = Lc;
ctrl.P  = P;
ctrl.poles_reg = poles_reg;                 % eig(As - Bs K), design model
ctrl.poles_est = eig(AD - Lc * C * AD);     % design model
ctrl.V_min = opts.V_min;
ctrl.V_max = opts.V_max;
end
