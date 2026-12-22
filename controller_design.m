function ctrl = controller_design(dt, opts)
%CONTROLLER_DESIGN LQR regulator (integral action, delay) + LQE current estimator.
%   ctrl = controller_design(dt)            dt = plant_dt(p, z_ref, T=..., Td=...)
%   ctrl = controller_design(dt, z_max=..., u_max=..., f_int=..., ...)
%
%   Regulator: dlqr on the 7-state model xi = [X; xI; u[k-1]; u[k-2]] (dt.As, dt.Bs)
%     Bryson's rule:  Q = diag(1/z_max^2, 0, 0, 0, q_I, 0, 0),  R = 1/u_max^2
%     q_I = (2*pi*f_int)^2 / z_max^2   (integral corner at f_int)
%     u = -K xi = -[K1 K2 K3] [Xhat; xI; u[k-1]; u[k-2]]
%       K1 1x4 (estimated X), K2 1x1 (integrator), K3 1x2 (past inputs)
%
%   Estimator: steady-state Kalman filter on the 4-state X (dt.Ad, dt.Bd, dt.Cd),
%   current form:
%     Xhat[k]   = Xbar[k] + Lc (y[k] - Cd Xbar[k] - Dd u[k-2])
%     Xbar[k+1] = Ad Xhat[k] + Bd u[k]
%   error dynamics Ad - Lc Cd Ad. Process noise enters like the input (w in V):
%     Qw = (dist_g * m * g / kv)^2,   Rv = noise_std^2
%
%   Note: (Ad,Bd) / (As,Bs) / (Ad,Cd) each carry modes fixed at z = 0 because
%   x[k-1] is stored explicitly; LQR/LQE leave those at 0 (deadbeat).

arguments
    dt struct
    opts.z_max     (1,1) double = 1e-6     % m, Bryson max position error
    opts.u_max     (1,1) double = 20       % V, Bryson max control perturbation
    opts.f_int     (1,1) double = 20       % Hz, integral corner frequency
    opts.noise_std (1,1) double = 0.1e-6   % m, sensor noise std
    opts.dist_g    (1,1) double = 0.1      % disturbance force, fraction of m*g
    opts.m         (1,1) double = NaN      % kg, for Qw (default: from dt)
    opts.g         (1,1) double = 9.8      % m/s^2
    opts.V_min     (1,1) double = 0        % V, amplifier output limits
    opts.V_max     (1,1) double = Inf
end

m = opts.m;
if isnan(m), m = dt.kv / dt.B(2); end   % B(2) = kv / m

% ---------------- LQR ----------------
q_z = 1 / opts.z_max^2;
q_I = (2*pi*opts.f_int)^2 * q_z;
Q = diag([q_z, 0, 0, 0, q_I, 0, 0]);
R = 1 / opts.u_max^2;
[K, ~, poles_reg] = dlqr(dt.As, dt.Bs, Q, R);

% ---------------- LQE (current-form Kalman) ----------------
Qw = (opts.dist_g * m * opts.g / dt.kv)^2;   % V^2, input-equivalent disturbance
Rv = opts.noise_std^2;                       % m^2
G  = dt.Bd;
P  = idare(dt.Ad', dt.Cd', G*Qw*G', Rv);     % a-priori error covariance
Lc = P * dt.Cd' / (dt.Cd * P * dt.Cd' + Rv); % innovation gain (4x1)

% ---------------- pack ----------------
ctrl.T     = dt.T;
ctrl.Td    = dt.Td;
ctrl.z_ref = dt.z_ref;
ctrl.V0    = dt.V0;
ctrl.Ad = dt.Ad;  ctrl.Bd = dt.Bd;  ctrl.Cd = dt.Cd;  ctrl.Dd = dt.Dd;
ctrl.Q  = Q;   ctrl.R  = R;
ctrl.Qw = Qw;  ctrl.Rv = Rv;
ctrl.K  = K;
ctrl.K1 = K(1:4);
ctrl.K2 = K(5);
ctrl.K3 = K(6:7);
ctrl.Lc = Lc;
ctrl.P  = P;
ctrl.poles_reg = poles_reg;                          % eig(As - Bs K)
ctrl.poles_est = eig(dt.Ad - Lc * dt.Cd * dt.Ad);    % current estimator
ctrl.V_min = opts.V_min;
ctrl.V_max = opts.V_max;
end
