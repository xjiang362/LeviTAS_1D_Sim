function ctrl = controller_design_naive_place(dt, opts)
%CONTROLLER_DESIGN_NAIVE_PLACE Pole-placement design that ignores the delay.
%   ctrl = controller_design_naive_place(dt)       dt = plant_dt_naive(p)
%   ctrl = controller_design_naive_place(dt, f_reg=..., f_int=..., f_est=...)
%
%   Design model (plant_dt_naive):  x[k+1] = AD x + BD u,  y = CD x,
%   integrator sigma[k+1] = sigma[k] + T (y[k] - r[k]).
%
%   Poles are placed at s = -2*pi*f and mapped with z = exp(s*T):
%     regulator  eig(As - Bs [K1 K2]) : 2 at f_reg, 1 at f_int
%     estimator  2 poles at f_est:
%       current    E_c = AD - L CD AD  ->  L = acker(AD', (CD AD)', poles)'
%       prediction E_p = AD - L CD     ->  L = acker(AD', CD', poles)'
%   Choose with estimator='current' (default) or estimator='prediction'.
%
%   controller_step integrates xI = -sigma, so the stored integrator gain is
%   ctrl.K2 = -K2 (same control law u = -K1 xhat - K2 sigma). Fields are
%   compatible with controller_step / controller_init (Dd = 0, K3 = [0 0]).

arguments
    dt struct
    opts.f_reg (1,1) double = 200    % Hz, regulator poles (x2)
    opts.f_int (1,1) double = 200    % Hz, integrator pole
    opts.f_est (1,1) double = 500    % Hz, estimator poles (x2)
    opts.estimator (1,:) char {mustBeMember(opts.estimator, {'current','prediction'})} = 'current'
    opts.V_min (1,1) double = 0      % V, amplifier output limits
    opts.V_max (1,1) double = 85
end

T  = dt.T;
AD = dt.AD;  BD = dt.BD;  CD = dt.CD;

z_reg = exp(-2*pi*[opts.f_reg, opts.f_reg, opts.f_int]*T);
z_est = exp(-2*pi*[opts.f_est, opts.f_est]*T);

% ---------------- regulator ----------------
K  = acker(dt.As, dt.Bs, z_reg);       % u = -K1 xhat - K2 sigma
K1 = K(1:2);
K2 = K(3);

% ---------------- estimator ----------------
if strcmp(opts.estimator, 'current')
    L = acker(AD', (CD*AD)', z_est)';
    E = AD - L*CD*AD;
else
    L = acker(AD', CD', z_est)';
    E = AD - L*CD;
end

% ---------------- pack (controller_step compatible) ----------------
ctrl.T     = T;
ctrl.Td    = 0;                        % design assumption
ctrl.z_ref = dt.z_ref;
ctrl.V0    = dt.V0;
ctrl.Ad = AD;  ctrl.Bd = BD;  ctrl.Cd = CD;  ctrl.Dd = 0;
ctrl.K1 = K1;
ctrl.K2 = -K2;                         % controller_step uses xI = -sigma
ctrl.K3 = [0 0];
ctrl.K_sigma = K2;                     % gain on sigma as in the write-up
ctrl.Lc = L;
ctrl.estimator = opts.estimator;
ctrl.z_reg = z_reg;
ctrl.z_est = z_est;
ctrl.poles_reg = eig(dt.As - dt.Bs*K);
ctrl.poles_est = eig(E);
ctrl.Acl = dt.closed_loop(K1, K2, L, opts.estimator);   % [x; sigma; ehat]
ctrl.V_min = opts.V_min;
ctrl.V_max = opts.V_max;
end
