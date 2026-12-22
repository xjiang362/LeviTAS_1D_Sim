function dt = plant_dt_naive(p, T)
%PLANT_DT_NAIVE Discrete-time plant for the delay-ignoring (naive) design.
%   dt = plant_dt_naive(p)       ISR period T taken from plant_dt(p)
%   dt = plant_dt_naive(p, T)
%
%   ZOH discretization, measurement delay ignored:
%       x[k+1] = AD x[k] + BD u[k],   y[k] = CD x[k]
%       AD = e^{AT},  BD = int_0^T e^{A tau} dtau B,  CD = C
%
%   Integrator:  sigma[k+1] = sigma[k] + T (y[k] - r[k])
%   Regulator design model, xi = [x; sigma]:
%       xi[k+1] = As xi[k] + Bs u[k] + [0; -T] r[k]
%       As = [AD 0; T CD 1],   Bs = [BD; 0]
%
%   Estimators (L from the estimator design):
%     current   : xhat[k] = xbar[k] + L (y[k] - CD xbar[k]),  E_c = AD - L CD AD
%     prediction: xhat[k+1] = AD xhat + BD u + L (y - CD xhat), E_p = AD - L CD
%
%   Closed loop on the design model, u = -K1 xhat - K2 sigma, ehat = x - xhat:
%       [x; sigma; ehat][k+1] = Acl [x; sigma; ehat][k]
%       Acl = [AD - BD K1,  -BD K2,  BD K1;
%              T CD,         1,      0;
%              0,            0,      E_{c/p}]
%   built by  Acl = dt.closed_loop(K1, K2, L, 'current' | 'prediction').
%
%   u is the voltage perturbation about V0, x = [z; z_dot] (linearized at z = 0).

if nargin < 2
    T = plant_dt(p).T;              % single source for the ISR period
end

% Continuous-time linearized plant
[A, B, V0] = linearize_plant(p);
C = [1 0];
n = size(A, 1);

% ZOH:  expm([A B; 0 0]*T) = [AD BD; 0 1]
M  = expm([A, B; zeros(1, n+1)] * T);
AD = M(1:n, 1:n);
BD = M(1:n, n+1);
CD = C;

% Regulator design model with integrator
As = [AD,   zeros(n, 1);
      T*CD, 1];
Bs = [BD; 0];

dt.T  = T;   dt.Td = 0;               % delay ignored by design
dt.z_ref = 0;  dt.V0 = V0;
dt.A  = A;   dt.B  = B;   dt.C  = C;  % continuous-time
dt.AD = AD;  dt.BD = BD;  dt.CD = CD; % ZOH, no delay
dt.As = As;  dt.Bs = Bs;              % regulator model [x; sigma]
dt.kv = B(2) * p.m;                   % N/V, force per volt at V0
dt.closed_loop = @(K1, K2, L, type) closed_loop(AD, BD, CD, T, K1, K2, L, type);
end

% -------------------------------------------------------------------------
function Acl = closed_loop(AD, BD, CD, T, K1, K2, L, type)
%CLOSED_LOOP Design-model closed loop [x; sigma; ehat] (see plant_dt_naive).
n = size(AD, 1);
switch lower(type)
    case 'current',    E = AD - L * CD * AD;
    case 'prediction', E = AD - L * CD;
    otherwise, error('plant_dt_naive:type', 'type must be ''current'' or ''prediction''.');
end
K1 = K1(:).';  L = L(:);
Acl = [AD - BD*K1,   -BD*K2,       BD*K1;
       T*CD,          1,           zeros(1, n);
       zeros(n, n),   zeros(n, 1), E];
end
