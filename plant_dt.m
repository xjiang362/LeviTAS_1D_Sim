function dt = plant_dt(p, z_ref)
%PLANT_DT Discrete-time linear plant with total measurement delay Td = T + td.
%   dt = plant_dt(p)                    linearize about z_ref = 0
%   dt = plant_dt(p, z_ref, T=..., Td=...)
%
%   The sensor reading available at ISR k is y[k] = C x(kT - Td), with
%   Td = T + td, 0 <= td <= T  (one whole ISR period + fractional delay td).
%
%   1) ZOH discretization of the linearized plant:  x[k+1] = AD x[k] + BD u[k]
%   2) State augmentation with the previous state, X[k] = [x[k]; x[k-1]]:
%        X[k+1] = Ad X[k] + Bd u[k],   Ad = [AD 0; I 0],  Bd = [BD; 0]
%   3) Fractional delay: run x back by td from (k-1)T. On [(k-1)T - td, (k-1)T]
%      the applied input is u[k-2], so
%        x((k-1)T - td) = e^{-A td} x[k-1] - int_0^td e^{-A tau} dtau B u[k-2]
%      giving
%        y[k] = Cd X[k] + Dd u[k-2]
%        Cd = [0  C e^{-A td}],   Dd = -C int_0^td e^{-A tau} B dtau
%
%   4) Regulator model with integral action and past inputs (7 states),
%        xi[k] = [X[k]; xI[k]; u[k-1]; u[k-2]]
%        xI[k+1] = xI[k] - T y[k] = xI[k] - T (Cd X[k] + Dd u[k-2])
%        xi[k+1] = As xi[k] + Bs u[k]
%        As = [ Ad    0   0   0    ]     Bs = [Bd; 0; 1; 0]
%             [-T Cd  1   0  -T Dd ]
%             [ 0     0   0   0    ]
%             [ 0     0   1   0    ]
%
%   u is the voltage perturbation about V0, x = [z - z_ref; z_dot].

if nargin < 2, z_ref = 0; end

T  = 350e-6;
Td = 500e-6;
td = Td - T;                         % fractional delay
if td < 0 || td > T
    error('plant_dt:delay', 'Need T <= Td <= 2T (got T = %g, Td = %g).', T, Td);
end

% Continuous-time linearized plant
[A, B, V0] = linearize_plant(p);
C = [1 0];
n = size(A, 1);

% 1) ZOH discretization
sysd = c2d(ss(A, B, C, 0), T, 'zoh');
AD = sysd.A;
BD = sysd.B;

% 2) Augment with x[k-1]
Ad = [AD, zeros(n); eye(n), zeros(n)];
Bd = [BD; zeros(n, 1)];

% 3) Fractional-delay output map
%    expm([-A B; 0 0]*td) = [e^{-A td}, int_0^td e^{-A tau} dtau B; 0, 1]
M  = expm([-A, B; zeros(1, n+1)] * td);
Cd = [zeros(1, n), C * M(1:n, 1:n)];
Dd = -C * M(1:n, n+1);

% 4) Regulator model: [X; xI; u[k-1]; u[k-2]]
nX = 2*n;
As = [Ad,          zeros(nX,1), zeros(nX,1), zeros(nX,1);
      -T*Cd,       1,           0,           -T*Dd;
      zeros(1,nX), 0,           0,           0;
      zeros(1,nX), 0,           1,           0];
Bs = [Bd; 0; 1; 0];

dt.T  = T;   dt.Td = Td;   dt.td = td;
dt.z_ref = z_ref;  dt.V0 = V0;
dt.A  = A;   dt.B  = B;   dt.C  = C;      % continuous-time
dt.AD = AD;  dt.BD = BD;                  % ZOH, no delay
dt.Ad = Ad;  dt.Bd = Bd;                  % augmented (4 states)
dt.Cd = Cd;  dt.Dd = Dd;                  % y[k] = Cd X[k] + Dd u[k-2]
dt.As = As;  dt.Bs = Bs;                  % regulator model (7 states)
dt.kv = B(2) * p.m;                       % N/V, force per volt at V0
end
