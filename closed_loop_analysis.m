function cl = closed_loop_analysis(dt, ctrl)
%CLOSED_LOOP_ANALYSIS Linear closed loop of a controller on the TRUE delayed plant.
%   cl = closed_loop_analysis(dt, ctrl)
%
%   dt   : true plant from plant_dt (measurement delay Td, y = Cd X + Dd u[k-2])
%   ctrl : from controller_design or controller_design_nodelay
%
%   Returns
%     cl.eig     closed-loop eigenvalues (z-plane), sorted by |z| descending
%     cl.stable  all |z| < 1
%     cl.GM      gain margins (loop broken at the plant input)
%     cl.PM      phase margins (deg)
%     cl.Kc, cl.P  controller (y -> u) and plant (u -> y) as DT ss objects
%   Saturation and anti-windup are not included (linear analysis).

T  = dt.T;
n  = size(ctrl.Ad, 1);
Ad = ctrl.Ad;  Bd = ctrl.Bd;  Cd = ctrl.Cd;  Dd = ctrl.Dd;
Lc = ctrl.Lc;  K1 = ctrl.K1;  K2 = ctrl.K2;  K3 = ctrl.K3;

% Controller states [Xbar; xI; u[k-1]; u[k-2]], input y, output u (see controller_step)
if isfield(ctrl, 'estimator') && strcmpi(ctrl.estimator, 'prediction')
    % u = -K1 Xbar - ...;  Xbar+ = Ad Xbar + Bd u + Lc (y - Cd Xbar - Dd u[k-2])
    Cu = [-K1, -K2, -K3(1), -K3(2)];
    Du = 0;
    Ac = [Ad - Lc*Cd + Bd*Cu(1:n), Bd*Cu(n+1), Bd*Cu(n+2), Bd*Cu(n+3) - Lc*Dd;
          zeros(1,n),              1,          0,          0;
          Cu;
          zeros(1,n),              0,          1,          0];
    Bc = [Lc; -T; Du; 0];
else
    % current: Xhat = (I - Lc Cd) Xbar - Lc Dd u[k-2] + Lc y
    E  = eye(n) - Lc*Cd;
    Cu = [-K1*E, -K2, -K3(1), -K3(2) + K1*Lc*Dd];
    Du = -K1*Lc;
    Ac = [Ad*E + Bd*Cu(1:n), Bd*Cu(n+1), Bd*Cu(n+2), Bd*Cu(n+3) - Ad*Lc*Dd;
          zeros(1,n),        1,          0,          0;
          Cu;
          zeros(1,n),        0,          1,          0];
    Bc = [Ad*Lc + Bd*Du; -T; Du; 0];
end
Kc = ss(Ac, Bc, Cu, Du, T);

% True plant: states [X; u[k-1]; u[k-2]], y = Cd X + Dd u[k-2]
P = ss([dt.Ad, zeros(4,2); zeros(1,6); zeros(1,4), 1, 0], ...
       [dt.Bd; 1; 0], [dt.Cd, 0, dt.Dd], 0, T);

CL = feedback(P, Kc, +1);                 % u = Kc*y (sign already in Kc)
e  = eig(CL);
[~, i] = sort(abs(e), 'descend');
cl.eig    = e(i);
cl.stable = all(abs(e) < 1);
mg = allmargin(-Kc * P);                  % negative-feedback loop transfer
cl.GM = mg.GainMargin;
cl.PM = mg.PhaseMargin;
cl.Kc = Kc;
cl.P  = P;
end
