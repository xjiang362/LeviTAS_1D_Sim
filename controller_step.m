function [V, cs, Xhat] = controller_step(cs, y, ctrl)
%CONTROLLER_STEP One ISR execution of the observer-based controller.
%   [V, cs, Xhat] = controller_step(cs, y, ctrl)
%
%   cs : controller state (see controller_init)
%          cs.Xbar : estimator state (perturbation about z_ref)
%          cs.xI   : integrator state, xI[k+1] = xI[k] - T*(y[k] - z_ref)
%          cs.u1   : u[k-1]
%          cs.u2   : u[k-2]
%   y  : delayed position measurement read at this ISR, y[k] = z(kT - Td)
%   V  : voltage to output (held until the next ISR)
%   Xhat : estimate used for the control law at this ISR
%
%   ctrl.estimator = 'current' (default) or 'prediction'.
%
%   Current estimator (y[k] used immediately):
%     1) Xhat = Xbar + Lc (y - Cd Xbar - Dd u[k-2])
%     2) u    = -K1 Xhat - K2 xI - K3 [u[k-1]; u[k-2]]
%     3) Xbar <- Ad Xhat + Bd u
%   Prediction estimator (u uses only data up to y[k-1]):
%     1) Xhat = Xbar
%     2) u    = -K1 Xhat - K2 xI - K3 [u[k-1]; u[k-2]]
%     3) Xbar <- Ad Xhat + Bd u + Lc (y - Cd Xhat - Dd u[k-2])
%   Both: xI <- xI - T (y - z_ref) (frozen while saturated), shift past inputs.

prediction = isfield(ctrl, 'estimator') && strcmpi(ctrl.estimator, 'prediction');

dy    = y - ctrl.z_ref;
innov = dy - ctrl.Cd * cs.Xbar - ctrl.Dd * cs.u2;
if prediction
    Xhat = cs.Xbar;
else
    Xhat = cs.Xbar + ctrl.Lc * innov;
end

u = -ctrl.K1 * Xhat - ctrl.K2 * cs.xI - ctrl.K3 * [cs.u1; cs.u2];

% Saturate the actual output; the model sees the applied u
V_unsat = ctrl.V0 + u;
V = min(max(V_unsat, ctrl.V_min), ctrl.V_max);
saturated = (V ~= V_unsat);
u = V - ctrl.V0;

if ~saturated                                   % conditional integration (anti-windup)
    cs.xI = cs.xI - ctrl.T * dy;
end
if prediction
    cs.Xbar = ctrl.Ad * Xhat + ctrl.Bd * u + ctrl.Lc * innov;
else
    cs.Xbar = ctrl.Ad * Xhat + ctrl.Bd * u;
end
cs.u2 = cs.u1;
cs.u1 = u;
end
