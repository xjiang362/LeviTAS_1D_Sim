function [V, cs, xhat] = controller_step_naive(cs, y, ctrl)
%CONTROLLER_STEP_NAIVE One ISR of the naive (delay-ignoring) controller.
%   [V, cs, xhat] = controller_step_naive(cs, y, ctrl)
%
%   cs   : controller state, start with cs = struct('xbar', [0;0], 'sigma', 0)
%   y    : position measurement at this ISR (m)
%   ctrl : from controller_design_naive_place
%   V    : voltage to output (held until the next ISR)
%   xhat : estimate used by the control law (for logging)
%
%   Current estimator:
%     xhat[k]   = xbar[k] + L (y[k] - CD xbar[k])
%     u[k]      = -K1 xhat[k] - K2 sigma[k]
%     xbar[k+1] = AD xhat[k] + BD u[k]
%   Prediction estimator:
%     xhat[k]   = xbar[k]
%     u[k]      = -K1 xhat[k] - K2 sigma[k]
%     xbar[k+1] = AD xhat[k] + BD u[k] + L (y[k] - CD xhat[k])
%   Integrator:  sigma[k+1] = sigma[k] + T (y[k] - r),  r = ctrl.z_ref
%   Output:      V = V0 + u, clipped to [V_min, V_max]; sigma is frozen
%                while clipped (anti-windup).

AD = ctrl.Ad;  BD = ctrl.Bd;  CD = ctrl.Cd;
L  = ctrl.Lc;  K1 = ctrl.K1;  K2 = ctrl.K_sigma;

innov = y - ctrl.z_ref - CD * cs.xbar;
if strcmp(ctrl.estimator, 'current')
    xhat = cs.xbar + L * innov;
else
    xhat = cs.xbar;
end

u = -K1 * xhat - K2 * cs.sigma;

V = min(max(ctrl.V0 + u, ctrl.V_min), ctrl.V_max);
if V == ctrl.V0 + u                              % not clipped
    cs.sigma = cs.sigma + ctrl.T * (y - ctrl.z_ref);
end
u = V - ctrl.V0;                                 % applied input

cs.xbar = AD * xhat + BD * u;
if strcmp(ctrl.estimator, 'prediction')
    cs.xbar = cs.xbar + L * innov;
end
end
