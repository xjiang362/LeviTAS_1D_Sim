function cs = controller_init(Xbar0)
%CONTROLLER_INIT Initial controller state for controller_step.
%   cs = controller_init()        estimator, integrator and past inputs start at zero
%   cs = controller_init(Xbar0)   estimator starts at Xbar0 = [x[0]; x[-1]] (4x1)
if nargin < 1, Xbar0 = zeros(4, 1); end
cs.Xbar = Xbar0(:);
cs.xI   = 0;
cs.u1   = 0;
cs.u2   = 0;
end
