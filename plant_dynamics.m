function xdot = plant_dynamics(x, V, p)
%PLANT_DYNAMICS Continuous-time state derivative of the levitation plant.
%   xdot = plant_dynamics(x, V, p)
%   x = [z; z_dot] (m, m/s), V = electrode voltage (V), p = plant_params().

z  = x(1);
zd = x(2);
Fe = p.eps0 * p.A * V^2 / (2 * (p.g0 - z)^2);
zdd = (Fe - p.m * p.g - p.c * zd) / p.m;
xdot = [zd; zdd];
end
