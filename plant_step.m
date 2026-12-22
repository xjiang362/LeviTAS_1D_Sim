function [x, contact] = plant_step(x, V, dt, p)
%PLANT_STEP Advance the plant by dt with voltage V held constant (zero-order hold).
%   [x, contact] = plant_step(x, V, dt, p)
%   Integrates with fixed-step RK4, splitting dt into sub-steps <= p.h_max.
%   If z reaches the electrode stop p.z_max, the mass is held there and
%   contact = true.

n = max(1, ceil(dt / p.h_max));
h = dt / n;
contact = false;
for k = 1:n
    k1 = plant_dynamics(x,            V, p);
    k2 = plant_dynamics(x + 0.5*h*k1, V, p);
    k3 = plant_dynamics(x + 0.5*h*k2, V, p);
    k4 = plant_dynamics(x + h*k3,     V, p);
    x  = x + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
    if x(1) >= p.z_max               % hit the electrode stop
        x = [p.z_max; min(x(2), 0)];
        contact = true;
    else
        contact = false;
    end
end
end
