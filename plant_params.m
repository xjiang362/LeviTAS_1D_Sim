function p = plant_params()
%PLANT_PARAMS Parameters of the 1-DOF electrostatic levitation plant (SI units).
%
%   m z'' + c z' = F_e - m g,   F_e = eps0*A*V^2 / (2*(g0 - z)^2)
%
%   z is the displacement toward the electrode (gap = g0 - z).

p.m       = 30e-6;           % kg (30 mg)
p.g       = 9.8;             % m/s^2
p.c       = 0;               % N*s/m, damping
p.g0      = 25e-6;           % m, nominal gap at equilibrium position
p.g_rest  = 30e-6;
p.A       = 24e-6;            % m^2, electrode area  (PLACEHOLDER - set to your device)
p.eps0    = 8.85e-12;% F/m
p.gap_min = 0.1e-6;          % m, hard stop: smallest allowed gap
p.z_max   = p.g0 - p.gap_min;% m, position of the electrode stop
p.h_max   = 1e-6;            % s, max internal RK4 step (open-loop pole ~1 ms)
end
