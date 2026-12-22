function [A, B, V0] = linearize_plant(p)
%LINEARIZE_PLANT Linear model about (z = 0, V0):  dx' = A dx + B dV.
%   [A, B, V0] = linearize_plant(p)

V0 = sqrt(2 * p.m * p.g * p.g0^2 / (p.eps0 * p.A));
k_e = p.eps0 * p.A * V0^2 / p.g0^3;   % dF/dz (negative stiffness -> unstable)
k_v = p.eps0 * p.A * V0   / p.g0^2;   % dF/dV
A = [0, 1; k_e/p.m, -p.c/p.m];
B = [0; k_v/p.m];
end
