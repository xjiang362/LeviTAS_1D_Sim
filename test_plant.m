%TEST_PLANT Sanity checks for the open-loop levitation plant.
p = plant_params();
[A, B, V0] = linearize_plant(0, p);
lam = max(real(eig(A)));
fprintf('V0 = %.4f V\n', V0);
fprintf('unstable pole = %.1f rad/s (%.1f Hz), B(2) = %.4f\n', lam, lam/2/pi, B(2));

dt = 1e-4;  % "controller" sample period

% 1) Hold at equilibrium voltage for 10 ms -> should stay at z = 0
x = [0; 0];
for k = 1:100, x = plant_step(x, V0, dt, p); end
fprintf('hold @V0 for 10 ms:   z = %.3e m\n', x(1));

% 2) 1 nm push, 3 ms -> should match linear growth cosh(lam*t)
x = [1e-9; 0];
for k = 1:30, x = plant_step(x, V0, dt, p); end
fprintf('1 nm push after 3 ms: z = %.4e m (linear pred %.4e)\n', x(1), 1e-9*cosh(lam*3e-3));

% 3) Over-voltage -> should snap to the electrode stop
x = [0; 0];
for k = 1:200, [x, contact] = plant_step(x, 1.2*V0, dt, p); end
fprintf('1.2*V0 for 20 ms:     z = %.4e m, contact = %d\n', x(1), contact);
