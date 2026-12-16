%% test_nmpc_casadi.m - checks before running the CasADi MPC in Simulink
% run AFTER the same scripts as the Simulink InitFcn:
%   addpath('data'); params_vehicle; params_powertrain; params_tire; load('track_monza.mat');

clear nmpc_casadi
fprintf('building the CasADi problem ... ');
tic; [f_fun, P] = nmpc_casadi('model'); fprintf('%.1f s\n', toc);

%% TEST 1: smoothed CasADi model = the same model with plain if / max / interp1, at a few states
% columns: straight, braking, braking + turning, slow chicane, near the finish line
x_test = [ 100  0     0     60  0    0;
           900  1     0.05  30  0.3  0.2;
          2500 -2    -0.03  40 -0.4 -0.3;
           935 -1     0.1   12  0.5  0.6;
          5785  0.5   0.01  70  0.1  0.02]';
u_test = [ 0      5000;
           0.02  -9000;
          -0.03 -12000;
           0.15   3000;
           0.005  4000]';
names = {'s_dot', 'ey_dot', 'epsi_dot', 'vx_dot', 'vy_dot', 'r_dot'};
for i = 1:size(x_test, 2)
    xd_cas = full(f_fun(x_test(:, i), u_test(:, i)));
    xd_old = car_model_old(x_test(:, i), u_test(:, i), P);
    fprintf('\ntest point %d:\n', i);
    for j = 1:6
        fprintf('  %-8s  casadi %12.5f   old %12.5f\n', names{j}, xd_cas(j), xd_old(j));
    end
end
% expected: the same to 3-4 digits (epsi_dot can differ a little: B-spline vs linear curvature)

%% TEST 2: one solve on the start straight
clear nmpc_casadi
x0 = [0.2; 0; 0; 60; 0; 0];
tic; [sw, fx] = nmpc_casadi(x0); t1 = toc;
fprintf('\nfirst solve: %.2f s (includes building), SW = %.2f deg, Fx = %.0f N\n', t1, sw, fx);
solve_log = evalin('base', 'nmpc_log');
fprintf('success = %d, IPOPT iterations = %d\n', solve_log(end, 2), solve_log(end, 3));
% expected: success = 1, SW about 0, Fx about +5 to +7 kN (full throttle)

%% TEST 3: 60 steps (6 s) closed loop with the old model as the plant (no Simulink)
x = x0;
fprintf('\n   t      s      ey     vx      SW       Fx   ok  iters  time\n');
for k = 1:60
    [sw, fx] = nmpc_casadi(x);
    u = [sw/P.steer_ratio*pi/180; fx];
    for i = 1:100                                   % plant: 100 Euler steps of 1 ms
        x = x + 0.001*car_model_old(x, u, P);
    end
    solve_log = evalin('base', 'nmpc_log');
    if mod(k, 5) == 0
        fprintf('%5.1f %7.1f %6.2f %6.1f %7.1f %8.0f   %d  %4d  %5.2f s\n', ...
                0.1*k, x(1), x(2), x(4), sw, fx, solve_log(end, 2), solve_log(end, 3), solve_log(end, 4));
    end
end
fprintf('mean solve time %.2f s, max %.2f s, failed solves %d of %d\n', ...
        mean(solve_log(2:end, 4)), max(solve_log(2:end, 4)), sum(solve_log(:, 2) == 0), size(solve_log, 1));
% expected: car accelerates along the straight (vx 60 -> about 70 m/s), ey stays small,
% all solves ok, solve time well below 1 s


%% the same model without smoothing, used as the reference and as the test plant
function xdot = car_model_old(x, u, P)
s = x(1); ey = x(2); epsi = x(3); vx = x(4); vy = x(5); r = x(6);
delta = u(1); Fx = u(2);
F_drag = 0.5*P.rho*P.Cd*P.A*vx^2;
F_down_f = 0.5*P.rho*P.Clf*P.A*vx^2;
F_down_r = 0.5*P.rho*P.Clr*P.A*vx^2;
F_roll = P.fr*P.m*P.g;
if Fx > 0
    Fx_front = P.kd*Fx;  Fx_rear = (1 - P.kd)*Fx;
else
    Fx_front = P.kb*Fx;  Fx_rear = (1 - P.kb)*Fx;
end
ax = (Fx - F_drag - F_roll)/P.m;
Fz_front = P.m*P.g*P.lr/P.L + F_down_f - P.m*P.h*ax/P.L;
Fz_rear  = P.m*P.g*P.lf/P.L + F_down_r + P.m*P.h*ax/P.L;
Fmax_front = P.mu*Fz_front*(1 + P.eps_f*Fz_front/(2*P.Fz0));
Fmax_rear  = P.mu*Fz_rear *(1 + P.eps_r*Fz_rear /(2*P.Fz0));
vx_safe = max(vx, 1);
alpha_f = (vy + P.lf*r)/vx_safe - delta;
alpha_r = (vy - P.lr*r)/vx_safe;
Fy0_front = -Fmax_front*sin(P.Cf*atan(P.Bf*alpha_f - P.Ef*(P.Bf*alpha_f - atan(P.Bf*alpha_f))));
Fy0_rear  = -Fmax_rear *sin(P.Cr*atan(P.Br*alpha_r - P.Er*(P.Br*alpha_r - atan(P.Br*alpha_r))));
Fy_front = Fy0_front*sqrt(max(0, 1 - (Fx_front/Fmax_front)^2));
Fy_rear  = Fy0_rear *sqrt(max(0, 1 - (Fx_rear /Fmax_rear )^2));
kappa = interp1(P.s_ref, P.kappa_ref, mod(s, P.L_track), 'linear', 'extrap');
s_dot    = (vx*cos(epsi) - vy*sin(epsi))/(1 - kappa*ey);
ey_dot   = vx*sin(epsi) + vy*cos(epsi);
epsi_dot = r - kappa*s_dot;
vx_dot   = (Fx_rear + Fx_front*cos(delta) - Fy_front*sin(delta) - F_drag - F_roll)/P.m + vy*r;
vy_dot   = (Fy_rear + Fx_front*sin(delta) + Fy_front*cos(delta))/P.m - vx*r;
r_dot    = (P.lf*(Fx_front*sin(delta) + Fy_front*cos(delta)) - P.lr*Fy_rear)/P.Iz;
xdot = [s_dot; ey_dot; epsi_dot; vx_dot; vy_dot; r_dot];
end
