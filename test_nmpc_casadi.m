% 6 s closed loop without Simulink, starting on the main straight
% the prediction model is also used as the plant
clear nmpc_casadi
addpath('data');
params_vehicle; params_powertrain; params_tire;
load('track_monza.mat');

[f, P] = nmpc_casadi('model');
x = [0.2; 0; 0; 60; 0; 0];

for k = 1:60
    [SW, Fx] = nmpc_casadi(x);
    u = [SW/steer_ratio*pi/180; Fx];
    for i = 1:100
        x = x + 0.001*full(f(x, u));
    end
    if mod(k, 10) == 0
        fprintf('t = %.0f s  s = %5.1f m  ey = %5.2f m  vx = %.1f m/s\n', 0.1*k, x(1), x(2), x(4));
    end
end
fprintf('%d of %d solves converged, mean solve time %.2f s\n', sum(nmpc_log(:,2)), size(nmpc_log,1), mean(nmpc_log(:,4)));
