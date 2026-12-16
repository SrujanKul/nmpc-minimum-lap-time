
% Engine: Chevy LT4

% engine
eng_rpm    = [1200 1600 2000 2400 2800 3200 3500 3600 3700 4000 4400 4800 5200 5600 6000 6200 6300 6400];  % [rpm]
eng_torque = [450 500 550 590 630 635 650 656 650 640 630 625 600 585 555 545 535 525]*1.3558;      % [Nm]
gear_ratio = [4.56 2.97 2.08 1.69 1.27 1.00 0.85 0.65];
fd_ratio   = 2.85;      % final drive ratio

% driveline
eta_dl     = 0.90;      % driveline efficiency
R_w        = 0.33;      % wheel radius for 13 inch tires

% drive / brake split
kd = 0;                 % front share of drive force (rear-wheel drive)
kb = 0.6;               % front share of brake force, ASSUMED

% max drive force at the wheels vs speed, best gear at every speed
v_grid      = 0:0.5:120;                % [m/s]
F_drive_max = zeros(size(v_grid));      % [N]
for i = 1:numel(v_grid)
    rpm_g = v_grid(i)/R_w*gear_ratio*fd_ratio*60/(2*pi);   % engine rpm in each gear
    rpm_g = max(rpm_g, eng_rpm(1));                        % below 1200 rpm: clutch slips
    ok    = rpm_g <= eng_rpm(end);                         % gears that do not over-rev
    if any(ok)
        T_g = interp1(eng_rpm, eng_torque, rpm_g(ok));
        F_drive_max(i) = max(T_g.*gear_ratio(ok))*fd_ratio*eta_dl/R_w;
    end
end
