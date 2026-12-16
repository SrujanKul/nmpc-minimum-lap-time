% Chevrolet LT4, 8 speed
eng_rpm    = [1200 1600 2000 2400 2800 3200 3500 3600 3700 4000 4400 4800 5200 5600 6000 6200 6300 6400];
eng_torque = [450 500 550 590 630 635 650 656 650 640 630 625 600 585 555 545 535 525]*1.3558;   % lb-ft to Nm
gear_ratio = [4.56 2.97 2.08 1.69 1.27 1.00 0.85 0.65];
fd_ratio   = 2.85;
eta_dl     = 0.90;
R_w        = 0.33;

kd = 0;         % front share of drive force
kb = 0.6;       % front share of brake force (assumed)

% max wheel force vs speed, best gear
v_grid      = 0:0.5:120;
F_drive_max = zeros(size(v_grid));
for i = 1:numel(v_grid)
    rpm_g = v_grid(i)/R_w*gear_ratio*fd_ratio*60/(2*pi);
    rpm_g = max(rpm_g, eng_rpm(1));         % clutch slipping
    ok    = rpm_g <= eng_rpm(end);
    if any(ok)
        T_g = interp1(eng_rpm, eng_torque, rpm_g(ok));
        F_drive_max(i) = max(T_g.*gear_ratio(ok))*fd_ratio*eta_dl/R_w;
    end
end
