%% plot_results.m - run after the simulation
d  = out.log;
t  = d(:,1);   X  = d(:,2);   Y  = d(:,3);
s  = d(:,4);   ey = d(:,5);   vx = d(:,6);
sw = d(:,7);   Fx = d(:,8);
ax = d(:,9);   ay = d(:,10);
af = d(:,11);  ar = d(:,12);

w = interp1(s_ref, w_ref, mod(s, L_track), 'nearest', 'extrap') - 0.5;

% 1) path on the track, colour = speed
figure
plot(X_left, Y_left, 'k', X_right, Y_right, 'k', X_ref, Y_ref, 'k:'); hold on
scatter(X, Y, 6, vx*3.6, 'filled'); colorbar
axis equal; grid on; title('Path (colour = speed, km/h)')

% 2) everything against distance
figure
subplot(4,1,1); plot(s, vx*3.6);                       grid on; ylabel('v [km/h]')
subplot(4,1,2); plot(s, ey, s, w, 'r--', s, -w, 'r--'); grid on; ylabel('e_y [m]')
subplot(4,1,3); plot(s, sw);                           grid on; ylabel('SW [deg]')
subplot(4,1,4); plot(s, Fx/1000);                      grid on; ylabel('F_x [kN]'); xlabel('s [m]')

% 3) g-g diagram
figure
plot(ay/9.81, ax/9.81, '.'); axis equal; grid on
xlabel('a_y [g]'); ylabel('a_x [g]'); title('g-g diagram')

% 4) slip angles
figure
plot(s, af, s, ar); hold on
yline(0.086, 'b--'); yline(-0.086, 'b--'); yline(0.093, 'r--'); yline(-0.093, 'r--')
grid on; xlabel('s [m]'); ylabel('slip [rad]'); legend('\alpha_f', '\alpha_r')
