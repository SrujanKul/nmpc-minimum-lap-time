%% track_setup.m - raw centre line -> track data
% only needed to rebuild data/track_monza.mat; needs the data folder on the path
% the half width is the mean of the left and right width, so both edges sit at the same offset
file  = 'Track_Master.xlsx';
sheet = 'Monza';
ds    = 1;                                  % [m] point spacing

raw = readmatrix(file, 'Sheet', sheet, 'Range', 'D3');
x = [raw(:,1); raw(1,1)];                   % close the loop
y = [raw(:,2); raw(1,2)];
w = (raw(:,3) + raw(:,4))/2;  w = [w; w(1)];  % same width both sides

% distance along the track
s_raw   = [0; cumsum(hypot(diff(x), diff(y)))];
L_track = s_raw(end);

% resample every ds metres
N     = round(L_track/ds);
h     = L_track/N;
s_ref = (0:N-1)'*h;
X_ref = interp1(s_raw, x, s_ref, 'spline');
Y_ref = interp1(s_raw, y, s_ref, 'spline');
w_ref = interp1(s_raw, w, s_ref);

% heading and curvature
dX  = (circshift(X_ref,-1) - circshift(X_ref,1))/(2*h);
dY  = (circshift(Y_ref,-1) - circshift(Y_ref,1))/(2*h);
ddX = (circshift(X_ref,-1) - 2*X_ref + circshift(X_ref,1))/h^2;
ddY = (circshift(Y_ref,-1) - 2*Y_ref + circshift(Y_ref,1))/h^2;

psi_ref   = unwrap(atan2(dY, dX));
kappa_ref = (dX.*ddY - dY.*ddX)./(dX.^2 + dY.^2).^1.5;

% track edges
X_left  = X_ref - w_ref.*sin(psi_ref);   Y_left  = Y_ref + w_ref.*cos(psi_ref);
X_right = X_ref + w_ref.*sin(psi_ref);   Y_right = Y_ref - w_ref.*cos(psi_ref);

figure; plot(X_ref, Y_ref, 'k--', X_left, Y_left, 'b', X_right, Y_right, 'r'); axis equal; grid on
figure; plot(s_ref, kappa_ref); grid on; xlabel('s [m]'); ylabel('\kappa [1/m]')

% row vectors for Simulink
s_ref = s_ref'; X_ref = X_ref'; Y_ref = Y_ref'; psi_ref = psi_ref'; kappa_ref = kappa_ref'; w_ref = w_ref';
