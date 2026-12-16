function [SW_deg, Fx_cmd] = nmpc_casadi(xin)
% NMPC for minimum lap time, called from AOCPModel.slx every 0.1 s
% xin = [s; ey; epsi; vx; vy; r]
% run "clear nmpc_casadi" after changing anything in the setup part
persistent P opti X U slack x0_p u0_p F_near F_far f X_old U_old u_last lam LOG

if isempty(P)
    % parameters from the workspace
    names = {'m','Iz','lf','lr','L','h','g','rho','A','Cd','Clf','Clr','fr','kd','kb', ...
             'mu','Fz0','eps_f','eps_r','Bf','Cf','Ef','Br','Cr','Er','v_grid','F_drive_max', ...
             's_ref','kappa_ref','w_ref','L_track','SW_lock','steer_ratio'};
    for i = 1:numel(names)
        P.(names{i}) = evalin('base', names{i});
    end

    % horizon: 10 steps of 0.1 s + 15 steps of 0.2 s = 4 s
    P.N  = 25;
    P.Nf = 10;
    P.Ts = [0.1*ones(1, P.Nf), 0.2*ones(1, P.N - P.Nf)];
    dt   = 0.004;                   % 0.01 was unstable at low speed

    % weights
    q_delta = 400;
    q_Fx    = 0.04;
    q_slack = 100;
    margin  = 0.5;                  % [m] to the track edge

    % track repeated 3 times so the horizon can cross the finish line
    s3 = [P.s_ref(:) - P.L_track; P.s_ref(:); P.s_ref(:) + P.L_track];
    P.kappa = casadi.interpolant('kap', 'bspline', {s3}, repmat(P.kappa_ref(:), 3, 1));
    w_fun   = casadi.interpolant('w',   'bspline', {s3}, repmat(P.w_ref(:), 3, 1));
    F_eng   = casadi.interpolant('eng', 'bspline', {P.v_grid(:)}, P.F_drive_max(:));

    % prediction model, Euler
    x = casadi.MX.sym('x', 6);
    u = casadi.MX.sym('u', 2);
    f = casadi.Function('f', {x, u}, {car_model(x, u, P)});
    xk = x;
    for i = 1:50
        xk = xk + dt*f(xk, u);
        if i == 25
            x_half = xk;
        end
    end
    F_near = casadi.Function('F', {x, u}, {x_half});
    F_far  = casadi.Function('F_far', {x, u}, {xk, x_half});

    % multiple shooting, U = [delta (rad); Fx (kN)]
    opti  = casadi.Opti();
    X     = opti.variable(6, P.N + 1);
    U     = opti.variable(2, P.N);
    slack = opti.variable();
    x0_p  = opti.parameter(6, 1);
    u0_p  = opti.parameter(2, 1);

    opti.subject_to(X(:, 1) == x0_p);
    X_mid = cell(1, P.N);
    for k = 1:P.N
        uk = [U(1, k); 1000*U(2, k)];
        if k <= P.Nf
            opti.subject_to(X(:, k+1) == F_near(X(:, k), uk));
        else
            [x_next, X_mid{k}] = F_far(X(:, k), uk);
            opti.subject_to(X(:, k+1) == x_next);
        end
    end

    % cost
    vs     = safe_speed(P);
    vs_fun = casadi.interpolant('vs', 'bspline', {s3}, repmat(vs, 3, 1));
    v_tail = 0:90;
    D_tail = tail_distance(P, vs, v_tail);
    D_fun  = casadi.interpolant('tail', 'linear', {s3, v_tail}, reshape(repmat(D_tail, 3, 1), [], 1));

    J = -(X(1, P.N+1) - X(1, 1));
    u_prev = u0_p;
    for k = 1:P.N
        J = J + q_delta*(U(1, k) - u_prev(1))^2 + q_Fx*(U(2, k) - u_prev(2))^2;
        u_prev = U(:, k);
    end
    J = J + q_slack*slack + 10*q_slack*slack^2;
    J = J - D_fun([X(1, P.N+1); fmin(fmax(X(4, P.N+1), 0), 90)]);
    opti.minimize(J);

    % input limits
    delta_max = P.SW_lock/P.steer_ratio*pi/180;
    [Ff, Fr]  = axle_grip(90, P);
    Fx_min    = -min(Ff/P.kb, Fr/(1 - P.kb));
    Fx_max    = max(P.F_drive_max);
    opti.subject_to(U(1, :) >= -delta_max);
    opti.subject_to(U(1, :) <=  delta_max);
    opti.subject_to(U(2, :) >=  Fx_min/1000);
    opti.subject_to(U(2, :) <=  Fx_max/1000);
    opti.subject_to(slack >= 0);
    opti.subject_to(slack <= 1);

    % slip angle limits, 90% of the tyre peak
    a = 0:0.0001:0.3;
    [~, i_f] = max(sin(P.Cf*atan(P.Bf*a - P.Ef*(P.Bf*a - atan(P.Bf*a)))));
    [~, i_r] = max(sin(P.Cr*atan(P.Br*a - P.Er*(P.Br*a - atan(P.Br*a)))));
    af_max = 0.9*a(i_f);
    ar_max = 0.9*a(i_r);

    for k = 1:P.N
        xk = X(:, k+1);
        Fx = 1000*U(2, k);

        % track limits
        w = w_fun(xk(1)) - margin*min(1, k/5);
        opti.subject_to((xk(2) - w)/w <= slack);
        opti.subject_to((-xk(2) - w)/w <= slack);

        if k == P.N
            opti.subject_to((xk(4) - vs_fun(xk(1)))/30 <= 0);
        end

        [af, ar, vx] = slip_angles(xk, U(1, k), P);
        opti.subject_to(af/af_max <= 1);
        opti.subject_to(af/af_max >= -1);
        opti.subject_to(ar/ar_max <= 1);
        opti.subject_to(ar/ar_max >= -1);

        % engine and tyre force limits
        v = fmin(fmax(vx, P.v_grid(1)), P.v_grid(end));
        opti.subject_to((Fx - F_eng(v))/Fx_max <= 0);
        [Ff, Fr] = axle_grip(vx, P);
        opti.subject_to(-P.kb*Fx/Ff <= 1);
        opti.subject_to(-(1 - P.kb)*Fx/Fr <= 1);
        opti.subject_to((1 - P.kd)*Fx/Fr <= 1);

        % 0.2 s is too coarse for the chicanes, check the middle of the step too
        if k > P.Nf
            xm = X_mid{k};
            w  = w_fun(xm(1)) - margin;
            opti.subject_to((xm(2) - w)/w <= slack);
            opti.subject_to((-xm(2) - w)/w <= slack);
            [af, ar] = slip_angles(xm, U(1, k), P);
            opti.subject_to(af/af_max <= 1);
            opti.subject_to(af/af_max >= -1);
            opti.subject_to(ar/ar_max <= 1);
            opti.subject_to(ar/ar_max >= -1);
        end
    end

    opts = struct('print_level', 0, 'sb', 'yes', 'max_iter', 300, 'tol', 1e-6, ...
                  'acceptable_tol', 1e-4, 'acceptable_iter', 5, ...
                  'mu_strategy', 'adaptive', 'warm_start_init_point', 'yes');
    opti.solver('ipopt', struct('print_time', false), opts);

    X_old = [];
    U_old = [];
    u_last = [0; 0];
    lam = [];
    LOG = [];
end

% nmpc_casadi('model') returns the model, used in test_nmpc_casadi.m
if ischar(xin)
    SW_deg = f;
    Fx_cmd = P;
    return
end

x0 = xin(:);
x0(1) = mod(x0(1), P.L_track);

% stop the simulation if the car is off the track or spinning
if abs(x0(2)) > interp1(P.s_ref, P.w_ref, x0(1), 'linear', 'extrap') || x0(4) < 2 || abs(x0(3)) > pi/4
    fprintf('car lost at s = %.1f m, ey = %.2f m, vx = %.1f m/s\n', x0(1), x0(2), x0(4));
    set_param(bdroot, 'SimulationCommand', 'stop');
    SW_deg = 0;
    Fx_cmd = 0;
    return
end

% initial guess: previous solution shifted by one step
if isempty(U_old)
    Fx0 = 0.5*P.rho*P.Cd*P.A*x0(4)^2 + P.fr*P.m*P.g;
    Ug  = repmat([0; Fx0/1000], 1, P.N);
    Xg  = repmat(x0, 1, P.N + 1);
    Xg(1, :) = x0(1) + x0(4)*[0, cumsum(P.Ts)];
else
    x_end = full(F_far(X_old(:, end), [U_old(1, end); 1000*U_old(2, end)]));
    Ug = [U_old(:, 2:end), U_old(:, end)];
    Xg = [X_old(:, 2:end), x_end];
    if x0(1) < Xg(1, 1) - P.L_track/2           % crossed the finish line
        Xg(1, :) = Xg(1, :) - P.L_track;
    end
    Xg(:, 1) = x0;
end

opti.set_value(x0_p, x0);
opti.set_value(u0_p, u_last);
opti.set_initial(X, Xg);
opti.set_initial(U, Ug);
opti.set_initial(slack, 0);
if ~isempty(lam)
    opti.set_initial(opti.lam_g, lam);
end

t0 = tic;
try
    sol   = opti.solve();
    U_old = sol.value(U);
    X_old = sol.value(X);
    lam   = sol.value(opti.lam_g);
    ok    = 1;
catch
    % no solution, keep the old plan
    U_old = Ug;
    X_old = Xg;
    lam   = [];
    ok    = 0;
end
stats = opti.stats();
LOG(end+1, :) = [x0(1), ok, stats.iter_count, toc(t0)];
assignin('base', 'nmpc_log', LOG);

u_last = U_old(:, 1);
SW_deg = u_last(1)*P.steer_ratio*180/pi;
Fx_cmd = 1000*u_last(2);
end


function xdot = car_model(x, u, P)
% same equations as the Simulink plant, if/max replaced by smooth functions
ey = x(2);  epsi = x(3);  vx = x(4);  vy = x(5);  r = x(6);
delta = u(1);
Fx    = u(2);

F_drag = 0.5*P.rho*P.Cd*P.A*vx^2;
F_roll = P.fr*P.m*P.g;

% front/rear split, kd when driving and kb when braking
share = P.kb + (P.kd - P.kb)*0.5*(1 + tanh(Fx/200));
Fxf = share*Fx;
Fxr = (1 - share)*Fx;

% vertical loads
ax  = (Fx - F_drag - F_roll)/P.m;
Fzf = P.m*P.g*P.lr/P.L + 0.5*P.rho*P.Clf*P.A*vx^2 - P.m*P.h*ax/P.L;
Fzr = P.m*P.g*P.lf/P.L + 0.5*P.rho*P.Clr*P.A*vx^2 + P.m*P.h*ax/P.L;

% tyres: magic formula and friction circle
Ff = P.mu*Fzf*(1 + P.eps_f*Fzf/(2*P.Fz0));
Fr = P.mu*Fzr*(1 + P.eps_r*Fzr/(2*P.Fz0));
[af, ar] = slip_angles(x, delta, P);
Fyf = -Ff*sin(P.Cf*atan(P.Bf*af - P.Ef*(P.Bf*af - atan(P.Bf*af))));
Fyr = -Fr*sin(P.Cr*atan(P.Br*ar - P.Er*(P.Br*ar - atan(P.Br*ar))));
cf  = 1 - (Fxf/Ff)^2;
cr  = 1 - (Fxr/Fr)^2;
Fyf = Fyf*sqrt(0.5*(cf + sqrt(cf^2 + 1e-6)));
Fyr = Fyr*sqrt(0.5*(cr + sqrt(cr^2 + 1e-6)));

kappa  = P.kappa(x(1));
s_dot  = (vx*cos(epsi) - vy*sin(epsi))/(1 - kappa*ey);
ey_dot = vx*sin(epsi) + vy*cos(epsi);
vx_dot = (Fxr + Fxf*cos(delta) - Fyf*sin(delta) - F_drag - F_roll)/P.m + vy*r;
vy_dot = (Fyr + Fxf*sin(delta) + Fyf*cos(delta))/P.m - vx*r;
r_dot  = (P.lf*(Fxf*sin(delta) + Fyf*cos(delta)) - P.lr*Fyr)/P.Iz;

xdot = [s_dot; ey_dot; r - kappa*s_dot; vx_dot; vy_dot; r_dot];
end


function [af, ar, vx] = slip_angles(x, delta, P)
vx = 0.5*(x(4) + 1 + sqrt((x(4) - 1)^2 + 0.01));      % smooth max(vx, 1)
af = (x(5) + P.lf*x(6))/vx - delta;
ar = (x(5) - P.lr*x(6))/vx;
end


function [Ff, Fr] = axle_grip(v, P)
% peak tyre force per axle at speed v, no load transfer
Fzf = P.m*P.g*P.lr/P.L + 0.5*P.rho*P.Clf*P.A*v.^2;
Fzr = P.m*P.g*P.lf/P.L + 0.5*P.rho*P.Clr*P.A*v.^2;
Ff  = P.mu*Fzf.*(1 + P.eps_f*Fzf/(2*P.Fz0));
Fr  = P.mu*Fzr.*(1 + P.eps_r*Fzr/(2*P.Fz0));
end


function vs = safe_speed(P)
% speed limit on the centre line: cornering speed, then a backward pass for braking
n  = numel(P.s_ref);
ds = P.s_ref(2) - P.s_ref(1);
vs = zeros(n, 1);
for i = 1:n
    v = 90;
    for it = 1:20
        [Ff, Fr] = axle_grip(v, P);
        ay = 0.9*min(Ff*P.L/(P.m*P.lr), Fr*P.L/(P.m*P.lf));
        v  = min(90, sqrt(ay/max(abs(P.kappa_ref(i)), 1e-4)));
    end
    vs(i) = v;
end
for lap = 1:2
    for i = n:-1:1
        j = mod(i, n) + 1;
        [Ff, Fr] = axle_grip(vs(j), P);
        Fb = 0.7*min(Ff/P.kb, Fr/(1 - P.kb));
        ab = (Fb + 0.5*P.rho*P.Cd*P.A*vs(j)^2)/P.m;
        vs(i) = min(vs(i), sqrt(vs(j)^2 + 2*ab*ds));
    end
end
end


function D = tail_distance(P, vs, v_tail)
% distance covered in 2 s after the horizon, full throttle but not above vs
dt = 0.02;
s_loop = [P.s_ref(:); P.L_track];
v_loop = [vs; vs(1)];
[S0, V] = ndgrid(P.s_ref(:), v_tail);
S = S0;
V = min(V, interp1(s_loop, v_loop, S));
for i = 1:100
    [~, Fr] = axle_grip(V, P);
    Fx = min(interp1(P.v_grid(:), P.F_drive_max(:), V), Fr/(1 - P.kd));
    ax = (Fx - 0.5*P.rho*P.Cd*P.A*V.^2 - P.fr*P.m*P.g)/P.m;
    S  = S + V*dt;
    V  = min(V + ax*dt, interp1(s_loop, v_loop, mod(S, P.L_track)));
end
D = S - S0;
end
