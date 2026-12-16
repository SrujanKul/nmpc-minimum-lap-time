function [SW_deg, Fx_cmd] = nmpc_casadi(xin)
% NMPC for minimum lap time - 6 state bicycle model in track coordinates, CasADi + IPOPT, multiple shooting
% called by the MPC block in AOCPModel.slx every 0.1 s
%   in:   xin = [s; ey; epsi; vx; vy; r]   [m, m, rad, m/s, m/s, rad/s]
%   out:  steering-wheel angle [deg], drive (+) / brake (-) force [N]
% reads the vehicle, tyre and track variables from the base workspace (params_*.m, track_monza.mat)
% test mode: [f_fun, P] = nmpc_casadi('model') returns the CasADi model function and the parameters
%
% The horizon, terminal cost and speed-limit settings are in OPTIONS below. After changing one:
%   clear nmpc_casadi     (the problem is built once and kept in persistent variables)
% Baseline with a plain 2 s horizon (105.5 s lap):
%   N = 20, N_fine = 20, Ts_far = 0.1, vsafe_mode = 'all', T_tail = 0, check_mid = false
persistent P opti Xv Uv slv x0p upp F_fun F_far f_fun U_old X_old u_prev lam_old LOG

if isempty(P)
    % (all CasADi calls are written as casadi.xxx, so no import line is needed)

    %% STEP 1: governing equations  xdot = f(x, u)  (CasADi version)
    % states  x = [s; ey; epsi; vx; vy; r]
    % inputs  u = [delta; Fx]      (Fx in N here)
    P.m = evalin('base', 'm');
    P.Iz = evalin('base', 'Iz');
    P.lf = evalin('base', 'lf');
    P.lr = evalin('base', 'lr');
    P.L = evalin('base', 'L');
    P.h = evalin('base', 'h');
    P.g = evalin('base', 'g');
    P.rho = evalin('base', 'rho');
    P.A = evalin('base', 'A');
    P.Cd = evalin('base', 'Cd');
    P.Clf = evalin('base', 'Clf');
    P.Clr = evalin('base', 'Clr');
    P.fr = evalin('base', 'fr');
    P.kd = evalin('base', 'kd');
    P.kb = evalin('base', 'kb');
    P.mu = evalin('base', 'mu');
    P.Fz0 = evalin('base', 'Fz0');
    P.eps_f = evalin('base', 'eps_f');
    P.eps_r = evalin('base', 'eps_r');
    P.Bf = evalin('base', 'Bf');
    P.Cf = evalin('base', 'Cf');
    P.Ef = evalin('base', 'Ef');
    P.Br = evalin('base', 'Br');
    P.Cr = evalin('base', 'Cr');
    P.Er = evalin('base', 'Er');
    P.v_grid = evalin('base', 'v_grid');
    P.F_drive_max = evalin('base', 'F_drive_max');
    P.s_ref = evalin('base', 's_ref');
    P.kappa_ref = evalin('base', 'kappa_ref');
    P.w_ref = evalin('base', 'w_ref');
    P.L_track = evalin('base', 'L_track');
    P.SW_lock = evalin('base', 'SW_lock');
    P.steer_ratio = evalin('base', 'steer_ratio');

    % smooth replacements (see car_model_cas at the bottom)
    P.F_blend = 200;        % [N] drive/brake split blends between about -600 N and +600 N
    P.v_min_div = 1;        % [m/s] smallest speed used when dividing by vx (same as the plant)

    % track lookups as smooth B-splines; the grid is repeated over 3 laps so that the
    % horizon can run past the finish line without mod()
    s3 = [P.s_ref(:) - P.L_track; P.s_ref(:); P.s_ref(:) + P.L_track];
    P.kap_fun = casadi.interpolant('kap', 'bspline', {s3}, repmat(P.kappa_ref(:), 3, 1));
    P.w_fun   = casadi.interpolant('w',   'bspline', {s3}, repmat(P.w_ref(:), 3, 1));
    P.eng_fun = casadi.interpolant('eng', 'bspline', {P.v_grid(:)}, P.F_drive_max(:));

    x = casadi.MX.sym('x', 6);
    u = casadi.MX.sym('u', 2);
    f_fun = casadi.Function('f', {x, u}, {car_model_cas(x, u, P)});


    %% OPTIONS (defaults = the 91.2 s lap)
    P.N          = 25;          % number of steps in the horizon
    P.N_fine     = 10;          % first N_fine steps are 0.1 s long
    P.Ts_far     = 0.2;         % length of the remaining steps [s]  -> horizon = 1.0 + 15*0.2 = 4.0 s
    P.vsafe_mode = 'terminal';  % where v_safe is applied: 'all' (original), 'terminal' (last step),
                                % 'far' (only on the Ts_far steps)
    P.T_tail     = 2;           % [s] terminal cost: distance still coverable after the horizon (0 = off)
    P.check_mid  = true;        % also check track and slip limits halfway through each Ts_far step
    P.warm_shift = 'index';     % starting guess: 'index' = old plan shifted by one step (ws17),
                                % 'time' = old plan shifted by 0.1 s in time (exact for the uneven steps)
    P.q_epsi     = 0;           % heading penalty on straights (0 = off). 40 was tested: removes the
                                % Turn 1 dip but is 0.14 s slower there and less robust
    P.kap0       = 0.002;       % [1/m] below this curvature the track counts as straight for q_epsi

    %% STEP 2: discretisation with Euler
    % x(k+1) = x(k) + dt*f(x(k), u(k)), repeated n_sub times inside one MPC step (input held)
    % dt = 0.004 s keeps Euler stable down to about 3 m/s (dt = 0.01 s was unstable below 8 m/s)
    P.Ts    = 0.1;
    P.dt    = 0.004;
    P.n_sub = round(P.Ts/P.dt);           % = 25
    xk = x;
    for i = 1:P.n_sub
        xk = xk + P.dt*f_fun(xk, u);
    end
    F_fun = casadi.Function('F', {x, u}, {xk});

    % longer step for the far part of the horizon (same 4 ms Euler), also gives the state halfway
    P.n_far = round(P.Ts_far/P.dt);       % = 50 for 0.2 s
    xk = x;
    x_half = x;
    for i = 1:P.n_far
        xk = xk + P.dt*f_fun(xk, u);
        if i == round(P.n_far/2)
            x_half = xk;
        end
    end
    F_far = casadi.Function('F_far', {x, u}, {xk, x_half});
    P.Ts_k = [P.Ts*ones(1, P.N_fine), P.Ts_far*ones(1, P.N - P.N_fine)];   % length of each step


    %% STEP 3: prediction over the horizon (multiple shooting)
    % unknowns: states X(:,1..N+1), inputs U(:,1..N) = [delta; Fx in kN], one track slack
    % the model is an equality constraint at every step: X(:,k+1) = F(X(:,k), U(:,k))
    % P.N and the step lengths are set in OPTIONS
    opti = casadi.Opti();
    Xv  = opti.variable(6, P.N + 1);
    Uv  = opti.variable(2, P.N);
    slv = opti.variable();
    x0p = opti.parameter(6, 1);           % measured state
    upp = opti.parameter(2, 1);           % last applied input [delta; Fx in kN]
    opti.subject_to(Xv(:, 1) == x0p);
    Xhalf = cell(1, P.N);                 % state halfway through each far step (for check_mid)
    for k = 1:P.N
        u_k = [Uv(1, k); 1000*Uv(2, k)];
        if k <= P.N_fine
            opti.subject_to(Xv(:, k+1) == F_fun(Xv(:, k), u_k));
        else
            [x_end_k, x_half_k] = F_far(Xv(:, k), u_k);
            opti.subject_to(Xv(:, k+1) == x_end_k);
            Xhalf{k} = x_half_k;
        end
    end


    %% STEP 4: cost function
    % J = -q_s*(s_N - s_0) + sum[ q_delta*(delta_k - delta_k-1)^2 + q_Fx*(Fx_k - Fx_k-1)^2 ]
    %     + q_slack*slack + 10*q_slack*slack^2
    P.q_s     = 1;
    P.q_delta = 400;
    P.q_Fx    = 4e-2;
    P.q_slack = 100;
    J = -P.q_s*(Xv(1, P.N+1) - Xv(1, 1));
    du_old = upp;
    for k = 1:P.N
        J = J + P.q_delta*(Uv(1, k) - du_old(1))^2 + P.q_Fx*(Uv(2, k) - du_old(2))^2;
        du_old = Uv(:, k);
    end
    J = J + P.q_slack*slv + 10*P.q_slack*slv^2;

    % optional: penalise heading error only where the track is straight (fades out in corners)
    if P.q_epsi > 0
        for k = 1:P.N
            kap_k = P.kap_fun(Xv(1, k+1));
            J = J + P.q_epsi*exp(-(kap_k/P.kap0)^2)*Xv(3, k+1)^2;
        end
    end
    % (terminal cost and opti.minimize(J) are at the end of the v_safe part in STEP 5)


    %% STEP 5: constraints
    % --- input bounds ---
    P.delta_max = P.SW_lock/P.steer_ratio*pi/180;
    [Fmax_front, Fmax_rear] = axle_grip(90, P);
    P.Fx_min = -min(Fmax_front/P.kb, Fmax_rear/(1 - P.kb));
    P.Fx_max = max(P.F_drive_max);
    opti.subject_to(Uv(1, :) >= -P.delta_max);
    opti.subject_to(Uv(1, :) <=  P.delta_max);
    opti.subject_to(Uv(2, :) >=  P.Fx_min/1000);
    opti.subject_to(Uv(2, :) <=  P.Fx_max/1000);
    opti.subject_to(slv >= 0);
    opti.subject_to(slv <= 1);

    % --- slip angle limits: 90% of the angle where the Pacejka force peaks ---
    alpha = 0:0.0001:0.3;
    [~, i_front] = max(sin(P.Cf*atan(P.Bf*alpha - P.Ef*(P.Bf*alpha - atan(P.Bf*alpha)))));
    [~, i_rear]  = max(sin(P.Cr*atan(P.Br*alpha - P.Er*(P.Br*alpha - atan(P.Br*alpha)))));
    P.alpha_f_max = 0.9*alpha(i_front);
    P.alpha_r_max = 0.9*alpha(i_rear);

    % --- speed limit v_safe(s) on the centre line: 90% of the cornering grip, then a backward pass
    %     with 70% of the braking grip (two laps, so the limit carries over the finish line) ---
    n = numel(P.s_ref);
    ds = P.s_ref(2) - P.s_ref(1);
    v_safe = zeros(n, 1);
    for i = 1:n
        v = 90;
        for iter = 1:20
            [Fmax_front, Fmax_rear] = axle_grip(v, P);
            ay_max = 0.9*min(Fmax_front*P.L/(P.m*P.lr), Fmax_rear*P.L/(P.m*P.lf));
            v = min(90, sqrt(ay_max/max(abs(P.kappa_ref(i)), 1e-4)));
        end
        v_safe(i) = v;
    end
    for lap = 1:2
        for i = n:-1:1
            if i == n
                j = 1;
            else
                j = i + 1;
            end
            [Fmax_front, Fmax_rear] = axle_grip(v_safe(j), P);
            F_brake = 0.7*min(Fmax_front/P.kb, Fmax_rear/(1 - P.kb));
            a_brake = (F_brake + 0.5*P.rho*P.Cd*P.A*v_safe(j)^2)/P.m;
            v_safe(i) = min(v_safe(i), sqrt(v_safe(j)^2 + 2*a_brake*ds));
        end
    end
    P.v_safe = v_safe;
    P.vs_fun = casadi.interpolant('vs', 'bspline', {s3}, repmat(v_safe(:), 3, 1));

    % --- terminal cost: distance the car can still cover in T_tail seconds after the horizon,
    %     starting at (s_N, v_N), accelerating at the engine / rear-grip limit but never above v_safe(s)
    %     J = -(s_N - s_0) - D_tail(s_N, v_N)  ->  rewards exit speed only where it can be used
    if P.T_tail > 0
        dtt = 0.02;
        P.vg_tail = 0:1:90;
        s_cl = [P.s_ref(:); P.L_track];           % closed loop for interp1
        v_cl = [v_safe(:); v_safe(1)];
        [S0, V0] = ndgrid(P.s_ref(:), P.vg_tail);
        S = S0;
        V = min(V0, interp1(s_cl, v_cl, S0));
        for it = 1:round(P.T_tail/dtt)
            Fz_r = P.m*P.g*P.lf/P.L + 0.5*P.rho*P.Clr*P.A*V.^2;
            Fm_r = P.mu*Fz_r.*(1 + P.eps_r*Fz_r/(2*P.Fz0));
            F_dr = min(interp1(P.v_grid(:), P.F_drive_max(:), V), Fm_r/(1 - P.kd));
            a_t  = (F_dr - 0.5*P.rho*P.Cd*P.A*V.^2 - P.fr*P.m*P.g)/P.m;
            S    = S + V*dtt;
            V    = min(V + a_t*dtt, interp1(s_cl, v_cl, mod(S, P.L_track)));
        end
        P.D_tail = S - S0;                        % [m], one row per s_ref point, one column per speed
        P.tail_fun = casadi.interpolant('tail', 'linear', {s3, P.vg_tail}, ...
                                        reshape(repmat(P.D_tail, 3, 1), [], 1));
        v_N = fmin(fmax(Xv(4, P.N+1), 0), 90);
        J = J - P.tail_fun([Xv(1, P.N+1); v_N]);
    end
    opti.minimize(J);

    % --- constraints at every step k (state after step k, input of step k) ---
    P.margin = 0.5;
    for k = 1:P.N
        s_k  = Xv(1, k+1);
        ey_k = Xv(2, k+1);
        vx   = Xv(4, k+1);
        vy   = Xv(5, k+1);
        r    = Xv(6, k+1);
        delta_k = Uv(1, k);
        Fx_k    = 1000*Uv(2, k);

        % track (soft): margin grows from 0.1 m at step 1 to 0.5 m from step 5 on
        w_k = P.w_fun(s_k) - P.margin*min(1, k/5);
        opti.subject_to((ey_k - w_k)/w_k <= slv);
        opti.subject_to((-ey_k - w_k)/w_k <= slv);

        % speed limit: everywhere (original), only at the last step, or only on the far steps
        switch P.vsafe_mode
            case 'all'
                use_vs = true;
            case 'terminal'
                use_vs = (k == P.N);
            case 'far'
                use_vs = (k > P.N_fine);
        end
        if use_vs
            opti.subject_to((vx - P.vs_fun(s_k))/30 <= 0);
        end

        % slip angles
        vx_safe = smooth_max(vx, P.v_min_div);
        alpha_f = (vy + P.lf*r)/vx_safe - delta_k;
        alpha_r = (vy - P.lr*r)/vx_safe;
        opti.subject_to(alpha_f/P.alpha_f_max <= 1);
        opti.subject_to(alpha_f/P.alpha_f_max >= -1);
        opti.subject_to(alpha_r/P.alpha_r_max <= 1);
        opti.subject_to(alpha_r/P.alpha_r_max >= -1);

        % engine limit (difference form, speed kept inside the table)
        v_c = fmin(fmax(vx_safe, P.v_grid(1)), P.v_grid(end));
        opti.subject_to((Fx_k - P.eng_fun(v_c))/P.Fx_max <= 0);

        % axle grip for braking / drive
        [Fmax_front, Fmax_rear] = axle_grip(vx_safe, P);
        opti.subject_to(-P.kb*Fx_k/Fmax_front <= 1);
        opti.subject_to(-(1 - P.kb)*Fx_k/Fmax_rear <= 1);
        opti.subject_to((1 - P.kd)*Fx_k/Fmax_rear <= 1);

        % far steps: also check the track and slip limits halfway through the step, so a far step
        % (about 14 m at 70 m/s for 0.2 s) cannot jump over a short chicane
        if P.check_mid && k > P.N_fine
            xh   = Xhalf{k};
            w_h  = P.w_fun(xh(1)) - P.margin;
            opti.subject_to((xh(2) - w_h)/w_h <= slv);
            opti.subject_to((-xh(2) - w_h)/w_h <= slv);
            vx_h = smooth_max(xh(4), P.v_min_div);
            af_h = (xh(5) + P.lf*xh(6))/vx_h - delta_k;
            ar_h = (xh(5) - P.lr*xh(6))/vx_h;
            opti.subject_to(af_h/P.alpha_f_max <= 1);
            opti.subject_to(af_h/P.alpha_f_max >= -1);
            opti.subject_to(ar_h/P.alpha_r_max <= 1);
            opti.subject_to(ar_h/P.alpha_r_max >= -1);
        end
    end


    %% STEP 6 (setup part): solver
    p_opts = struct('print_time', false);
    s_opts = struct('print_level', 0, 'sb', 'yes', 'max_iter', 300, 'tol', 1e-6, ...
                    'acceptable_tol', 1e-4, 'acceptable_iter', 5, ...
                    'mu_strategy', 'adaptive', 'warm_start_init_point', 'yes');
    opti.solver('ipopt', p_opts, s_opts);

    U_old   = [];
    X_old   = [];
    u_prev  = [0; 0];
    lam_old = [];
    LOG     = [];       % one row per call: [s, success, iterations, solve time]
end

% test mode: give the model function and the parameters back (no solve)
if ischar(xin)
    SW_deg = f_fun;
    Fx_cmd = P;
    return
end


%% STEP 6: solve and send the first input to the plant
x0 = xin(:);
x0(1) = mod(x0(1), P.L_track);

% failsafe: stop the simulation if the car is lost
w_now = interp1(P.s_ref, P.w_ref, x0(1), 'linear', 'extrap');
if abs(x0(2)) > w_now || x0(4) < 2 || abs(x0(3)) > pi/4
    fprintf('FAILSAFE: stopped at s = %.1f m  (ey = %.2f m, track half width = %.2f m, vx = %.1f m/s, epsi = %.0f deg)\n', ...
            x0(1), x0(2), w_now, x0(4), x0(3)*180/pi);
    set_param(bdroot, 'SimulationCommand', 'stop');
    SW_deg = 0;
    Fx_cmd = 0;
    return
end

% starting guess: last solution shifted by one step (first call: drive straight at constant speed)
if isempty(U_old)
    Ug = repmat([0; (0.5*P.rho*P.Cd*P.A*x0(4)^2 + P.fr*P.m*P.g)/1000], 1, P.N);
    Xg = repmat(x0, 1, P.N + 1);
    Xg(1, :) = x0(1) + x0(4)*[0, cumsum(P.Ts_k)];
else
    % one more step at the end of the old plan, with the last input held
    if P.N > P.N_fine
        x_end = full(F_far(X_old(:, end), [U_old(1, end); 1000*U_old(2, end)]));
    else
        x_end = full(F_fun(X_old(:, end), [U_old(1, end); 1000*U_old(2, end)]));
    end
    if strcmp(P.warm_shift, 'time')
        % shift the old plan by 0.1 s in time (with uneven steps a shift by one index is not 0.1 s)
        t_old = [0, cumsum(P.Ts_k)];
        t_ext = [t_old, t_old(end) + P.Ts_k(end)];
        t_new = P.Ts + t_old;
        Xg = interp1(t_ext(:), [X_old, x_end].', t_new(:)).';
        idx = zeros(1, P.N);
        for k = 1:P.N
            idx(k) = find(t_old(1:end-1) <= t_new(k) + 1e-9, 1, 'last');
        end
        Ug = U_old(:, idx);
    else
        % (with the longer far steps this shift is only a starting guess; IPOPT corrects it)
        Ug = [U_old(:, 2:end), U_old(:, end)];
        Xg = [X_old(:, 2:end), x_end];
    end
    if x0(1) < Xg(1, 1) - P.L_track/2        % just crossed the finish line
        Xg(1, :) = Xg(1, :) - P.L_track;
    end
    Xg(:, 1) = x0;
end

opti.set_value(x0p, x0);
opti.set_value(upp, u_prev);
opti.set_initial(Xv, Xg);
opti.set_initial(Uv, Ug);
opti.set_initial(slv, 0);
if ~isempty(lam_old)
    opti.set_initial(opti.lam_g, lam_old);
end

t_start = tic;
try
    sol = opti.solve();
    U = sol.value(Uv);
    X = sol.value(Xv);
    lam_old = sol.value(opti.lam_g);
    success = 1;
catch
    % IPOPT did not finish (no feasible point / iteration limit) -> keep the shifted old plan
    U = Ug;
    X = Xg;
    lam_old = [];
    success = 0;
end
t_solve = toc(t_start);
stats = opti.stats();

% log for checking afterwards (variable nmpc_log in the workspace)
LOG(end+1, :) = [x0(1), success, stats.iter_count, t_solve];
assignin('base', 'nmpc_log', LOG);

% apply only the first input, keep the plan for the next call
U_old  = U;
X_old  = X;
u_prev = U(:, 1);
SW_deg = U(1, 1)*P.steer_ratio*180/pi;
Fx_cmd = 1000*U(2, 1);
end


%% ===================== functions =====================

function xdot = car_model_cas(x, u, P)
% same equations as the Simulink plant, with smooth versions of if / max / interp1 for the solver
s    = x(1);
ey   = x(2);
epsi = x(3);
vx   = x(4);
vy   = x(5);
r    = x(6);
delta = u(1);
Fx    = u(2);

% road loads
F_drag   = 0.5*P.rho*P.Cd*P.A*vx^2;
F_down_f = 0.5*P.rho*P.Clf*P.A*vx^2;
F_down_r = 0.5*P.rho*P.Clr*P.A*vx^2;
F_roll   = P.fr*P.m*P.g;

% split between front and rear axle: kd when driving, kb when braking, smooth switch at Fx = 0
sigma    = 0.5*(1 + tanh(Fx/P.F_blend));      % 1 = driving, 0 = braking
share    = P.kb + (P.kd - P.kb)*sigma;         % share of Fx on the front axle
Fx_front = share*Fx;
Fx_rear  = (1 - share)*Fx;

% normal loads: weight + downforce + load transfer
ax = (Fx - F_drag - F_roll)/P.m;
Fz_front = P.m*P.g*P.lr/P.L + F_down_f - P.m*P.h*ax/P.L;
Fz_rear  = P.m*P.g*P.lf/P.L + F_down_r + P.m*P.h*ax/P.L;

% peak tyre force (grip) of each axle
Fmax_front = P.mu*Fz_front*(1 + P.eps_f*Fz_front/(2*P.Fz0));
Fmax_rear  = P.mu*Fz_rear *(1 + P.eps_r*Fz_rear /(2*P.Fz0));

% slip angles (divide by at least 1 m/s, smooth)
vx_safe = smooth_max(vx, P.v_min_div);
alpha_f = (vy + P.lf*r)/vx_safe - delta;
alpha_r = (vy - P.lr*r)/vx_safe;

% lateral tyre forces: Pacejka magic formula
Fy0_front = -Fmax_front*sin(P.Cf*atan(P.Bf*alpha_f - P.Ef*(P.Bf*alpha_f - atan(P.Bf*alpha_f))));
Fy0_rear  = -Fmax_rear *sin(P.Cr*atan(P.Br*alpha_r - P.Er*(P.Br*alpha_r - atan(P.Br*alpha_r))));

% friction circle sqrt(max(0, 1 - q^2)), with a smooth max so the slope stays finite at q = 1
a_front  = 1 - (Fx_front/Fmax_front)^2;
a_rear   = 1 - (Fx_rear /Fmax_rear )^2;
Fy_front = Fy0_front*sqrt(0.5*(a_front + sqrt(a_front^2 + 1e-6)));
Fy_rear  = Fy0_rear *sqrt(0.5*(a_rear  + sqrt(a_rear^2  + 1e-6)));

% track curvature at s (smooth B-spline)
kappa = P.kap_fun(s);

% state equations
s_dot    = (vx*cos(epsi) - vy*sin(epsi))/(1 - kappa*ey);
ey_dot   = vx*sin(epsi) + vy*cos(epsi);
epsi_dot = r - kappa*s_dot;
vx_dot   = (Fx_rear + Fx_front*cos(delta) - Fy_front*sin(delta) - F_drag - F_roll)/P.m + vy*r;
vy_dot   = (Fy_rear + Fx_front*sin(delta) + Fy_front*cos(delta))/P.m - vx*r;
r_dot    = (P.lf*(Fx_front*sin(delta) + Fy_front*cos(delta)) - P.lr*Fy_rear)/P.Iz;

xdot = [s_dot; ey_dot; epsi_dot; vx_dot; vy_dot; r_dot];
end

function y = smooth_max(v, v_min)
% smooth version of max(v, v_min): equal to v above about v_min + 0.3, levels off at v_min below
y = 0.5*(v + v_min + sqrt((v - v_min)^2 + 0.01));
end

function [Fmax_front, Fmax_rear] = axle_grip(v, P)
% peak tyre force of each axle at speed v (weight + downforce, no load transfer)
Fz_front = P.m*P.g*P.lr/P.L + 0.5*P.rho*P.Clf*P.A*v^2;
Fz_rear  = P.m*P.g*P.lf/P.L + 0.5*P.rho*P.Clr*P.A*v^2;
Fmax_front = P.mu*Fz_front*(1 + P.eps_f*Fz_front/(2*P.Fz0));
Fmax_rear  = P.mu*Fz_rear *(1 + P.eps_r*Fz_rear /(2*P.Fz0));
end
