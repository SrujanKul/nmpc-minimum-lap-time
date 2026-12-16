%% run_lap.m - one closed-loop lap of Monza: AOCPModel.slx (plant) + nmpc_casadi.m (controller)
% needs CasADi on the MATLAB path. Takes about half an hour: Simulink waits for IPOPT at every update.
% The model's InitFcn runs the params_*.m files and loads the track. params_vehicle.m clears the
% workspace, so nothing defined before sim() survives.
addpath('data');
assert(~isempty(which('casadi.Opti')), 'CasADi is not on the MATLAB path, see README.');

out = sim('AOCPModel');

%% lap summary
t  = out.log(:,1);
s  = out.log(:,4);
ey = out.log(:,5);
vx = out.log(:,6);
s_total = unwrap(s*2*pi/L_track)*L_track/(2*pi);          % distance without the jump at the line
i_end   = find(s_total - s_total(1) >= L_track, 1);
if isempty(i_end)
    fprintf('Lap not finished: stopped at %.1f s, s = %.0f m\n', t(end), s(end));
else
    lap  = 1:i_end;
    edge = interp1(s_ref, w_ref, mod(s(lap), L_track), 'linear', 'extrap') - abs(ey(lap));
    n_up = floor(t(i_end)/0.1) + 1;                       % controller updates in the lap
    fprintf('Lap time            %6.1f s\n', t(i_end) - t(1));
    fprintf('Speed min / max     %6.0f / %.0f km/h\n', 3.6*min(vx(lap)), 3.6*max(vx(lap)));
    fprintf('Closest to an edge  %6.2f m\n', min(edge));
    fprintf('Solves converged    %d of %d\n', sum(nmpc_log(1:n_up, 2)), n_up);
end

plot_results
