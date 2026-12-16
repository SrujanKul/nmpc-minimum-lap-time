% one lap of Monza with AOCPModel.slx, needs CasADi on the path (takes about half an hour)
addpath('data');
out = sim('AOCPModel');

t  = out.log(:,1);
s  = out.log(:,4);
vx = out.log(:,6);
s_total = unwrap(s*2*pi/L_track)*L_track/(2*pi);
i_end = find(s_total - s_total(1) >= L_track, 1);
if isempty(i_end)
    fprintf('lap not finished, stopped at s = %.0f m\n', s(end));
else
    fprintf('lap time %.1f s, speed %.0f to %.0f km/h\n', t(i_end) - t(1), 3.6*min(vx(1:i_end)), 3.6*max(vx(1:i_end)));
end

plot_results
