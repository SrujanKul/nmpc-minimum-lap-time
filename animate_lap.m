function animate_lap(out)
% 3D chase-camera replay of the lap.   usage:  animate_lap(out)  or just Run
% log columns: t X Y s ey vx sw Fx ax ay af ar Psi  (Psi = 13th, optional)

fps        = 60;               % video / screen frame rate
speed_up   = 4;                % 2 = twice real time
save_video = true;
video_name = 'monza_lap.mp4';
cam_back   = 14;               % [m] camera behind the car
cam_up     = 4;                % [m] camera height
cam_ahead  = 20;               % [m] camera looks this far ahead
edge_w     = 0.3;              % [m] width of the white edge strips
path_w     = 0.3;              % [m] width of the path strip

if nargin < 1
    out = evalin('base', 'out');
end
d  = out.log;
t  = d(:,1);  X = d(:,2);  Y = d(:,3);  vx = d(:,6);  sw = d(:,7);
if size(d, 2) >= 13
    psi = d(:,13);
else
    psi = unwrap(atan2(gradient(Y), gradient(X)));   % velocity direction if Psi is not logged
end
v_kmh = vx*3.6;

XL = evalin('base', 'X_left(:)');   YL = evalin('base', 'Y_left(:)');
XR = evalin('base', 'X_right(:)');  YR = evalin('base', 'Y_right(:)');
XL = [XL; XL(1)];  YL = [YL; YL(1)];  XR = [XR; XR(1)];  YR = [YR; YR(1)];
lf = evalin('base', 'lf');  lr = evalin('base', 'lr');
steer_ratio = evalin('base', 'steer_ratio');

dt_log = t(2) - t(1);
step   = max(1, round(speed_up/(fps*dt_log)));
xl = [min([XL; XR]) - 100, max([XL; XR]) + 100];
yl = [min([YL; YR]) - 100, max([YL; YR]) + 100];

% strips instead of lines (lines behind the camera draw as stray lines)
ux = XR - XL;  uy = YR - YL;  un = hypot(ux, uy);  ux = ux./un;  uy = uy./un;
nx = -gradient(Y);  ny = gradient(X);  nn = max(hypot(nx, ny), 1e-6);  nx = nx./nn;  ny = ny./nn;

% ---------------- scene ----------------
fig = figure('Color', [0.78 0.87 0.96], 'Position', [50 50 1280 720]);
ax  = axes(fig, 'Position', [0 0 1 1]);
hold(ax, 'on');  axis(ax, 'off');
patch(ax, xl([1 2 2 1]), yl([1 1 2 2]), -0.2*[1 1 1 1], [0.32 0.55 0.27], 'EdgeColor', 'none');
surf(ax, [XL XR], [YL YR], zeros(numel(XL), 2), 'FaceColor', [0.35 0.35 0.38], 'EdgeColor', 'none');
surf(ax, [XL XL + edge_w*ux], [YL YL + edge_w*uy], 0.03*ones(numel(XL), 2), ...
     'FaceColor', 'w', 'EdgeColor', 'none', 'FaceLighting', 'none');
surf(ax, [XR XR - edge_w*ux], [YR YR - edge_w*uy], 0.03*ones(numel(XR), 2), ...
     'FaceColor', 'w', 'EdgeColor', 'none', 'FaceLighting', 'none');
surf(ax, [X - path_w/2*nx, X + path_w/2*nx], [Y - path_w/2*ny, Y + path_w/2*ny], 0.05*ones(numel(X), 2), ...
     [v_kmh v_kmh], 'FaceColor', 'interp', 'EdgeColor', 'none', 'FaceLighting', 'none');
colormap(ax, turbo);  clim(ax, [min(v_kmh) max(v_kmh)]);

% ---------------- car: body, cockpit, 4 wheels ----------------
car = hgtransform(ax);
[V, F] = box_mesh(lf + lr + 1.0, 1.0, 0.55, [(lf - lr)/2, 0, 0.40]);
patch(car, 'Vertices', V, 'Faces', F, 'FaceColor', [0.85 0.10 0.10], 'EdgeColor', 'k');
[V, F] = box_mesh(1.0, 0.6, 0.35, [-0.3, 0, 0.85]);
patch(car, 'Vertices', V, 'Faces', F, 'FaceColor', [0.15 0.15 0.15], 'EdgeColor', 'k');
[Vw, Fw] = box_mesh(0.66, 0.35, 0.66, [0 0 0.33]);
yw = [0.8, -0.8];
for j = 1:2
    rw = hgtransform(car, 'Matrix', makehgtform('translate', [-lr yw(j) 0]));
    patch(rw, 'Vertices', Vw, 'Faces', Fw, 'FaceColor', [0.1 0.1 0.1], 'EdgeColor', [0.4 0.4 0.4]);
    fw(j) = hgtransform(car, 'Matrix', makehgtform('translate', [lf yw(j) 0]));   %#ok<AGROW>
    patch(fw(j), 'Vertices', Vw, 'Faces', Fw, 'FaceColor', [0.1 0.1 0.1], 'EdgeColor', [0.4 0.4 0.4]);
end

light(ax, 'Position', [0.3 0.2 1], 'Style', 'infinite');
lighting(ax, 'gouraud');
xlim(ax, xl);  ylim(ax, yl);  zlim(ax, [-1 60]);
daspect(ax, [1 1 1]);
ax.Clipping = 'off';
camproj(ax, 'perspective');
camva(ax, 40);

% ---------------- track map with car position ----------------
axm = axes(fig, 'Position', [0.76 0.52 0.23 0.46]);
hold(axm, 'on');  axis(axm, 'equal', 'off');
plot(axm, XL, YL, 'k');  plot(axm, XR, YR, 'k');
surface(axm, [X X], [Y Y], zeros(numel(X), 2), [v_kmh v_kmh], ...
        'FaceColor', 'none', 'EdgeColor', 'interp', 'LineWidth', 1.5);
colormap(axm, turbo);  clim(axm, [min(v_kmh) max(v_kmh)]);
cb = colorbar(axm, 'southoutside');  cb.Label.String = 'speed [km/h]';
dot = plot(axm, X(1), Y(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k');

hud = annotation(fig, 'textbox', [0.01 0.90 0.6 0.08], 'String', '', 'FontSize', 16, ...
                 'FontWeight', 'bold', 'EdgeColor', 'none', 'FontName', 'Consolas');

% ---------------- play ----------------
if save_video
    vw = VideoWriter(video_name, 'MPEG-4');
    vw.FrameRate = fps;
    open(vw);
end
tic;
for i = 1:step:numel(t)
    if ~isvalid(fig), break; end
    cp = cos(psi(i));  sp = sin(psi(i));
    car.Matrix = makehgtform('translate', [X(i) Y(i) 0], 'zrotate', psi(i));
    dl = sw(i)/steer_ratio*pi/180;
    for j = 1:2
        fw(j).Matrix = makehgtform('translate', [lf yw(j) 0], 'zrotate', dl);
    end
    campos(ax,    [X(i) - cam_back*cp,  Y(i) - cam_back*sp,  cam_up]);
    camtarget(ax, [X(i) + cam_ahead*cp, Y(i) + cam_ahead*sp, 0]);
    camup(ax, [0 0 1]);
    set(dot, 'XData', X(i), 'YData', Y(i));
    hud.String = sprintf('t = %5.1f s    v = %3.0f km/h    SW = %4.0f deg', t(i), v_kmh(i), sw(i));
    if save_video
        drawnow;
        writeVideo(vw, getframe(fig));
    else
        drawnow limitrate;
        pause(max(0, (t(i) - t(1))/speed_up - toc));
    end
end
if save_video
    close(vw);
end
end


% box with size lx, ly, lz centred at c (8 vertices, 6 faces)
function [V, F] = box_mesh(lx, ly, lz, c)
[a, b, z] = ndgrid([-1 1]*lx/2, [-1 1]*ly/2, [-1 1]*lz/2);
V = [a(:) b(:) z(:)] + c;
F = [1 2 4 3; 5 6 8 7; 1 2 6 5; 3 4 8 7; 1 3 7 5; 2 4 8 6];
end
