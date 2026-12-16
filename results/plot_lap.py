"""Figures for the README, from the logged Simulink lap (lap_log.csv, solver_log.csv).

Run from the repository root:  python results/plot_lap.py
Needs numpy, scipy and matplotlib. Prints the lap numbers quoted in the README.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from scipy.io import loadmat

plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'savefig.dpi': 160})

log = np.genfromtxt('results/lap_log.csv', delimiter=',', names=True)
sol = np.genfromtxt('results/solver_log.csv', delimiter=',', names=True)
trk = {k: v.ravel() for k, v in loadmat('data/track_monza.mat').items() if k[0] != '_'}
L = trk['L_track'][0]

# one lap: from the start until one full track length is covered
s_total = np.unwrap(log['s_m'], period=L) - log['s_m'][0]
lap_time = np.interp(L, s_total, log['t_s'])
lap = s_total <= L
s = s_total[lap]
X, Y, ey, v = (log[k][lap] for k in ('X_m', 'Y_m', 'ey_m', 'vx_mps'))
v = v * 3.6
half_width = np.interp(log['s_m'][lap] % L, trk['s_ref'], trk['w_ref'])
n_up = int(np.floor(lap_time / 0.1)) + 1          # controller updates in the lap
sol = sol[:n_up]
ok = sol['converged'] == 1

print(f'lap time            {lap_time:.1f} s')
print(f'speed min / max     {v.min():.0f} / {v.max():.0f} km/h')
print(f'closest to an edge  {np.min(half_width - abs(ey)):.2f} m')
print(f'braking / lateral   {-log["ax_mps2"][lap].min()/9.81:.1f} g / {abs(log["ay_mps2"][lap]).max()/9.81:.1f} g')
print(f'solves converged    {ok.sum()} of {n_up}')
print(f'solve time          median {np.median(sol["solve_time_s"]):.2f} s, '
      f'mean {sol["solve_time_s"].mean():.1f} s, max {sol["solve_time_s"].max():.0f} s')


def speed_line(ax, width):
    pts = np.column_stack([X, Y])[:, None, :]
    lc = LineCollection(np.concatenate([pts[:-1], pts[1:]], axis=1), cmap='viridis', linewidth=width)
    lc.set_array(v[:-1])
    lc.set_clim(50, 300)
    ax.add_collection(lc)
    ax.set_aspect('equal')
    return lc


# 1) racing line coloured by speed, with the first chicane enlarged
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 5.2), width_ratios=[1, 1.25], layout='constrained')
for ax in (a, b):
    for side in ('left', 'right'):
        ax.plot(trk['X_' + side], trk['Y_' + side], color='0.35', lw=0.6 if ax is a else 1.3)
    ax.plot(trk['X_ref'], trk['Y_ref'], color='0.6', lw=0.8, ls='--') if ax is b else None
speed_line(a, 3)
lc = speed_line(b, 4)
a.set_axis_off()
a.margins(0.05)
zoom = (s > 850) & (s < 1050)
xc, yc = (X[zoom].min() + X[zoom].max()) / 2, (Y[zoom].min() + Y[zoom].max()) / 2
b.set_xlim(xc - 110, xc + 110)
b.set_ylim(yc - 100, yc + 100)
b.set_xlabel('X [m]')
b.set_ylabel('Y [m]')
a.plot(*[[xc - 110, xc + 110, xc + 110, xc - 110, xc - 110], [yc - 100, yc - 100, yc + 100, yc + 100, yc - 100]],
       color='k', lw=1)
a.annotate('Rettifilo', (xc + 110, yc), xytext=(8, 0), textcoords='offset points', va='center')
a.set_title(f'Monza, {lap_time:.1f} s lap', loc='left')
b.set_title('Rettifilo: the line clips both apexes', loc='left')
fig.colorbar(lc, ax=b, label='speed [km/h]', shrink=0.8)
fig.savefig('images/racing_line.png')

# 2) speed, lateral position against the track edges, and solve time over the lap
fig, ax = plt.subplots(3, 1, figsize=(10, 7), sharex=True, layout='constrained')
ax[0].plot(s, v, color='C0')
ax[0].set_ylabel('speed [km/h]')
ax[0].set_ylim(0, 330)
for name, pos in (('Rettifilo', 955), ('Roggia', 2100), ('Lesmo 1, 2', 2720), ('Ascari', 4050), ('Parabolica', 5200)):
    ax[0].text(pos, 305, name, ha='center', fontsize=9)
ax[1].fill_between(s, half_width, 9, color='0.85', lw=0)
ax[1].fill_between(s, -half_width, -9, color='0.85', lw=0, label='off track')
ax[1].plot(s, ey, color='C0', label='car')
ax[1].axhline(0, color='0.5', lw=0.8, ls='--', label='centre line')
ax[1].set_ylim(-9, 9)
ax[1].set_ylabel('lateral offset [m]\n(left positive)')
ax[1].legend(ncols=3, loc='lower left', bbox_to_anchor=(0, 1.0), borderaxespad=0)
s_sol = np.interp(np.arange(n_up) * 0.1, log['t_s'], s_total)
ax[2].semilogy(s_sol[ok], sol['solve_time_s'][ok], '.', ms=4, color='C0', label='converged')
ax[2].semilogy(s_sol[~ok], sol['solve_time_s'][~ok], 'x', color='C3', label='iteration limit: previous plan kept')
ax[2].axhline(0.1, color='k', lw=1, ls='--')
ax[2].text(60, 0.115, 'control period 0.1 s')
ax[2].set_ylim(0.07, 100)
ax[2].set_yticks([0.1, 1, 10, 100], ['0.1', '1', '10', '100'])
ax[2].set_ylabel('solve time [s]')
ax[2].set_xlabel('distance along the centre line [m]')
ax[2].set_xlim(0, L)
ax[2].legend(ncols=2, loc='lower left', bbox_to_anchor=(0, 1.0), borderaxespad=0)
fig.savefig('images/lap_traces.png')
