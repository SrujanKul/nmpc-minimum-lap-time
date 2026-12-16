# lap numbers and racing line from the logged Simulink run
# run from the repo folder: python results/plot_lap.py
import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat

log = np.genfromtxt('results/lap_log.csv', delimiter=',', names=True)
sol = np.genfromtxt('results/solver_log.csv', delimiter=',', names=True)
trk = loadmat('data/track_monza.mat', squeeze_me=True)
L = float(trk['L_track'])

s = np.unwrap(log['s_m'], period=L) - log['s_m'][0]
lap_time = np.interp(L, s, log['t_s'])
lap = log[s <= L]
v = lap['vx_mps']*3.6
w = np.interp(lap['s_m'] % L, trk['s_ref'], trk['w_ref'])
sol = sol[:int(lap_time/0.1) + 1]

print(f'lap time {lap_time:.1f} s')
print(f'speed {v.min():.0f} to {v.max():.0f} km/h')
print(f'closest to the edge {np.min(w - abs(lap["ey_m"])):.2f} m')
print(f'converged {sol["converged"].sum():.0f} of {len(sol)}')
print(f'solve time, median {np.median(sol["solve_time_s"]):.2f} s')

fig, ax = plt.subplots(figsize=(4.2, 4), layout='constrained')
p = ax.scatter(lap['X_m'], lap['Y_m'], c=v, s=5, cmap='viridis')
ax.set_aspect('equal')
ax.axis('off')
fig.colorbar(p, label='speed [km/h]', shrink=0.6)
fig.savefig('results/racing_line.png', dpi=200)
