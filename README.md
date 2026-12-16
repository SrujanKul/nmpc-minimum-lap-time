# Minimum-lap-time NMPC, Monza

Most lap-time controllers follow a racing line that was planned offline. This one has no reference line or
reference speed. Every 0.1 s a nonlinear MPC plans 4 s ahead and picks the steering and drive/brake force that
cover the most track within the grip, engine and track limits. The racing line comes out of that.

I wrote the controller: the prediction model in track coordinates, the cost and constraints, the terminal
ingredients, the CasADi/IPOPT implementation and its connection to the Simulink plant.
Shaleen Jayraj built the plant model.

**Result, in simulation: one 91.2 s lap of Monza from a 60 m/s start, always on track.** It does not run in real
time: a solve takes 1.3 s (median) against a 0.1 s control period, so Simulink waits for it.

![Racing line coloured by speed, with the Rettifilo chicane enlarged](images/racing_line.png)

At Rettifilo the car brakes from 284 to 68 km/h, clips the right-hand apex, then the left-hand one, and runs out to
the edge. Nothing in the cost asks for this: there is no term on lateral position.

![Chase-camera replay of Rettifilo at about twice real time](images/rettifilo_replay.gif)

## Where it works and where it struggles

![Speed, lateral offset against the track edges, and solve time over the lap](images/lap_traces.png)

- The closest the car gets to an edge is 0.28 m. The controller keeps a 0.5 m margin, but as a soft limit.
- 15 of the 912 solves hit the iteration limit, mostly in braking zones. Each took about 40 s. The controller then
  applies the next step of its previous plan.
- Before Rettifilo the car drifts from the left edge to the middle and back. The track is straight there, so lateral
  position costs no progress and many lines are equally good. I tried a heading penalty to hold it wide; it was
  slower and less robust, so it is off by default (`P.q_epsi`).

Both figures come from [`results/plot_lap.py`](results/plot_lap.py), which reads the logged Simulink lap in
[`results/lap_log.csv`](results/lap_log.csv) and prints the numbers quoted here.

## How a 4 s horizon handles a 91 s lap

With a 2 s horizon the car could not see the next corner's exit and drove a 105.5 s lap. Three changes fixed that:

| Change | Why |
|---|---|
| 4 s horizon with uneven steps: 10 × 0.1 s, then 15 × 0.2 s | Covers the longest braking zone with 25 steps instead of 40. Track and slip limits are also checked halfway through each 0.2 s step, so a step cannot jump over a short chicane. |
| Speed limit `v_safe(s)` at the last step only | Ends every plan at a speed the car should be able to brake from, with 30 % of the braking grip held back. Applied at every step, it pulled the car to the inside before corners, because the limit is computed on the centre line. |
| Terminal reward `D_tail(s, v)` | The distance the car could cover in the next 2 s without exceeding `v_safe`. It rewards exit speed on a straight and goes flat in a braking zone. A plain reward on final speed made the car brake to a stop before Turn 1, because the limit falls with every metre closer to the corner. |

I changed these together, so the 14 s gain is not split between them.

The rest of the formulation, in [`nmpc_casadi.m`](nmpc_casadi.m):

- **Model:** 6-state bicycle in track coordinates (`s, ey, epsi, vx, vy, r`), Pacejka tyres, friction circle, downforce
  and longitudinal load transfer. 4 ms Euler steps; 10 ms went unstable below about 8 m/s.
- **Cost:** minus progress, minus `D_tail`, plus small penalties on input changes and on track-limit slack.
- **Constraints:** track edges (soft), slip angles below 90 % of the tyre peak, engine force, axle grip, steering lock.
- **Solver:** multiple shooting with IPOPT, warm-started from the previous plan.

## Run it

Needs MATLAB and Simulink (the model was saved in R2025b) and [CasADi](https://web.casadi.org/get/) 3.x for MATLAB,
unzipped and added to the path. No other toolboxes.

```
git clone https://github.com/SrujanKul/nmpc-minimum-lap-time.git
```

**Quick check, no Simulink.** In MATLAB, from the repo folder:

```matlab
addpath('/path/to/casadi')
addpath('data'); params_vehicle; params_powertrain; params_tire; load('track_monza.mat');
test_nmpc_casadi
```

This compares the smoothed prediction model with the unsmoothed one at five states, solves once, then drives 6 s in
closed loop from 60 m/s. Expect every solve to converge and the car to reach about 77 m/s.

**Full lap.** This takes about half an hour:

```matlab
addpath('/path/to/casadi')
run_lap
```

Expected output: lap time 91.2 s, speed 68 to 285 km/h, closest to an edge 0.28 m, 897 of 912 solves converged.
The number of converged solves can change slightly with the CasADi version. `animate_lap(out)` then renders the replay.

| File | What it is |
|---|---|
| `run_lap.m` | Entry point: runs the model, prints the lap summary, plots |
| `nmpc_casadi.m` | The controller. Tuning and horizon options are at the top |
| `AOCPModel.slx` | Simulink plant plus the block that calls the controller. Two older solver attempts (fmincon, quadprog) are still in it, commented out |
| `params_*.m` | Vehicle, powertrain and tyre parameters |
| `track_setup.m`, `data/` | Monza centre line and widths, and the script that resamples them to 1 m |

## Limits of this result

- The controller and the plant use the same equations, and the controller sees the exact state. Model error, noise and
  state estimation are untested.
- 3-DOF single-track car on a flat track with constant friction. No lateral load transfer, suspension or wheel dynamics.
- One lap of one track, started at 60 m/s on the centre line rather than from a flying lap.
- In a separate study Shaleen computed an offline minimum-time lap of 89.6 s with the TUM optimizer. Its car model is
  close to this one but not the same, so the 1.6 s gap is a guide, not a distance from the optimum. That code is not in
  this repo; the [project report](https://srujankul.github.io/assets/docs/nmpc-minimum-lap-time-report.pdf) has the comparison.

## Credits

Applied Optimal Control course project, Clemson University, Fall 2026, with Shaleen Jayraj (plant model, parameter sets,
open-loop plant tests, offline benchmark). The report lists both authors' contributions and the tools used.

Track data: [TUM racetrack-database](https://github.com/TUMFTM/racetrack-database) (LGPL-3.0). Chassis data: Perantoni and
Limebeer (2014). Tyre data: Christ et al. (2021). Engine: Chevrolet LT4 torque curve.
