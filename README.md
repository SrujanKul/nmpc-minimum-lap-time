# Minimum-lap-time NMPC

## Problem

Minimum-lap-time control is usually split in two: an offline optimisation computes a racing line and speed profile, and
a tracking controller follows them. Because the line is fixed before the car drives, it cannot adapt to the actual state
of the car.

This project removes the reference. A nonlinear model predictive controller (NMPC) receives the track geometry and the vehicle
model, and computes steering and longitudinal force directly by maximising progress along the track, subject to
tyre, powertrain and track limits. The difficulty is the horizon: it has to be long enough to see
a braking zone and the corner after it, while the optimisation problem stays small enough to solve at every step.
The controller is developed in simulation for a 2012–13 Formula 1 car on the Monza circuit.

## Vehicle model

The prediction model is a single-track model in curvilinear (Frenet) coordinates. The state is
$x = [s, e_y, e_\psi, v_x, v_y, r]^T$ and the input is $u = [\delta, F_x]^T$. The position along the track evolves as

```math
\dot s = \frac{v_x\cos e_\psi - v_y\sin e_\psi}{1 - \kappa(s)\,e_y}, \qquad
\dot e_y = v_x\sin e_\psi + v_y\cos e_\psi, \qquad
\dot e_\psi = r - \kappa(s)\,\dot s
```

where $\kappa(s)$ is the centre-line curvature. Lateral tyre forces follow the Pacejka magic formula and are reduced by
the friction circle when the axle is also driving or braking. The vertical loads include static weight, downforce
and longitudinal load transfer. Switching terms such as the drive/brake split are replaced by smooth functions so
that the solver has continuous derivatives.

## Controller

At each 0.1 s update the controller solves

```math
\min_{U,\,\varepsilon}\; -(s_N - s_0) - D(s_N, v_N) + \sum_{k} \left( q_\delta\,\Delta\delta_k^2 + q_F\,\Delta F_{x,k}^2 \right) + q_\varepsilon\,\varepsilon + 10\,q_\varepsilon\,\varepsilon^2
```

subject to the vehicle model, track edges (softened by $\varepsilon$), slip angle limits at 90 % of the tyre peak, axle
grip, engine force and steering lock.

The horizon is 4 s with a non-uniform grid, 10 steps of 0.1 s followed by 15 steps of 0.2 s. This covers the longest
braking zone with 25 steps. On the 0.2 s steps the track and slip limits are also enforced at mid-step, since the car
would otherwise be able to skip across a chicane between two grid points.

Two terminal terms account for the track beyond the horizon:

- A speed limit $v_{safe}(s)$ at the last step. It is obtained from the cornering speed at each point of the centre line and
  a backward pass with 70 % of the braking grip. It is applied only at the last step, because enforcing
  it along the whole horizon pulls the car towards the centre line.
- A terminal reward $D(s, v)$, the distance the car can cover in the 2 s after the horizon without exceeding
  $v_{safe}$. It values exit speed on a straight but not ahead of a braking zone.

## Implementation

The problem is transcribed with multiple shooting in CasADi and solved with IPOPT. The model is integrated with 4 ms Euler
steps inside each interval; 10 ms was unstable at low speed. Each solve is warm-started with the previous solution
shifted by one step. If IPOPT does not converge, the shifted plan is applied instead.

| File | Purpose |
|---|---|
| `nmpc_casadi.m` | Controller: prediction model, cost, constraints, terminal terms and solver call |
| `AOCPModel.slx` | Simulink plant and the block that calls the controller |
| `params_vehicle.m`, `params_powertrain.m`, `params_tire.m` | Vehicle, engine and tyre parameters |
| `track_setup.m` | Resamples the centre line to 1 m and computes heading and curvature |
| `run_lap.m`, `plot_results.m` | Runs one lap and plots the logged signals |
| `test_nmpc_casadi.m` | 6 s closed-loop check without Simulink |

## Running the code

Requires MATLAB and Simulink (R2025b) and [CasADi](https://web.casadi.org/get/) 3.x on the MATLAB path.

```matlab
test_nmpc_casadi    % short check, a few minutes
run_lap             % full lap, about 30 minutes
```

## Results

| One lap of Monza, simulation | |
|---|---|
| Lap time, from a 60 m/s start | 91.2 s |
| Speed range | 68–285 km/h |
| Minimum distance to the track edge | 0.28 m |
| Converged solves | 897 of 912 |
| Median solve time | 1.34 s |

<img src="results/racing_line.png" width="330" alt="Monza racing line coloured by speed">

An earlier version with a uniform 2 s horizon completed the lap in 105.5 s.

The controller does not run in real time: the median solve takes 1.34 s against a 0.1 s update. The plant
uses the same equations as the prediction model and the states are assumed to be known exactly, so robustness to model error and
measurement noise has not been evaluated.

## Credits

Course project in Applied Optimal Control, Clemson University, Fall 2026, by Srujan Kulkarni (controller) and Shaleen Jayraj
(plant model). [Project report](https://srujankul.github.io/assets/docs/nmpc-minimum-lap-time-report.pdf).

Track data from the [TUM racetrack database](https://github.com/TUMFTM/racetrack-database) (LGPL-3.0). Vehicle parameters from
Perantoni and Limebeer (2014), tyre parameters from Christ et al. (2021), engine data from the Chevrolet LT4.
