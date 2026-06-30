# P / PI / PID Regelung — Classical Controllers in C and Python

A compact, dependency-free library of the classic feedback controllers from
control engineering (*Regelungstechnik*), implemented **twice** — once in **C**
and once in **Python** — with matching APIs and identical control math. The two
demos run the same plant and produce bit-for-bit identical step-response
metrics.

## Controllers (Regler)

| Type | German | Action | What it is good for |
|------|--------|--------|---------------------|
| **P**   | P-Regler   | proportional | fast, simple; leaves a steady-state error |
| **I**   | I-Regler   | integral | removes steady-state error; slow, can overshoot |
| **PI**  | PI-Regler  | proportional + integral | the workhorse: no steady-state error, decent speed |
| **PD**  | PD-Regler  | proportional + derivative | fast, damps overshoot; keeps a steady-state error |
| **PID** | PID-Regler | P + I + D | best transient *and* zero steady-state error |
| **Zweipunktregler** | two-position | on/off + hysteresis | thermostats, relays, bang-bang actuators |
| **Dreipunktregler** | three-position | low/neutral/high + dead zone | motor open/stop/close, heat/off/cool |

The P, I, PI, PD and PID controllers are all the *same* configurable
parallel-form core — the special cases just set the unused gains to zero.

## The control loop (Regelkreis)

```
            e = w - y                u                     y
   w ───►( Σ )──────►[ Controller ]─────►[ Plant/Process ]──┬──►
          ▲ -          (Regler)            (Regelstrecke)    │
          │                                                  │
          └──────────────────── measurement ────────────────┘

   w  setpoint        (Führungsgröße)
   e  error           (Regeldifferenz, e = w − y)
   u  control output  (Stellgröße)
   y  process value   (Regelgröße)
```

## The math

**Parallel form** (the gains used directly in the code):

```
u(t) = Kp·e(t) + Ki·∫e(t) dt + Kd·de(t)/dt
```

**Standard / time-constant form** (`pid_make_std` / `pid_std`):

```
u(t) = Kp·( e(t) + 1/Ti·∫e dt + Td·de/dt )      →   Ki = Kp/Ti,  Kd = Kp·Td
```

Discrete update applied every time step `dt`:

```
e        = w − y
P term   = Kp·e
I term   = Ki·Σ(e·dt)          (with anti-windup)
D term   = Kd·( filtered de/dt )
u        = clamp(P + I + D + bias, out_min, out_max)
```

### Engineering details that matter

- **Output saturation** — `out_min`/`out_max` clamp the actuator command.
- **Anti-windup** — keeps the integrator sane while the output is saturated:
  - `CLAMP` (default): conditional integration — freeze the integrator only
    when it would push *further* into the active limit.
  - `BACK_CALC`: back-calculation, bleeds the integrator toward the realisable
    output using `kaw = 1/Tt`.
  - `NONE`: no protection (for comparison/teaching).
- **Derivative filtering** — `tau_d` adds a first-order low-pass to the D term
  so measurement noise is not amplified.
- **Derivative on measurement** — `derivative_on_measurement` differentiates
  `−y` instead of `e`, removing the "derivative kick" on set-point steps.
- **Two-/three-position** controllers use hysteresis (and a dead zone) to stop
  the actuator from chattering around the switching point.

### Tuning starting points (Ziegler–Nichols, classic)

With the ultimate gain `Ku` and oscillation period `Tu` (closed-loop method):

| Controller | Kp | Ti | Td |
|-----------|------|---------|---------|
| P  | 0.5·Ku | — | — |
| PI | 0.45·Ku | Tu/1.2 | — |
| PID| 0.6·Ku | Tu/2 | Tu/8 |

(then `Ki = Kp/Ti`, `Kd = Kp·Td`). Treat these as a starting point, not gospel.

## Repository layout

```
.
├── README.md
├── c/
│   ├── controllers.h          API + documentation
│   ├── controllers.c          implementation
│   ├── demo.c                 PT1 plant simulation with ASCII step plots
│   ├── test_controllers.c     assertion test suite
│   └── Makefile               build / run / test
└── python/
    ├── controllers.py         the library (standard library only)
    ├── demo.py                same demo, ASCII + optional matplotlib/CSV
    ├── test_controllers.py    unittest suite (mirrors the C tests)
    └── requirements.txt        (matplotlib is optional, for --plot only)
```

## Build & run

### C

```sh
cd c
make run      # build and run the demo (ASCII step responses + metrics)
make test     # build and run the assertion tests
make clean
```

Requires a C99 compiler and `make`. No external libraries (links `-lm`).

### Python

```sh
cd python
python3 demo.py                 # ASCII step responses + metrics
python3 demo.py --csv out.csv   # also dump trajectories to CSV
python3 demo.py --plot          # also render step_responses.png (needs matplotlib)
python3 -m unittest -v          # run the test suite
```

Requires Python 3.7+. The library and tests need **no** third-party packages;
`matplotlib` is only used by `--plot`.

## Quick start

### C

```c
#include "controllers.h"

PIDController pid = pid_make(2.0, 1.0, 0.8);   /* Kp, Ki, Kd            */
pid_set_output_limits(&pid, 0.0, 100.0);       /* actuator range        */
pid.tau_d = 0.1;                               /* filter the derivative */

double u = pid_update(&pid, setpoint, measurement, dt);
```

### Python

```python
from controllers import PID, PI, TwoPositionController

pid = PID(2.0, 1.0, 0.8, tau_d=0.1)
pid.set_output_limits(0.0, 100.0)
u = pid.update(setpoint, measurement, dt)

thermostat = TwoPositionController(out_low=0.0, out_high=1.0, hysteresis=0.5)
heater = thermostat.update(setpoint=21.0, measurement=room_temp)
```

## Example output

Closed-loop step response of a PT1 plant `G(s) = 1/(1 + 2s)` (from the demos):

| Controller | Overshoot | Steady-state error | Settling (2 %) |
|-----------|-----------|--------------------|----------------|
| P  (Kp=2)            | 0.0 % | 0.333 | 30.0 s |
| PI (Kp=2, Ki=1)      | 0.0 % | 0.000 | 3.9 s |
| PID (Kp=2,Ki=1,Kd=0.8)| 2.8 % | 0.000 | 7.2 s |

Note how the pure **P** controller leaves the textbook residual error
`1/(1+Kp·K) = 1/3`, while adding **I** drives it to zero. The C and Python
demos produce these numbers identically.

## License

Released into the public domain under [The Unlicense](LICENSE) — use it freely.
